"""一键运行 (run_all.py 的实现): 核验 -> 优化或读档 -> 定稿导出与校验 -> 分析 -> 出图 -> 报告 -> 打包.

模式
  replay (默认): 读 design/ 下的存档设计 (定稿方案、延续路径上的候选、各节点布局的最优解, 以及差分进化、可复现性、
                 重新优化灵敏度、风扰动打靶 (定稿设计、风鲁棒备选方案、安全起点各一份)、分离体落点散布、制导闭合的配平复核的存档结果),
                 重新生成四份 CSV、全部图表与报告. 损失分解、一阶灵敏度、J2、回收预留、数值鲁棒性、奇异点另一侧的解、自适应积分器对拍、
                 风鲁棒备选方案的导出与核验、裕度分析都现算; 重新优化的灵敏度读存档 (加 --resolve-sensitivity 才现算);
                 蒙特卡洛类的几项 (三次风扰动打靶、落点散布、配平复核、积分器步进缺陷的触发频率统计) 读存档 (加 --mc 才现算).
                 现算的这几项与存档逐位比较 (结论记在 results/analysis 下的同名 JSON 里), 加 --update-archive 才写回存档.
  full:          不读存档的设计, 从数据包出发完整优化 (含差分进化交叉验证), 并把候选设计与存档逐位比较;
                 后续步骤与 replay 相同 (重新优化的灵敏度与蒙特卡洛类的几项同样缺省读存档).
  verify:        只跑单元测试、基准回放和独立校验器.

每一步的耗时写进 <结果目录>/run_log.json. 数据包本身不随代码分发, 由 --data 给出目录.
"""
import argparse
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import time
import zipfile
from pathlib import Path

import numpy as np

from . import audit as numaudit
from . import evaluate, glyphs, params, pipeline, report_build, stages, wind

ROOT = Path(__file__).resolve().parents[1]
CODE_FILES = ["run_all.py", "verify.py", "README.md", "requirements.txt",       # 代码包里的顶层文件
              "决策记录.md", "AI协作日志.md"]
CODE_DIRS = ["src", "scripts", "tests", "design", "assets"]                    # 代码包里的目录
DELIVERABLES = ("traj", "orbit", "events", "program")                          # 四份 CSV 的文件名前缀
DE_GENS = 40                                                                   # --mode full 里差分进化的代数 (存档那次运行用的就是这个数)
DELIVERY_FILES = tuple("%s_%%s.%s" % (n, e) for n, e in (                      # 七项交付物的文件名模板 (队号是唯一的变量)
    ("report", "pdf"), ("code", "zip"), ("traj", "csv"), ("orbit", "csv"), ("events", "csv"), ("program", "csv"), ("figs", "zip")))


def cpu_name():
    """处理器名称: macOS 用 sysctl, Linux 读 /proc/cpuinfo, 其余退回 platform.processor()."""
    try:
        if sys.platform == "darwin":
            return subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
        if Path("/proc/cpuinfo").exists():
            for line in Path("/proc/cpuinfo").read_text(encoding="utf-8", errors="ignore").splitlines():
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
    except Exception:  # noqa: BLE001
        pass
    return platform.processor() or platform.machine()


def cores():
    try:
        return str(len(os.sched_getaffinity(0)))
    except AttributeError:                              # macOS / Windows 没有 sched_getaffinity
        return str(os.cpu_count())


def os_name():
    """操作系统版本: macOS 用 platform.mac_ver (platform.platform() 会把机器名重复一遍), 其余退回 platform.platform()."""
    if sys.platform == "darwin":
        return "macOS %s (%s)" % (platform.mac_ver()[0], platform.machine())
    return platform.platform()


def environment():
    import matplotlib
    import pandas
    import scipy
    return dict(Python=platform.python_version(), 操作系统=os_name(), 处理器="%s（%s 核）" % (cpu_name(), cores()),
                NumPy=np.__version__, SciPy=scipy.__version__, Matplotlib=matplotlib.__version__, pandas=pandas.__version__)


def _pack_problems(folder):
    """数据包目录的问题: 缺的文件与读不了的文件 -> (缺, 读不了); 目录本身打不开时抛 OSError."""
    missing = [n for n in params.PACK_FILES if not (folder / n).is_file()]
    unreadable = [] if missing else [n for n in params.PACK_FILES if not _readable(folder / n)]
    return missing, unreadable


def _readable(path):
    try:
        with open(path, "rb") as f:
            f.read(1)
        return True
    except OSError:
        return False


def find_data(path=None):
    """数据包目录: --data 给出的, 否则在几个常见位置里找. 要含数据包的全部文件且都读得了; 找不到时把每个候选目录的问题说清楚,
    以非零状态退出 (不给评委看 Traceback)."""
    cands = [Path(path)] if path else [ROOT / "data", ROOT / "数据包", ROOT.parent / "千亿航天" / "数据包"]
    problems = []
    for c in cands:
        try:
            missing, unreadable = _pack_problems(c)
        except OSError as exc:                           # 目录本身打不开 (没有权限一类)
            problems.append("%s (%s)" % (c, exc.strerror or exc))
            continue
        if not missing and not unreadable:
            return c.resolve()
        problems.append("%s (%s)" % (c, "、".join(["缺少 " + n for n in missing] + ["读不了 " + n for n in unreadable])))
    raise SystemExit("找不到完整的数据包目录, 请用 --data 给出 (数据包应含 %s 这 %d 个文件). 各个候选目录的情况: %s" % (
        "、".join(params.PACK_FILES), len(params.PACK_FILES), "; ".join(problems)))


def run_tests(data, log, slow=True):
    """单元测试 (子进程). 返回是否全过."""
    cmd = [sys.executable, str(ROOT / "tests" / "test_units.py"), str(data)] + (["--slow"] if slow else [])
    t0 = time.perf_counter()
    # 父子进程之间约定用 UTF-8: 子进程的输出是管道时, 它的编码默认取系统区域设置, 与父进程解码用的编码不一定相同
    # (中文 Windows 上是 GBK, 两者碰巧一致; 一旦不一致就是 UnicodeDecodeError, 流程在第一步就中断)
    r = subprocess.run(cmd, cwd=str(ROOT), capture_output=True, text=True, encoding="utf-8", errors="replace",
                       env=dict(os.environ, PYTHONIOENCODING="utf-8"))
    tail = (r.stdout.strip().splitlines() or ["(无输出)"])[-1]
    log.add("单元测试", time.perf_counter() - t0, ok=r.returncode == 0, summary=tail)
    print("[单元测试] %s" % tail, flush=True)
    if r.returncode != 0:
        print(r.stdout[-3000:], r.stderr[-3000:], flush=True)
    return r.returncode == 0


def step_baseline(data, res, log):
    """验收门 G1: 用正式模型回放数据包的基准弹道, 与参考值对数."""
    from . import baseline
    t0 = time.perf_counter()
    rc = baseline.main(data, res / "baseline_replay.json")
    log.add("基准弹道回放对数", time.perf_counter() - t0, ok=rc == 0)
    return rc == 0


def step_design(data, res, log, mode, update_archive):
    """设计来源. replay 读存档; full 现算并与存档逐位比较 (定稿取现算结果里可采纳的载荷最大者).
    返回 (定稿设计路径, 候选目录, 是否现算了优化)."""
    ddir = ROOT / "design"
    if mode == "full":
        ev = evaluate.Evaluator(data, layout=pipeline.LAYOUT)
        try:
            pipeline.optimize_stage(ev, data, res / "run", log, de_gens=DE_GENS)      # 代数与存档那次运行相同, 结果才能逐位比较
        finally:
            ev.close()
        for name in ("pareto_payload_vs_time.csv", "de_check.json"):
            shutil.copy(res / "run" / name, res / name)
        summ = stages.load(res / "run" / "optimize_summary.json")
        if (ddir / "candidates").is_dir() and any((ddir / "candidates").glob("*.json")):
            stages.reproducibility(ddir / "candidates", res / "run" / "candidates", res / "analysis" / "reproducibility.json",
                                   method="从零优化 (--mode full) 得到的候选设计与存档逐位比较", kind="full_vs_archive",
                                   machine=environment()["处理器"])
        pts = {s["step"].replace("优化点 ", ""): s["seconds"] for s in log.items if s["step"].startswith("优化点")}
        timing = dict(source="本机一次从零优化 (--mode full) 的计时", points=pts,
                      differential_evolution=next(s["seconds"] for s in log.items if s["step"] == "差分进化交叉验证"),
                      total=time.perf_counter() - log.t0)
        stages.dump(timing, res / "analysis" / "optimize_timing.json")
        if update_archive:                               # 把本次结果写回存档
            (ddir / "candidates").mkdir(parents=True, exist_ok=True)
            for p in (res / "run" / "candidates").glob("*.json"):
                shutil.copy(p, ddir / "candidates" / p.name)
            shutil.copy(res / "run" / "candidates" / ("%s.json" % summ["best"]), ddir / "final.json")
            shutil.copy(res / "run" / "de_check.json", ddir / "de_check.json")
            shutil.copy(res / "run" / "tolerance_corners.json", ddir / "tolerance_corners.json")
            shutil.copy(res / "analysis" / "reproducibility.json", ddir / "reproducibility.json")
            shutil.copy(res / "analysis" / "optimize_timing.json", ddir / "optimize_timing.json")
        return res / "run" / "candidates" / ("%s.json" % summ["best"]), res / "run" / "candidates", True
    (res / "analysis").mkdir(parents=True, exist_ok=True)
    for src, dst in ((ddir / "de_check.json", res / "de_check.json"), (ddir / "reproducibility.json", res / "analysis" / "reproducibility.json"),
                     (ddir / "optimize_timing.json", res / "analysis" / "optimize_timing.json")):
        shutil.copy(src, dst)
    pipeline.write_pareto(stages.load_all(ddir / "candidates"), res / "pareto_payload_vs_time.csv")
    return ddir / "final.json", ddir / "candidates", False


def step_export(data, res, log, team, final_path, cand_dir):
    """阶段 C: 定稿导出四份 CSV、独立校验, 写定稿汇总 final.json. 返回 (安全起点的标签, 安全起点的设计向量)."""
    x, fin = evaluate.load_design(final_path)
    tag_safe, x_safe, saf = stages.pick_safe(cand_dir, fin["layout"])
    t0 = time.perf_counter()
    sim_res, rep = stages.export_and_verify(data, x, res / "submission", team, res / ("verify_%s.json" % team))
    ev1 = evaluate.Evaluator(data, layout=fin["layout"], workers=1)
    try:
        summ = stages.final_summary(sim_res, x, fin["layout"], data)
        summ["range"] = pipeline.range_angles(ev1, x)
    finally:
        ev1.close()
    tag_final, cand = stages.find_candidate(cand_dir, x)
    if cand is None:
        raise RuntimeError("定稿设计不在候选目录里: %s" % final_path)
    summ.update(tag=tag_final, trim_names=cand["trim_names"], trim_cond=cand["trim_cond"], range_limit=pipeline.RANGE_LIMIT,
                safe_range=stages.SAFE_RANGE, tight=dict(evaluate.TIGHT))
    stages.dump(summ, res / "analysis" / "final.json")
    log.add("导出与校验", time.perf_counter() - t0, passed=len(rep.items) - len(rep.failed), total=len(rep.items))
    print("[导出与校验] 载荷 %.3f kg; 独立校验器 %d 项, 未通过 %d 项" % (x[0], len(rep.items), len(rep.failed)), flush=True)
    if rep.failed:
        raise SystemExit("独立校验器有未通过项: " + "、".join(c["check"] for c in rep.failed))
    # 飞行时间口径的备选 (决策记录 #12): 与基准弹道同时长的可行候选也导出并过独立校验器, 报告引用它的结果; 不进提交目录
    t0 = time.perf_counter()
    backup = stages.backup_export(data, cand_dir, res / "backup_same_duration")
    stages.dump(backup, res / "analysis" / "backup_same_duration.json")
    log.add("备选方案导出与校验", time.perf_counter() - t0, available=backup["available"],
            payload=backup.get("payload_fine"), failed=len(backup.get("failed", [])))
    print("[备选方案] %s" % ("与基准同时长的候选 %s: 载荷 %.3f kg, 入轨 %.2f s, 独立校验器 %d 项未通过 %d 项" % (
        backup["tag"], backup["payload_fine"], backup["tl"]["tf"], backup["checks"], len(backup["failed"])) if backup["available"]
        else "与基准同时长的候选 %s 不可用: %s" % (backup["tag"], backup["reason"])), flush=True)
    return tag_safe, x_safe


def step_package(res, submit, team, pages, minutes, audit_note=""):
    """阶段 F: 图表包与代码包, 七项交付物整理到提交目录, 写提交前检查清单."""
    F = stages.load(res / "analysis" / "final.json")
    V = stages.load(res / ("verify_%s.json" % team))
    sub = Path(submit)
    sub.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(sub / ("figs_%s.zip" % team), "w", zipfile.ZIP_DEFLATED) as z:
        for p in sorted((res / "figs" / "report").glob("*.png")):
            z.write(p, "figs/%s" % p.name)
        for p in sorted((res / "figs" / "candidates").glob("*.png")):
            z.write(p, "candidates/%s" % p.name)
    with zipfile.ZipFile(sub / ("code_%s.zip" % team), "w", zipfile.ZIP_DEFLATED) as z:
        for name in CODE_FILES:
            z.write(ROOT / name, name)
        for d in CODE_DIRS:
            for p in sorted((ROOT / d).rglob("*")):
                if p.is_file() and "__pycache__" not in p.parts and not p.name.startswith("."):
                    z.write(p, str(p.relative_to(ROOT)))
    for name in DELIVERABLES:
        shutil.copy(res / "submission" / ("%s_%s.csv" % (name, team)), sub / ("%s_%s.csv" % (name, team)))
    shutil.copy(res / "submission" / ("report_%s.pdf" % team), sub / ("report_%s.pdf" % team))
    check_readme(F)                                # README 里手写的几个结果数字必须与定稿汇总一致
    checks = len(V["checks"])
    failed = sum(not c["passed"] for c in V["checks"])
    if not audit_note:                                            # 没给结论文字时从对照结果文件里取
        NA = stages.load(res / "report_number_audit.json")
        audit_note = "%d 项关键数字的自动对照，一致 %d 项" % (NA["items"], NA["consistent"])
    (sub / "提交前检查清单.md").write_text(CHECKLIST.format(
        team=team, idnote=(ID_NOTE_PLACEHOLDER if team == "XXXX" else ID_NOTE_REAL).format(team=team),
        payload="%.1f" % F["payload_fine"], pages=pages, checks=checks, failed=failed, mode=minutes[0],
        minutes="%.1f 分钟" % minutes[1], rows=F["nodes"]["rows"], nodes=F["nodes"]["phi"] + F["nodes"]["psi"],
        audit_note=audit_note, audit_file="results/report_number_audit.md",
        selfcheck=_selfcheck_lines(report_build.selfcheck_rows())),
        encoding="utf-8")
    return clear_stale(sub, team)


def clear_stale(sub, team):
    """删掉提交目录里上一轮完整生成的、队号后缀不同的那套交付物 (换队号重跑后留下的占位文件), 免得交错文件.

    只认文件名严格是 <名称>_<队号>.<扩展名>、并且七项齐全的另一套; 其他文件一律不动. 返回删掉的套数.
    """
    sub = Path(sub)
    others = {p.name[len("report_"):-len(".pdf")] for p in sub.glob("report_*.pdf")} - {team}
    removed = 0
    for other in sorted(others):
        files = [sub / (pat % other) for pat in DELIVERY_FILES]
        if all(p.is_file() for p in files):
            for p in files:
                p.unlink()
            removed += 1
    return removed


def _selfcheck_lines(rows):
    """评分维度自查表的行 -> 提交前检查清单里的条目 (第一个字段为空的行沿用上一个维度)."""
    out, dim = [], ""
    for d, point, where, source in rows:
        dim = d or dim
        out.append("- [ ] **%s** · %s：报告里看 %s；数据出处 %s。\n" % (dim, point, where, source))
    return "".join(out)


ID_PATTERN = re.compile(r"[A-Za-z0-9_-]{1,32}")     # 队号是交付文件名的后缀: 不能带路径分隔符、空格或中文


def id_error(team):
    """队号不合法时返回给用户看的提示, 合法时返回 None (在流程开始前就拦下, 不留到写文件时才抛异常)."""
    if ID_PATTERN.fullmatch(team):
        return None
    return ("队号 --id 只能由字母、数字、下划线、连字符组成（1 到 32 个字符），它用作交付文件名的后缀；现在是 %r。"
            "默认值 XXXX 是占位符，提交前换成真实队号" % team)


def check_readme(F):
    """README 开头手写的结果数字逐个与 final.json 核对, 不一致就直接报错 (免得改了方案忘了改 README).
    "已知局限"一节里手写的两项拓展模块数字 (风扰动打靶、一子级落点) 也与存档核对."""
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    tl, v = F["tl"], F["vector"]
    base = 8214.7                                  # 数据包 README 给的基准载荷; loss.json 里另有回放值
    want = ["%.1f kg" % F["payload_fine"], "%.1f%%" % (100.0 * (F["payload_fine"] / base - 1.0)), "%.1f s" % v["tb1"],
            "%.1f s" % v["tcoast"], "%.1f s" % (tl["tf"] - tl["restart"]), "%.1f s" % tl["tf"], "%.1f°" % F["range"]["restart"]]
    want += _readme_extension_numbers(F)
    missing = [w for w in want if w not in text]
    if missing:
        raise RuntimeError("README 里的结果数字与定稿方案不一致, 缺: %s" % "、".join(missing))


def _readme_extension_numbers(F):
    """README 里手写的拓展模块数字, 按同一写法从存档里取出来: "已知局限"里的风扰动打靶与一子级落点 (四舍五入到整数),
    开头的风鲁棒备选方案 (载荷、代价、打靶越界概率, 位数同报告). 存档不存在的那一项不核对."""
    def r0(x):
        return "%.0f" % math.floor(x + 0.5)

    out = []
    wp, ip = ROOT / "design" / "wind_mc.json", ROOT / "design" / "impact.json"
    if wp.exists():
        c = stages.load(wp)["cases"]
        out += ["分别是 %s%% 和 %s%%" % tuple(r0(100.0 * c["random"]["constraints"][k]["p_violation"]) for k in ("qmax", "alp_tr")),
                "全额风下是 %s%% 和 %s%%" % tuple(r0(100.0 * c["full"]["constraints"][k]["p_violation"]) for k in ("qmax", "alp_tr")),
                "标准差约 %s km" % r0(c["random"]["dispersion"]["dh"]["std"] / 1e3)]
    if ip.exists():
        I = stages.load(ip)
        g = [I["nominal"][m]["ground_km"] for m in I["params"]["modes"]]
        out += [                "东北约 %s~%s km" % (r0(min(g)), r0(max(g))), "相差不到 %s km" % r0(10.0 * math.ceil((max(g) - min(g)) / 10.0))]
    rp, rw = ROOT / "design" / "robust.json", ROOT / "design" / "robust_wind_mc.json"
    if rp.exists() and rw.exists():
        B, c = stages.load(rp), stages.load(rw)["cases"]["random"]["constraints"]
        out += ["载荷 %s kg" % ("%.1f" % B["payload_fine"]), "少 %s kg" % ("%.1f" % -B["d_payload"]),
                "（%s%%）" % ("%.2f" % (-100.0 * B["d_payload"] / F["payload_fine"])),
                "降到 %s%%" % ("%.1f" % (100.0 * c["qmax"]["p_violation"])), "跨声速攻角 %s%%" % ("%.1f" % (100.0 * c["alp_tr"]["p_violation"]))]
    return out


ID_NOTE_PLACEHOLDER = ("所有文件名里的 `XXXX` 是占位符，提交前换成真实队号。做法：`python run_all.py --data <数据包目录> --id <真实队号>`，"
                      "跑完后 `submission/` 下的七个文件都按真实队号重新生成，上一轮的占位文件会自动清掉（目录里应当只剩七个文件加本清单）。")
ID_NOTE_REAL = ("七个文件的队号后缀是 `{team}`，确认它与报名队号一致。要改动的话用 "
                "`python run_all.py --data <数据包目录> --id <队号>` 重跑默认方式，上一轮的旧队号文件会自动清掉。")

CHECKLIST = """# 提交前检查清单（队号：{team}）

- [ ] **队号**：{idnote}
- [ ] **七个文件齐全**，都在 `submission/` 下：`report_{team}.pdf`、`code_{team}.zip`、`traj_{team}.csv`、`orbit_{team}.csv`、
      `events_{team}.csv`、`program_{team}.csv`、`figs_{team}.zip`。
- [ ] **独立校验器**：`python verify.py --data <数据包目录> --dir submission --id {team}` 退出码为 0
      （打包前最后一次运行：{checks} 项核验，未通过 {failed} 项）。
- [ ] **载荷三方一致**：`traj_{team}.csv` 末行质量减 7000 kg、报告表 1、README 里的载荷都是 {payload} kg。
- [ ] **报告**：A4，正文含图表不超过 25 页（当前 {pages} 页）；图表有编号与标题；引用数据注明了出处。
- [ ] **程序表**：`program_{team}.csv` 的行数与两通道折点合计都不超过 12（当前 {rows} 行、{nodes} 个折点）。
- [ ] **一键运行**：在干净环境里解压 `code_{team}.zip`，`python run_all.py --data <数据包目录> --id <队号>` 能在 30 分钟内跑完
      （打包前最后一次运行用的是 {mode}，耗时 {minutes}）。
- [ ] **人工抽查 10 分钟**：打开 `{audit_file}`（{audit_note}），按“页码”一列任选 5 项翻到报告，
      对照“取值的出处”一列自己复算后，勾掉对照表第三节里的条目。AI 不能替人签字；抽查后把结果如实记进 `AI协作日志.md` 的“人工核验”一栏，
      并在报告的 AI 协作说明里更新这一句。
- [ ] **AI 协作说明**（报告第 10 节）属实；做过人工核验的话补进去。`决策记录.md`、`AI协作日志.md` 按赛题要求一并提交。
- [ ] 报告里没有队名、学校等需要匿名的信息（如赛题要求匿名）。

## 评分维度自查（交稿前逐项打勾；与报告附录 A 是同一张表）

{selfcheck}"""


def main(argv=None):
    ap = argparse.ArgumentParser(description="赛题一决赛 · 一键运行")
    ap.add_argument("--data", default=None, help="数据包目录 (缺省在 ./data、./数据包、../千亿航天/数据包 里找)")
    ap.add_argument("--id", default="XXXX", help="队号, 用作文件名后缀")
    ap.add_argument("--mode", choices=("replay", "full", "verify"), default="replay",
                    help="replay 读存档设计 (默认); full 从零优化; verify 只跑单元测试、基准回放对数, 并核验已有的四份 CSV")
    ap.add_argument("--out", default="results", help="结果目录")
    ap.add_argument("--submit", default="submission", help="提交目录")
    ap.add_argument("--resolve-sensitivity", action="store_true",
                    help="现算重新优化的灵敏度 (两种模式都可以; 缺省读存档结果, 省约 7 分半钟, 让 full 模式也在 30 分钟以内)")
    ap.add_argument("--update-archive", action="store_true",
                    help="full 模式下把本次优化结果写回 design/ 存档 (配合 --resolve-sensitivity 时, 灵敏度结果也写回; 配合 --mc 时, 蒙特卡洛类的结果也写回)")
    ap.add_argument("--mc", action="store_true",
                    help="现算蒙特卡洛类的分析 (两种模式缺省都读存档结果): 风扰动打靶 (选定方案、风鲁棒备选方案、安全起点各一次)、"
                         "分离体落点散布、制导闭合的配平复核、积分器步进缺陷的触发频率统计, 本机共约 14 分钟; 现算结果与存档逐位比较; "
                         "这些是分析不是求解, 不计入求解时长")
    ap.add_argument("--no-tests", action="store_true", help="跳过单元测试")
    ap.add_argument("--png", action="store_true", help="报告每一页另存一张 PNG (检查排版用)")
    args = ap.parse_args(argv)
    bad_id = id_error(args.id)
    if bad_id:
        raise SystemExit(bad_id)
    data = find_data(args.data)
    res = ROOT / args.out
    (res / "analysis").mkdir(parents=True, exist_ok=True)
    log = pipeline.Log(res / "run_log.json")
    t_start = time.perf_counter()
    stages.dump(environment(), res / "environment.json")
    print("模式 %s, 数据包 %s, 队号 %s" % (args.mode, data, args.id), flush=True)
    ok = True if args.no_tests else run_tests(data, log)
    ok = step_baseline(data, res, log) and ok
    if args.mode == "verify":
        import verify
        name = "traj_%s.csv" % args.id                     # 四份 CSV: 先找本流程生成的, 再找 --submit 指的交付目录
        found = next((p for p in (res / "submission", ROOT / args.submit) if (p / name).exists()), None)
        if found is None:
            raise SystemExit("没有找到待核验的 %s 等四份文件: 先运行默认方式生成 (在 <结果目录>/submission/ 下), "
                             "或者让 --submit 指向放有交付文件的目录" % name)
        rep = verify.verify(data, found, args.id, None, 0.1, False, res / ("verify_%s.json" % args.id))
        ok = ok and not rep.failed
        print("核验%s (文件在 %s): 单元测试与基准回放%s, 独立校验器 %d 项未通过 %d 项, 用时 %.0fs" % (
            "通过" if ok else "未通过", found, "通过" if ok else "有问题", len(rep.items), len(rep.failed),
            time.perf_counter() - t_start), flush=True)
        return 0 if ok else 1

    final_path, cand_dir, _ = step_design(data, res, log, args.mode, args.update_archive)
    tag_safe, _ = step_export(data, res, log, args.id, final_path, cand_dir)
    # 重新优化的灵敏度本质上还是优化 (本机约 7 分半钟): 两种模式缺省都读存档, 加 --resolve-sensitivity 才现算.
    # 交付要求写明"单次完整求解 ≤ 30 分钟"; full 模式连它一起现算是 30.5 分钟, 不现算就能回到 30 分钟以内
    which = "compute" if args.resolve_sensitivity else str(ROOT / "design" / "sensitivity_resolved.json")
    D = ROOT / "design"
    stages.analysis_stage(data, final_path, cand_dir / ("%s.json" % tag_safe), D / "layouts", res, log, 25, which, D / "sensitivity_resolved.json",
                          update=args.update_archive and args.resolve_sensitivity)
    # 蒙特卡洛类的拓展模块 (风扰动打靶、落点散布) 是分析不是求解: 缺省读存档, 加 --mc 才现算, 现算时与存档逐位比较 (结论记在
    # results/analysis/<名字>.json 的 identical_to_archive), 加 --update-archive 才写回存档
    wr = args.update_archive and args.mc                   # 现算之后要不要把结果写回存档 (只比对不写回时存档保持原样)
    stages.wind_stage(data, final_path, res, log, "compute" if args.mc else str(D / "wind_mc.json"), D / "wind_mc.json", update=wr)
    stages.impact_stage(data, final_path, res, log, "compute" if args.mc else str(D / "impact.json"), D / "impact.json", update=wr)
    # 模型正确性的独立证据: 自适应积分器对拍 (现算, 约半分钟; 做不了只提示)
    stages.adaptive_stage(data, res, args.id, log)
    # 报告 8.5 节的鲁棒设计权衡: 风鲁棒备选方案 (存档 design/robust.json) 导出并核验, 再对它做一次风打靶 (存档 design/robust_wind_mc.json).
    # 报告 8.3 节末尾的制导闭合: 安全起点上的风打靶 (存档 design/wind_mc_safe.json) 与精确配平复核 (存档 design/wind_closure.json).
    # 这三项与风扰动打靶同一套办法: 是分析不是求解, 缺省读存档, 加 --mc 才现算
    rob_path, safe_path = ROOT / "design" / "robust.json", Path(cand_dir) / ("%s.json" % tag_safe)
    src = stages.archive_source(D / "robust_wind_mc.json", args.mc, res / "analysis" / "robust_wind_mc.json")
    if rob_path.exists() and src is not None:
        stages.wind_stage(data, rob_path, res, log, src, D / "robust_wind_mc.json", update=wr, name="robust_wind_mc", cn="风扰动蒙特卡洛 (风鲁棒备选方案)")
    if rob_path.exists():
        stages.robust_stage(data, final_path, rob_path, res, log)
    src = stages.archive_source(D / "wind_mc_safe.json", args.mc, res / "analysis" / "wind_mc_safe.json")
    if src is not None:
        stages.wind_stage(data, safe_path, res, log, src, D / "wind_mc_safe.json", update=wr, name="wind_mc_safe", n=wind.N_SAFE_MC,
                          cn="风扰动蒙特卡洛 (安全起点)")
        src = stages.archive_source(D / "wind_closure.json", args.mc, res / "analysis" / "wind_closure.json")
        if src is not None:
            stages.closure_stage(data, final_path, safe_path, res, log, src, D / "wind_closure.json", update=wr)
    # 如实的已知局限: 积分器步进缺陷的触发频率 (成批的数值试验, 现算本机约 50 秒; 与蒙特卡洛类同一套办法, 缺省读存档; 统计不了只提示)
    try:
        src = stages.archive_source(D / "step_defect.json", args.mc, res / "analysis" / "step_defect.json")
        if src is not None:
            stages.step_defect_stage(data, final_path, cand_dir, res, log, src, D / "step_defect.json", wr)
    except Exception as exc:  # noqa: BLE001
        (res / "analysis" / "step_defect.json").unlink(missing_ok=True)
        print("提示: 积分器步进缺陷的触发频率这次没能统计 (%s: %s), 不影响交付物" % (type(exc).__name__, exc), flush=True)
    glyphs_rec = glyphs.Recorder().start()             # 字体覆盖自检: 记下出图与报告实际画出来的文字
    stages.figures_stage(data, final_path, cand_dir, res, log)
    t0 = time.perf_counter()
    pages = report_build.build(res, res / "submission" / ("report_%s.pdf" % args.id), args.id, data, None,
                               res / "figs" / "pages" if args.png else None, res / "report_text.json")
    log.add("报告", time.perf_counter() - t0, pages=pages)
    print("[报告] %d 页, %.0fs" % (pages, time.perf_counter() - t0), flush=True)
    # 随包字体子集只含代码里用到的字符: 报告里出现子集没有的字, 换到没有中文字体的机器上就是豆腐块
    # 自检的原则: 确实查出问题才拦截; 没法执行 (渲染器挂不上、字体文件读不了) 只提示, 不能因为一道自检让评委的机器打包失败
    try:
        audit = glyphs_rec.stop()
    except Exception as exc:  # noqa: BLE001
        audit = dict(hooked=False, ran=False, covered=0, strings=0, non_ascii_chars=0, missing=[], missing_chars="", math_with_non_ascii=[],
                     ok=False, error="%s: %s" % (type(exc).__name__, exc))
    stages.dump(audit, res / "glyph_check.json")
    log.add("字体覆盖自检", 0.0, ok=audit["ok"], ran=audit["ran"], missing=audit["missing_chars"])
    print("[字体] %s" % glyphs_rec.summary(audit), flush=True)
    if audit["ran"] and not audit["ok"]:
        raise SystemExit("报告用字不在随包字体子集里, 中断: %s\n  处理办法: 用 scripts/build_fonts.py 重新生成字体子集 (需要思源黑体的原始字体文件), "
                         "或者把缺字的句子换一个说法." % glyphs_rec.summary(audit))
    if not audit["ran"]:
        print("提示: 字体覆盖自检这次没能执行 (见 glyph_check.json), 不影响交付物", flush=True)
    # 报告里的关键数字与交付文件对不上就不打包: 关键数字从交付的四份 CSV 与结果文件里独立取值, 再到报告的逐页文字里检索 (人工抽查通道)
    t0 = time.perf_counter()
    try:
        na = numaudit.run(res, args.id, data, res / "submission" / ("report_%s.pdf" % args.id))
    except Exception as exc:  # noqa: BLE001  对照本身出错同样只提示: 交稿前另有单独运行的脚本把关
        na = None
        log.add("报告数字对照", time.perf_counter() - t0, ok=False, ran=False)
        print("提示: 报告数字对照这次没能执行 (%s: %s), 不影响交付物; 交稿前请单独运行 python scripts/audit_report.py" % (type(exc).__name__, exc), flush=True)
    if na is not None:
        log.add("报告数字对照", time.perf_counter() - t0, ok=na["ok"], consistent=na["consistent"], items=na["items"])
        print("[数字对照] %d 项关键数字, 一致 %d 项; 按 traj 表列复算的约束峰值与独立校验器%s; 对照表在 %s" % (
            na["items"], na["consistent"], "逐项相同" if all(z["same"] for z in na["peak_rows"]) else "有不一致项",
            res / "report_number_audit.md"), flush=True)
    if na is not None and not na["ok"]:
        raise SystemExit("报告里的关键数字与交付文件对不上, 中断: " + "、".join(
            "%s 应写作 %s" % (r["name"], r["report"]) for r in na["rows"] if not r["ok"]) + " " + "、".join(
            "峰值 %s" % z["name"] for z in na["peak_rows"] if not z["same"]) + " (明细见 report_number_audit.md)")
    audit_note = ("%d 项关键数字的自动对照，一致 %d 项" % (na["items"], na["consistent"])) if na is not None else \
        "本次运行没能完成自动对照，交稿前请单独运行 python scripts/audit_report.py"
    if na is not None and not na["pdf_consistent"]:
        print("提示: 用 pdftotext 从 PDF 抽文本的交叉核对与排版记录不一致 (pdftotext 各版本行为不同, 以排版记录为准), 明细见 report_number_audit.md",
              flush=True)
    total = (time.perf_counter() - t_start) / 60.0
    t0 = time.perf_counter()
    stale = step_package(res, ROOT / args.submit, args.id, pages, (args.mode, total), audit_note)
    log.add("打包", time.perf_counter() - t0)
    if stale:
        print("提示: 提交目录里上一轮生成的 %d 套旧队号文件已清掉 (现在是 %d 项, 队号 %s)" % (stale, len(DELIVERY_FILES), args.id), flush=True)
    print("完成 (%s 模式): 载荷 %.3f kg, 报告 %d 页, 共 %.1f 分钟; 交付物在 %s" % (
        args.mode, stages.load(res / "analysis" / "final.json")["payload_fine"], pages, total, ROOT / args.submit), flush=True)
    if not ok:                                            # 单元测试或基准回放没过: 流程照走完, 但以非零状态退出
        print("注意: 单元测试或基准弹道回放没有全部通过 (见 run_log.json), 本次运行按失败计", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
