"""一键流程 (run_all.py 的实现): 核验 -> 优化 -> 导出 -> 校验 -> 分析 -> 出图 -> 报告.

每一步把结果写到 results/ 下, 并把耗时记入 results/run_log.json.
优化阶段的路线:
  1. 初值: 把数据包的基准飞行程序投影到主布局 (seed.from_baseline). 只用数据包, 不依赖任何预先算好的解.
  2. 在基准时序 (tb1 = 166.19 s) 上求一次最大载荷 (高抛族).
  3. 沿二级一次点火时长 tb1 延续上升 (扁平族): 载荷单调上升, 直到二次点火逼近程序角参考系的 90 度航程奇异点
     (式 4-11 的参考方向是瞄准方向在当地水平面的投影, 飞过 90 度航程后反向, 攻角约束无法再全程满足).
  4. 不固定时序的自由求解, 确认峰值; 峰值取与奇异点保持距离 (RANGE_LIMIT) 的可行点里载荷最大者.
  5. 从峰值点出发, 按滑行时长向两侧延续出 Pareto 网格 (固定滑行时长, tb1 自由).
  6. 差分进化交叉验证峰值点.
  7. 容差利用估值: 其余设计不变, 只把终端条件挪到规则容差盒的角点上重新配平.
"""
import csv
import json
import time
from pathlib import Path

import numpy as np

from . import design, evaluate, geometry, optimize, params, seed
from .simulate import EV_RESTART, EV_TF

LAYOUT = "P8Y2"                 # 主布局: 俯仰 8 + 偏航 2; 程序表 10 行, 两通道折点合计 12 个 (节点数的两种读法都满足)
CHAIN_TB1 = (178.0, 186.0, 191.0, 193.5, 194.5, 195.0, 195.1, 195.2)   # 延续路径 (s): 从基准时序爬向扁平族
DROP = 0.03                   # 延续中载荷下跌超过这个比例视为落进了别的局部解, 步长折半重来
RANGE_LIMIT = 89.5              # 二次点火处航程角上限 (度): 与参考系奇异点 (90 度) 至少保持 0.5 度
COAST_GRID = (40.0, 90.0, 160.0, 250.0, 352.13, 500.0, 700.0, 900.0, 1100.0, 1400.0)   # Pareto 网格: 滑行时长 (s)
CORNERS = {                     # 规则容差盒 (表 4-2) 上的角点, 各向内缩 1% (与过程约束的内缩裕度一致): 高度、速度、弹道倾角、倾角
    "下限角点 490.1 km / 7563.1 m/s": dict(h=490.1e3, v=7563.1, gamma=0.0, inc=55.0),
    "下限角点 + 倾角 54.505 度": dict(h=490.1e3, v=7563.1, gamma=0.0, inc=54.505),
    "下限角点 + 倾角 55.495 度": dict(h=490.1e3, v=7563.1, gamma=0.0, inc=55.495),
    "仅倾角 54.505 度": dict(h=500e3, v=7612.6, gamma=0.0, inc=54.505),
    "上限角点 509.9 km / 7563.1 m/s": dict(h=509.9e3, v=7563.1, gamma=0.0, inc=55.0),
}
PARETO_FIELDS = ["tag", "tb1", "tcoast", "tf", "payload", "feasible", "active", "dh", "dv", "dgamma", "dinc", "qmax_kpa",
                 "alp_tr", "alp_max", "nx1", "range_restart", "trim_names", "seconds"]


class Log:
    """计时与运行记录."""

    def __init__(self, path):
        self.path, self.items, self.t0 = Path(path), [], time.perf_counter()

    def add(self, step, seconds, **extra):
        self.items.append(dict(step=step, seconds=seconds, **extra))
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(dict(total_seconds=time.perf_counter() - self.t0, steps=self.items),
                                     ensure_ascii=False, indent=1, default=_default), encoding="utf-8")


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def dump(obj, path):
    """写 JSON (numpy 类型转成内建类型)."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=_default), encoding="utf-8")


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def vector(cand):
    """候选摘要 -> 设计向量."""
    return np.array([cand["vector"][n] for n in design.NAMES])


def range_angles(ev, x):
    """二次点火点与入轨点的航程角 (度): 自发射点起算的惯性地心角."""
    res = ev.fly(np.asarray(x, float))
    sim = evaluate.get_simulator(ev.pack, ev.layout)
    r0, _ = geometry.initial_state(sim.R.lat0, sim.R.lon0, sim.R.re, sim.R.omega)
    r0 /= np.linalg.norm(r0)
    out = {}
    for e in res.events:
        if e["name"] in (EV_RESTART, EV_TF):
            f = np.asarray(e["y"][:3], float)
            out["restart" if e["name"] == EV_RESTART else "tf"] = float(np.degrees(np.arccos(np.clip(np.dot(r0, f / np.linalg.norm(f)), -1, 1))))
    return out


def summary(ev, x, info, d):
    """一个候选设计的可序列化摘要."""
    ok, dev, viol = evaluate.check(d)
    return dict(layout=design.LAYOUT["name"], vector={n: float(x[i]) for n, i in design.INDEX.items()}, payload_fine=float(x[0]),
                feasible=bool(ok), violations=viol, terminal_dev=dev, tl=d.get("tl"), met=d.get("met"), events=d.get("events"),
                active=evaluate.active_set(d) if d.get("ok") else [], trim_names=list(info["trim_names"]), trim_cond=info["trim_cond"],
                stages=info["stages"], range=range_angles(ev, x) if ok else None)


def admissible(c):
    """可采纳的候选: 可行, 且二次点火处与参考系奇异点保持距离."""
    return bool(c["feasible"] and c["range"] and c["range"]["restart"] <= RANGE_LIMIT)


def solve_point(ev, x, fixed, maxiter):
    """求解一个设计点并在细步长上定稿 -> (设计向量, 评估摘要用的 info, 细步长评估)."""
    x, info = optimize.solve(ev, np.asarray(x, float), fixed=fixed, maxiter=maxiter)
    return optimize.polish(ev, x, info["trim_names"], dt=0.1) + (info,)


def print_point(tag, c):
    print("  [%-13s] 载荷 %9.3f %s tb1=%.3f 滑行=%7.2f t_f=%8.2f 二次点火航程角=%5.2f 活跃=%-28s %.0fs" % (
        tag, c["payload_fine"], "可行" if c["feasible"] else "不可行:" + ",".join(c["violations"])[:40],
        c["vector"]["tb1"], c["vector"]["tcoast"], c["tl"]["tf"] if c["tl"] else float("nan"),
        c["range"]["restart"] if c["range"] else float("nan"), "+".join(c["active"]), c["seconds"]), flush=True)


def pareto_rows(cands):
    """Pareto 表各行 (按入轨时刻排序)."""
    rows = []
    for tag, c in sorted(cands.items(), key=lambda kv: (kv[1]["tl"] or {}).get("tf", 0.0)):
        dev, met = c["terminal_dev"], c["met"] or {}
        rows.append(dict(tag=tag, tb1="%.3f" % c["vector"]["tb1"], tcoast="%.2f" % c["vector"]["tcoast"],
                         tf="%.2f" % c["tl"]["tf"] if c["tl"] else "", payload="%.3f" % c["payload_fine"],
                         feasible=c["feasible"], active="+".join(c["active"]),
                         **{k: "%.4g" % dev.get(k, float("nan")) for k in ("dh", "dv", "dgamma", "dinc")},
                         qmax_kpa="%.4f" % (met.get("qmax", float("nan")) / 1e3), alp_tr="%.4f" % met.get("alp_tr", float("nan")),
                         alp_max="%.4f" % met.get("alp_max", float("nan")), nx1="%.4f" % met.get("nx1", float("nan")),
                         range_restart="%.3f" % c["range"]["restart"] if c["range"] else "",
                         trim_names="+".join(c["trim_names"]), seconds="%.1f" % c["seconds"]))
    return rows


def write_pareto(cands, path):
    """写 results/pareto_payload_vs_time.csv (载荷随入轨时刻 / 滑行时长的 Pareto 表)."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=PARETO_FIELDS)
        w.writeheader()
        for r in pareto_rows(cands):
            w.writerow(r)


def tolerance_corners(ev, x, trim_names):
    """容差利用估值: 设计不变, 只把四项终端条件挪到容差盒的角点上重新配平 (包络定理下与重新优化等价到一阶)."""
    out = {}
    for name, tgt in CORNERS.items():
        xc, d = optimize.polish(ev, np.asarray(x, float), trim_names, dt=0.1, target=tgt)
        ok, dev, viol = evaluate.check_box(d)
        out[name] = dict(target=tgt, payload_fine=float(xc[0]), d_payload=float(xc[0] - x[0]), feasible=bool(ok), violations=viol,
                         terminal_dev=dev, vector={n: float(xc[i]) for n, i in design.INDEX.items()}, tl=d.get("tl"))
        print("  [容差估值]     %-30s 载荷 %9.3f (%+7.3f) %s" % (name, xc[0], xc[0] - x[0], "可行" if ok else "不可行:" + ",".join(viol)),
              flush=True)
    return out


def candidate_figures(ev, cands, fig_dir):
    """每个可行候选一页九宫格概览图 -> results/figs/candidates/<标签>.png. 返回 {标签: 路径}."""
    from . import plots
    sim = evaluate.get_simulator(ev.pack, ev.layout)
    Path(fig_dir).mkdir(parents=True, exist_ok=True)
    made = {}
    for tag, c in sorted(cands.items(), key=lambda kv: (kv[1]["tl"] or {}).get("tf", 0.0)):
        if not c["feasible"]:
            continue
        x = vector(c)
        res = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.5, dt_coast=5.0, record=0.5)
        path = Path(fig_dir) / ("%s.png" % tag)
        plots.overview(sim, res, float(x[1]), path, "候选 %s: 载荷 %.1f kg, 滑行 %.1f s, 入轨 %.1f s, 到限约束 %s" % (
            tag, c["payload_fine"], c["vector"]["tcoast"], c["tl"]["tf"], "、".join(ACTIVE_CN.get(k, k) for k in c["active"])))
        made[tag] = str(path)
    return made


ACTIVE_CN = dict(qmax="动压", alp_max="攻角", alp_tr="跨声速攻角", nx1="一级轴向过载", nx2="二级轴向过载", nymax="法向过载",
                 alp_rate="攻角变化率")


def optimize_stage(ev, pack, res_dir, log, layout=LAYOUT, chain=CHAIN_TB1, coast_grid=COAST_GRID, maxiter_scan=45,
                   maxiter_final=60, de_pop=30, de_gens=25):
    """优化阶段 (路线见模块说明). 返回 (最终设计向量, 候选字典, 最终候选的标签, 附加结果字典)."""
    design.use_layout(layout)
    res_dir, cands = Path(res_dir), {}

    def run_point(tag, x, fixed, maxiter):
        t0 = time.perf_counter()
        x, d, info = solve_point(ev, x, fixed, maxiter)
        cands[tag] = summary(ev, x, info, d)
        cands[tag]["seconds"] = time.perf_counter() - t0
        dump(cands[tag], res_dir / "candidates" / ("%s.json" % tag))
        log.add("优化点 %s" % tag, cands[tag]["seconds"], payload=cands[tag]["payload_fine"], feasible=cands[tag]["feasible"])
        print_point(tag, cands[tag])
        return x

    def climb(x, name, target, max_drop=DROP):
        """从可行解 x 出发把设计分量 name 延续到 target: 整步走不通就把步长逐次折半, 走通后再向目标继续.

        max_drop 不为 None 时 (用于沿 tb1 上升的延续), 载荷比出发点多跌了这么大比例就视为落进了别的局部解, 同样折半重来;
        沿滑行时长下行时载荷本来就会下降, 不设这条判据. 连续两轮都只能挪近不到 30% (或最小步长也走不通) 说明已经逼近
        可行域的边界, 不再纠缠.
        """
        x, slow = np.array(x, float), 0
        for _ in range(10):
            gap = target - x[design.INDEX[name]]
            if abs(gap) <= 1e-6 * max(1.0, abs(target)):
                break
            pay_from = float(x[0])
            for frac in (1.0, 0.5, 0.25, 0.125, 0.0625):
                xs = x.copy()
                xs[design.INDEX[name]] += gap * frac
                tag = "%s_%.2f" % (name, xs[design.INDEX[name]])
                xs = run_point(tag, xs, (name,), maxiter_scan)
                c = cands[tag]
                if admissible(c) and (max_drop is None or c["payload_fine"] >= (1.0 - max_drop) * pay_from):
                    x = xs
                    break
            else:                                   # 连最小步长都走不通: 这一族到这里为止
                break
            slow = slow + 1 if abs(target - x[design.INDEX[name]]) > 0.7 * abs(gap) else 0
            if slow >= 2:
                break
        return x

    x = run_point("tb1_166.19", seed.from_baseline(params.DataPack(pack), layout)[0], ("tb1",), maxiter_scan)
    for tb1 in chain:
        x = climb(x, "tb1", tb1)
    run_point("peak_free", x, (), maxiter_final)
    good = {k: c for k, c in cands.items() if admissible(c)}
    if not good:
        raise RuntimeError("延续路径上没有得到可行解: " + "; ".join("%s %s" % (k, c["violations"]) for k, c in cands.items()))
    anchor = max(good, key=lambda k: good[k]["payload_fine"])
    tc0 = good[anchor]["vector"]["tcoast"]
    # Pareto 网格: 从峰值点向两侧逐点延续 (每点固定滑行时长, 二级一次点火时长自由), 不可行的网格值如实记录
    for side in (sorted((tc for tc in coast_grid if tc <= tc0), reverse=True), sorted(tc for tc in coast_grid if tc > tc0)):
        x_side = vector(good[anchor])
        for tc in side:
            x_side = climb(x_side, "tcoast", tc, max_drop=None)
    good = {k: c for k, c in cands.items() if admissible(c)}
    best = max(good, key=lambda k: good[k]["payload_fine"])
    write_pareto(cands, Path(res_dir) / "pareto_payload_vs_time.csv")
    de = optimize.differential_evolution(ev, vector(cands[best]), pop=de_pop, gens=de_gens, verbose=True,
                                         trim_names=cands[best]["trim_names"])               # 交叉验证峰值点
    dump(de, res_dir / "de_check.json")
    log.add("差分进化交叉验证", de["seconds"], payload=de["payload_fine"], feasible=de["feasible"])
    print("  [差分进化]     载荷 %9.3f %s (起点 %9.3f), 种群 %d, %d 代, %.0fs" % (
        de["payload_fine"], "可行" if de["feasible"] else "不可行:" + ",".join(de["violations"]), de["seed_payload"],
        de_pop, de_gens, de["seconds"]), flush=True)
    corners = tolerance_corners(ev, vector(cands[best]), cands[best]["trim_names"])
    dump(corners, res_dir / "tolerance_corners.json")
    figs = candidate_figures(ev, cands, res_dir / "figs" / "candidates")
    dump(dict(best=best, payload=cands[best]["payload_fine"], figures=figs), res_dir / "optimize_summary.json")
    return vector(cands[best]), cands, best, dict(de=de, corners=corners, figures=figs)
