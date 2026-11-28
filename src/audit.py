"""报告数字对照 (人工抽查的通道): 从交付的四份 CSV 与结果文件里独立取出关键数字, 逐个到报告的文字里去找, 记下页码,
写成 results/report_number_audit.md (给人看的对照表) 与 results/report_number_audit.json (给检查清单用的结论).

独立取值
--------
能从交付文件算的都从交付文件算 (载荷、终端量、约束峰值与发生时刻、事件时刻、轨道根数、程序表行数): 评委复算时看到的就是这些数;
其余取自结果文件 (校验明细、损失分解、J2、风扰动打靶、落点). 都不经过报告生成代码 (report_build) 的取数与格式化.
报告里的写法由同一个数按规定位数四舍五入得到: 报告里的数若与文件不符 (手抄错了、改了方案没同步报告), 按这个写法在报告里就找不到.
约束峰值另外与独立校验器的结果逐项比: 本模块按 traj 表列复算一遍, 与 verify_<队号>.json 里的峰值、裕度百分比应当相同.

报告文字的来源
--------------
results/report_text.json: 排版器写报告时逐页记下的每一行文字与每一个表格单元, 不依赖外部工具, 各机器都有.
本机装有 pdftotext 时, 再从 PDF 本身抽一遍文本交叉核对 (页码以它为准); 页数直接数 PDF 文件里的页对象.
"""
import csv
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

from . import params, report_build

PEAK_KEYS = ("qmax", "alp_tr", "alp_max", "nx1", "nx2", "nymax", "alp_rate")
VERIFY_KEY = dict(qmax="q_kPa", alp_tr="alp_transonic_deg", alp_max="alp_max_deg", nx1="nx_stage1_g", nx2="nx_stage2_g",
                  nymax="ny_abs_g", alp_rate="alp_rate_deg_s")     # 本模块的峰值键 -> verify.py 写在核验明细里的键
LIMIT_OF = dict(qmax="q_max", alp_tr="alpha_tr", alp_max="alpha_max", nx1="nx1_max", nx2="nx2_max", nymax="ny_max", alp_rate="alpha_rate")
MET_CN = dict(qmax="动压", alp_tr="跨声速攻角", alp_max="攻角 (全程)", nx1="一级轴向过载", nx2="二级轴向过载", nymax="法向过载", alp_rate="攻角变化率")
MET_UNIT = dict(qmax="kPa", alp_tr="°", alp_max="°", nx1="g", nx2="g", nymax="g", alp_rate="°/s")
SPOT = ("入轨有效载荷", "终端高度", "终端速度", "终端轨道倾角", "动压峰值", "跨声速攻角峰值", "一级轴向过载峰值")     # 建议人工抽查的几项


def fmt(x, d):
    """定小数位, 不写负零."""
    s = "%.*f" % (d, x)
    return s[1:] if s.startswith("-") and float(s) == 0.0 else s


def table_peaks(t, alp, ma, q, nx, ny, eng, tl, lim):
    """按 traj 表列的口径取各约束的峰值及其时刻 (与独立校验器核查 traj 表的算法相同).

    0.5 s 网格上的值, 抛离事件的重复时刻只取一行; 跨声速段按马赫数窗口取; 一级轴向过载只取一级段 (eng == 1) 的行.
    单位: 动压 Pa, 角度 deg, 过载 g. tl 用到二级一次点火、二级一次关机、二次点火的时刻; 返回 {峰值键: 值, "t_" + 峰值键: 时刻}.
    """
    t, alp, ma, q, nx, ny = (np.asarray(a, float) for a in (t, alp, ma, q, nx, ny))
    eng = np.asarray(eng)
    uniq = np.concatenate([[True], np.diff(t) > 0.0])
    tu, au = t[uniq], alp[uniq]
    eng2 = ((tl["ign"] - 1e-9 <= t) & (t < tl["seco1"] - 1e-9)) | (t >= tl["restart"] - 1e-9)      # 校验器对事件行的记法
    tr = (ma >= lim.ma_tr[0]) & (ma <= lim.ma_tr[1])
    out = {}
    for key, vals, mask in (("qmax", q, None), ("alp_tr", alp, tr), ("alp_max", alp, None), ("nx1", nx, eng == 1), ("nx2", nx, eng2),
                            ("nymax", np.abs(ny), None)):
        idx = np.arange(len(t)) if mask is None else np.flatnonzero(mask)
        k = int(idx[int(np.argmax(vals[idx]))]) if len(idx) else None
        out[key], out["t_" + key] = (float(vals[k]), float(t[k])) if k is not None else (0.0, 0.0)
    rate = np.abs(np.diff(au)) / np.diff(tu)
    k = int(np.argmax(rate)) if len(rate) else None
    out["alp_rate"], out["t_alp_rate"] = (float(rate[k]), float(tu[k])) if k is not None else (0.0, 0.0)
    return out


def peaks_from_csv(res_dir, team, lim):
    """只读交付的四份 CSV, 按校验器的口径取各约束的峰值与时刻 -> {"peaks": 峰值字典, "rows": traj 各行, "events": {事件: 时刻}, "eng": 各行发动机状态}."""
    sub = Path(res_dir) / "submission"
    rows = list(csv.DictReader(open(sub / ("traj_%s.csv" % team), encoding="utf-8")))
    ev = {r["Event"]: float(r["T[s]"]) for r in csv.DictReader(open(sub / ("events_%s.csv" % team), encoding="utf-8"))}

    def num(k):
        return np.array([float(r[k]) for r in rows])

    t = num("T[s]")
    tl = dict(ign=ev["二级一次点火"], seco1=ev["二级一次关机"], restart=ev["二级二次点火"])      # 事件名 -> 仿真里的时序键名
    eng = np.where(t < ev["一级关机"] - 1e-9, 1, np.where((tl["ign"] - 1e-9 <= t) & (t < tl["seco1"] - 1e-9) | (t >= tl["restart"] - 1e-9), 2, 0))
    return dict(t=t, rows=rows, events=ev, eng=eng,
                peaks=table_peaks(t, num("ALP[deg]"), num("Ma"), num("Q[kPa]") * 1e3, num("NX[g]"), num("NY[g]"), eng, tl, lim))


def pdf_pages(path):
    """PDF 的页数: 数文件里的页对象 (页字典不压缩; 不依赖 PDF 库)."""
    return len(re.findall(rb"/Type\s*/Page[^s]", Path(path).read_bytes()))


def pdf_text(path):
    """用 pdftotext 逐页抽文本 -> {页码: 文本}; 本机没有这个工具时返回 None."""
    exe = shutil.which("pdftotext")
    if not exe:
        return None
    try:
        out = subprocess.run([exe, "-layout", "-enc", "UTF-8", str(path), "-"], capture_output=True, timeout=120).stdout.decode("utf-8", "replace")
    except (OSError, subprocess.SubprocessError):
        return None
    return {i + 1: p for i, p in enumerate(out.split("\f")) if p.strip()}


def find(pattern, pages):
    """在逐页文本里找一个数或一个短语 (前后不能紧挨着别的数字或小数点) -> 出现它的页码列表.

    文本里的空白 (包括换行) 先折叠成单个空格, 短语里各段之间允许任意空白: 排版折行会把 "共 10 行" 拆成 "共 10" 与 "行" 两行,
    PDF 抽出来的文本也是一行一条. 不能直接去掉换行, 那样表格里相邻两格的数字会粘在一起.
    """
    body = r"\s*".join(re.escape(tok) for tok in pattern.split(" "))
    rx = re.compile(r"(?<![\d.])" + body + r"(?![\d.])")
    return sorted(p for p, text in pages.items() if rx.search(re.sub(r"\s+", " ", text)))


def items(res_dir, team, pack, c):
    """对照表里的每一项 -> [(名称, 独立取值, 取值的出处, 报告里应出现的写法, 所在位置), ...]."""
    R, _ = params.DataPack(Path(pack)).load()
    A, sub = Path(res_dir) / "analysis", Path(res_dir) / "submission"
    load = lambda name: json.loads((A / name).read_text(encoding="utf-8"))  # noqa: E731
    csv_rows = lambda path: list(csv.DictReader(open(path, encoding="utf-8")))  # noqa: E731
    last, ev, peaks = c["rows"][-1], c["events"], c["peaks"]
    mpl = float(last["M[kg]"]) - R.s2_burnout_mass
    base = float(csv_rows(Path(pack) / "ref_trajectory.csv")[-1]["M[kg]"]) - R.s2_burnout_mass
    orb = csv_rows(sub / ("orbit_%s.csv" % team))[0]
    prog = csv_rows(sub / ("program_%s.csv" % team))
    V = json.loads((Path(res_dir) / ("verify_%s.json" % team)).read_text(encoding="utf-8"))
    L, J, W, I = load("loss.json"), load("j2.json"), load("wind_mc.json"), load("impact.json")
    rnd, tcoast = W["cases"]["random"], ev["二级二次点火"] - ev["二级一次关机"]
    T, F = "traj_%s.csv" % team, "events_%s.csv" % team
    tab = lambda key: "表 %d" % report_build.tab_no(key)      # noqa: E731  表号取自报告的登记顺序, 报告加了表也不会指错
    it = [
        ("入轨有效载荷 (kg)", mpl, "`%s` 末行 M[kg] 减 %d (数据包的终端扣除质量)" % (T, R.s2_burnout_mass), fmt(mpl, 1), "摘要、" + tab("key")),
        ("相对基准弹道的提升 (%)", 100.0 * (mpl / base - 1.0), "上面的载荷除以数据包参考弹道的载荷 %s kg 减 1" % fmt(base, 2),
         "%+.1f%%" % (100.0 * (mpl / base - 1.0)), "摘要、" + tab("key")),
        ("终端高度 (km)", float(last["Altitude[m]"]) / 1e3, "`%s` 末行 Altitude[m] 除以 1000" % T, fmt(float(last["Altitude[m]"]) / 1e3, 4), tab("key")),
        ("终端速度 (m/s)", float(last["VI[m/s]"]), "`%s` 末行 VI[m/s]" % T, fmt(float(last["VI[m/s]"]), 4), tab("key")),
        ("终端轨道倾角 (°)", float(last["INC[deg]"]), "`%s` 末行 INC[deg]" % T, fmt(float(last["INC[deg]"]), 5), tab("key")),
        ("入轨时刻 (s)", float(last["T[s]"]), "`%s` 末行 T[s]" % T, fmt(float(last["T[s]"]), 2), tab("key") + "、" + tab("events")),
        ("一级关机时刻 (s)", ev["一级关机"], "`%s` 第 2 行 T[s]" % F, fmt(ev["一级关机"], 2), tab("events")),
        ("二级一次关机时刻 (s)", ev["二级一次关机"], "`%s` 第 6 行 T[s]" % F, fmt(ev["二级一次关机"], 2), tab("events")),
        ("滑行时长 (s)", tcoast, "`%s` 里二次点火时刻减一次关机时刻" % F, fmt(tcoast, 3), tab("key")),
        ("半长轴 (km)", float(orb["a[km]"]), "`orbit_%s.csv` 的 a[km]" % team, fmt(float(orb["a[km]"]), 3), tab("orbit")),
        ("轨道周期 (s)", float(orb["Period[s]"]), "`orbit_%s.csv` 的 Period[s]" % team, fmt(float(orb["Period[s]"]), 2), tab("orbit")),
    ]
    for key in PEAK_KEYS:                                   # 约束峰值: 按 traj 表列复算 (校验器的口径)
        v = peaks[key] / 1e3 if key == "qmax" else peaks[key]
        it.append(("%s峰值 (%s, traj 表列)" % (MET_CN[key], MET_UNIT[key]), v, "`%s` 的 ALP / Ma / Q / NX / NY 列按校验器的口径复算" % T,
                   fmt(v, 4), tab("met") + "（约束裕度总表）"))
    it += [
        ("独立校验器的核验项数", float(len(V["checks"])), "`verify_%s.json` 的 checks 条数" % team, "%d 项核验" % len(V["checks"]), "摘要、" + tab("verify")),
        ("程序表行数", float(len(prog)), "`program_%s.csv` 的数据行数" % team, "共 %d 行" % len(prog), "4.4 节"),
        ("选定方案的重力损失 (m/s)", L["optimized"]["total"]["gravity"], "`loss.json` 的 optimized.total.gravity", fmt(L["optimized"]["total"]["gravity"], 1),
         tab("loss") + "、第 1 节"),
        ("计入 J2 后的轨道倾角偏差 (°)", J["final"]["deviation"]["dinc"], "`j2.json` 的 final.deviation.dinc", "%+.4f" % J["final"]["deviation"]["dinc"], "8.1 节"),
        ("风扰动下入轨高度散布的标准差 (km, 只含随机部分)", rnd["dispersion"]["dh"]["std"] / 1e3,
         "`wind_mc.json` 的 cases.random.dispersion.dh.std 除以 1000", fmt(rnd["dispersion"]["dh"]["std"] / 1e3, 2), tab("wind_disp") + "、8.3 节"),
        ("风扰动下动压的越界概率 (%, 只含随机部分)", 100.0 * rnd["constraints"]["qmax"]["p_violation"],
         "`wind_mc.json` 的 cases.random.constraints.qmax.p_violation 乘 100", "%.1f%%" % (100.0 * rnd["constraints"]["qmax"]["p_violation"]), tab("wind_viol") + "、8.3 节"),
        ("一子级落点离发射点的距离 (km, 翻滚等效口径)", I["nominal"]["tumbling"]["ground_km"], "`impact.json` 的 nominal.tumbling.ground_km",
         fmt(I["nominal"]["tumbling"]["ground_km"], 1), tab("impact_modes") + "、8.4 节"),
    ]
    it += extension_items(res_dir, A, W, R, mpl, tab)
    return it, V


def extension_items(res_dir, A, W, R, mpl_main, tab):
    """第三轮新增内容的对照项 (8.5 节、2.5 节、8.3 节末尾). 对应的结果文件不在的项不列 (这些文件都是可选的), 所以条数随内容增减.

    res_dir: 结果目录; A: 其下的 analysis; W: 定稿设计的打靶结果; R: 火箭参数 (取二级燃尽后的质量); mpl_main: 定稿方案的载荷; tab: 表号函数.
    """
    from .stages import ROBUST_TEAM
    load = lambda name: json.loads((A / name).read_text(encoding="utf-8"))  # noqa: E731
    opt = lambda name: load(name) if (A / name).exists() else None          # noqa: E731
    csv_rows = lambda path: list(csv.DictReader(open(path, encoding="utf-8")))  # noqa: E731
    B, RM, WR, AD, CL = opt("backup_robust.json"), opt("robust_margin.json"), opt("robust_wind_mc.json"), opt("adaptive_replay.json"), opt("wind_closure.json")
    it = []
    if AD is not None:
        it.append(("自适应积分器对拍: 交付弹道的最大位置差 (m)", AD["adaptive"]["pos"]["max"], "`adaptive_replay.json` 的 adaptive.pos.max",
                   fmt(AD["adaptive"]["pos"]["max"], 3), tab("replay") + "、2.5 节"))
        k1 = next(z for z in AD["rk4"] if abs(z["dt"] - 0.1) < 1e-9)
        it.append(("校验器的 RK4 重放 (0.1 s) 相对精确解的最大位置差 (m)", k1["vs_adaptive"]["pos"]["max"],
                   "`adaptive_replay.json` 的 rk4 里 dt = 0.1 那一项的 vs_adaptive.pos.max", fmt(k1["vs_adaptive"]["pos"]["max"], 3), tab("replay") + "、2.5 节"))
    if CL is not None:
        loss = (np.array(W["cases"]["random"]["samples"]) @ np.array(CL["final"]["first_order"]["inverse"]).T)[:, 0]     # 载荷损失 = (J⁻¹ dev)[0]
        s = float(np.std(loss, ddof=1))
        it.append(("制导闭合后载荷代价的标准差 (kg, 定稿设计, 只含随机部分, 一阶估计)", s,
                   "`wind_mc.json` 的 random 组全部样本的终端偏差右乘 `wind_closure.json` 的 final.first_order.inverse, 第 0 列的标准差", fmt(s, 1),
                   tab("closure") + "、8.3 节"))
        S = CL["safe"]
        Ji, ok = np.array(S["first_order"]["inverse"]), [r for r in S["rows"] if r["case"] == "random" and r["trim_res"] < 1e-2]
        if ok:
            d = np.array([-r["dw"][0] for r in ok]) - np.array([(Ji @ np.array(r["dev_before"]))[0] for r in ok])
            rms = float(np.sqrt(np.mean(d * d)))
            it.append(("安全起点上精确配平与一阶估计的载荷代价之差 (kg, 均方根, 只含随机部分)", rms,
                       "`wind_closure.json` 的 safe 组: 收敛样本的 dw[0] 与 (inverse × dev_before)[0] 之差的均方根", fmt(rms, 2), tab("closure") + "、8.3 节"))
    if RM is not None:
        c = W["cases"]["random"]
        for key, cn in (("qmax", "动压"), ("alp_tr", "跨声速攻角")):
            fr = max(float(np.quantile(np.array(c[pk][key]) - W["nominal"][pk][key], 0.95)) for pk in ("peaks", "peaks_integrator")) / W["tolerance"][key]
            it.append(("把越界概率压到 5%% 所需的%s裕度 (%%, 两种峰值口径里较大的一个)" % cn, 100.0 * fr,
                       "`wind_mc.json` 的 random 组逐样本风致增量 (样本峰值减名义峰值) 的 95%% 分位数, 两种口径取大, 除以规则限值", "%.2f%%" % (100.0 * fr),
                       tab("margin_target") + "、8.5 节"))
        bb = RM.get("backup") or {}
        for k, lab in (("p90", "90%"), ("p99", "99%")):
            o = (bb.get("others") or {}).get(k)
            if o and o["feasible"]:
                it.append(("载荷代价: 目标 %s 不越界, 两项同时收紧 (kg)" % lab, -o["d_payload"], "`robust_margin.json` 的 backup.others.%s.d_payload 取负" % k,
                           fmt(-o["d_payload"], 1), tab("margin_target") + "、8.5 节"))
        if bb.get("available"):
            it.append(("风鲁棒备选方案的载荷代价 (kg)", -bb["d_payload"], "`robust_margin.json` 的 backup.d_payload 取负", fmt(-bb["d_payload"], 1),
                       tab("margin_target") + "、8.5 节"))
    if B and B.get("available"):
        rob_csv = Path(res_dir) / "backup_robust" / ("traj_%s.csv" % ROBUST_TEAM)
        if rob_csv.exists():
            mpl = float(csv_rows(rob_csv)[-1]["M[kg]"]) - R.s2_burnout_mass
            it.append(("风鲁棒备选方案的载荷 (kg)", mpl, "`backup_robust/traj_%s.csv` 末行 M[kg] 减 %d" % (ROBUST_TEAM, R.s2_burnout_mass), fmt(mpl, 1),
                       tab("robust_check") + "、8.5 节"))
            it.append(("风鲁棒备选方案的载荷代价 (kg, 按两张 traj 表末行复算)", mpl_main - mpl, "定稿方案的载荷减风鲁棒备选方案的载荷", fmt(mpl_main - mpl, 1),
                       tab("robust_check") + "、8.5 节"))
        it.append(("风鲁棒备选方案的跨声速攻角峰值 (°, 积分器口径)", B["met"]["alp_tr"], "`backup_robust.json` 的 met.alp_tr", fmt(B["met"]["alp_tr"], 3),
                   tab("robust_check") + "、8.5 节"))
    for name, cn in (("robust_wind_mc.json", "风鲁棒备选方案"), ("robust_wind_mc_iter1.json", "风鲁棒备选方案第一次迭代的设计")):
        Wx = opt(name)
        if Wx is None:
            continue
        c = Wx["cases"]["random"]
        for key, what in (("qmax", "动压"), ("alp_tr", "跨声速攻角")):
            p = float(np.mean(np.array(c["peaks"][key]) > Wx["tolerance"][key]))
            it.append(("%s的%s越界概率 (%%, 只含随机部分, traj 表列口径)" % (cn, what), 100.0 * p,
                       "`%s` 的 random 组逐样本峰值 (%s) 超过规则限值的样本比例" % (name, key), "%.1f%%" % (100.0 * p), tab("robust_check") + "、8.5 节"))
    return it


def peak_check(c, V, lim):
    """按 traj 表列复算的约束峰值 <-> 独立校验器明细里的峰值与裕度百分比 -> [(名称, 本模块, 校验器, 裕度 (本模块), 裕度 (校验器), 是否相同)]."""
    out = []
    for key in PEAK_KEYS:
        mine = c["peaks"][key] / 1e3 if key == "qmax" else c["peaks"][key]
        theirs, limit = V["metrics"][VERIFY_KEY[key]], getattr(lim, LIMIT_OF[key]) / (1e3 if key == "qmax" else 1.0)
        m1, m2 = 100.0 * (1.0 - mine / limit), V["metrics"]["constraint_margin_pct"][VERIFY_KEY[key]]
        out.append((MET_CN[key] + " (%s)" % MET_UNIT[key], mine, theirs, m1, m2,
                    abs(mine - theirs) <= 1e-9 * max(1.0, abs(theirs)) and abs(m1 - m2) <= 1e-9))
    return out


def run(res_dir, team, pack, pdf):
    """做一遍对照, 写 results/report_number_audit.md 与 .json -> 结论字典 (ok: 全部一致)."""
    R_ = Path(res_dir)
    lim = params.DataPack(Path(pack)).load()[1]
    c = peaks_from_csv(R_, team, lim)
    it, V = items(R_, team, pack, c)
    mine = {}                                               # 排版器逐页记下的文字 -> {页码: 文本}
    for page, text in json.loads((R_ / "report_text.json").read_text(encoding="utf-8")):
        mine.setdefault(int(page), []).append(str(text))
    mine = {p: "\n".join(v) for p, v in mine.items()}
    from_pdf = pdf_text(pdf)
    rows = []
    for name, value, source, form, where in it:
        p1 = find(form, mine)
        p2 = find(form, from_pdf) if from_pdf is not None else None
        rows.append(dict(name=name, value=float(value), source=source, report=form, pages_log=p1, pages_pdf=p2, where=where,
                         ok=bool(p1)))                 # 一致与否以排版记录为准; pdftotext 的检索结果只作交叉核对
    pc = [dict(name=a, mine=b, verify=d, margin_mine=e, margin_verify=g, same=bool(h)) for a, b, d, e, g, h in peak_check(c, V, lim)]
    res = dict(pdf=str(pdf), pages=pdf_pages(pdf), pages_logged=len(mine), items=len(rows), consistent=sum(r["ok"] for r in rows),
               pdf_text="pdftotext" if from_pdf is not None else "none", peak_rows=pc, rows=rows, team=team)
    # pdf_consistent: 用 pdftotext 从 PDF 抽文本的交叉核对与排版记录是否吻合. pdftotext 各版本的行为不尽相同, 所以它只提示不拦截:
    # ok 只看排版记录 (它记的就是画到页面上的文字) 与峰值复算; strict_ok 另外要求交叉核对也吻合 (单独运行的脚本用).
    res["pdf_consistent"] = from_pdf is None or (len(from_pdf) == res["pages"] == res["pages_logged"] and all(r["pages_pdf"] for r in rows))
    res["ok"] = res["consistent"] == res["items"] and all(z["same"] for z in pc) and res["pages_logged"] > 0
    res["strict_ok"] = res["ok"] and res["pdf_consistent"] and res["pages"] == res["pages_logged"]
    (R_ / "report_number_audit.json").write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    (R_ / "report_number_audit.md").write_text(markdown(res, rows), encoding="utf-8")
    return res


def markdown(res, rows):
    """对照表 (Markdown)."""
    same = all(z["same"] for z in res["peak_rows"])
    L = ["# 报告数字对照表（人工抽查通道）", "",
         "报告 `%s`，共 %d 页（数 PDF 文件里的页对象）。" % (Path(res["pdf"]).name, res["pages"]), "",
         "- **怎么做的**：表一每个数的“独立取值”不经过报告生成代码，直接从交付文件或结果文件里取；再按规定位数四舍五入得到“报告里的写法”，"
         "到报告的逐页文字里检索，记下页码。报告里的数若与文件不符，按这个写法就找不到。",
         "- **报告文字的来源**：排版器写报告时逐页记下的每一行与每个表格单元（`results/report_text.json`，%d 页）；%s。" % (
             res["pages_logged"], "另用 pdftotext 从 PDF 本身抽了一遍文本交叉核对，“PDF 核对”一列是它找到的页码" if res["pdf_text"] != "none"
             else "本机没有 pdftotext，没有做 PDF 文本交叉核对（页码取自排版记录）"),
         "- **结论**：%d 项，一致 %d 项，不一致 %d 项；按 traj 表列复算的约束峰值与独立校验器%s。" % (
             res["items"], res["consistent"], res["items"] - res["consistent"], "逐项相同" if same else "有不一致项"), "",
         "## 一、关键数字", "",
         "| # | 量 | 独立取值 | 取值的出处 | 报告里的写法 | 页码 | PDF 核对 | 结果 | 所在位置 |", "|---|---|---|---|---|---|---|---|---|"]
    if not res.get("pdf_consistent", True):           # 交叉核对与排版记录对不上: 紧接在结论那一行后面单独提一行
        k = next(i for i, z in enumerate(L) if z.startswith("## 一、"))
        L[k:k] = ["- **交叉核对不一致**：用 pdftotext 从 PDF 抽出的文本与排版记录对不上（“PDF 核对”一列里有“未找到”），请翻到对应页人工看一眼。", ""]
    for i, r in enumerate(rows, 1):
        L.append("| %d | %s | %.7g | %s | `%s` | %s | %s | %s | %s |" % (
            i, r["name"], r["value"], r["source"], r["report"], "、".join(map(str, r["pages_log"])) or "未找到",
            ("、".join(map(str, r["pages_pdf"])) or "未找到") if r["pages_pdf"] is not None else "—", "一致" if r["ok"] else "**不一致**", r["where"]))
    L += ["", "页码是出现该写法的全部页码。", "", "## 二、约束峰值：按 traj 表列复算 ↔ 独立校验器", "",
          "| 约束 | 本模块复算 | 校验器明细 | 裕度 %（本模块） | 裕度 %（校验器） | 结果 |", "|---|---|---|---|---|---|"]
    for z in res["peak_rows"]:
        L.append("| %s | %.6f | %.6f | %s | %s | %s |" % (z["name"], z["mine"], z["verify"], "%+.4f" % z["margin_mine"], "%+.4f" % z["margin_verify"],
                                                        "相同" if z["same"] else "**不一致**"))
    L += ["", "报告 4.2 节的约束裕度总表里“traj 表列峰值”一列就是这一组数（四舍五入到 4 位小数，表一已逐项检索）；“积分器峰值”一列是步中点采样的"
          "真峰值，动压与攻角的峰比表列值略大，裕度按两种口径里较小的算。", "",
          "## 三、人工抽查（约 10 分钟）", "",
          "AI 不能替人签字。从表一里任选 5 项（下面列了建议的 7 项），按“页码”翻到报告，对照“取值的出处”自己复算后打勾；"
          "抽查后在 `AI协作日志.md` 的“人工核验”一栏如实补记。", ""]
    L += ["- [ ] 第 %d 项 %s：报告第 %s 页，写作 `%s`" % (i, r["name"], r["pages_log"][0] if r["pages_log"] else "—", r["report"])
          for i, r in enumerate(rows, 1) if r["name"].startswith(SPOT)]
    return "\n".join(L) + "\n"
