"""分析模块: 损失分解、灵敏度、拓展模块 (J2 引力场精化、回收预留) 与数值鲁棒性.

损失分解统一在惯性速度方向上定义 (v̂ · 加速度), 各项是恒等式中的真分量:
    d|v|/dt = (T/m) v̂·b̂ + v̂·(A/m) + v̂·g
    V_f - V_0 = Δv_ideal - L_steer - L_aero - L_grav
    Δv_ideal = ∫ T/m dt,   L_steer = ∫ (T/m)(1 - cos θ_T) dt  (θ_T: 推力方向与惯性速度的夹角),
    L_aero  = -∫ v̂·(A/m) dt,   L_grav = ∫ g sinγ dt.
表 3-3 中的总攻角 α 是相对大气速度定义的, 与 θ_T 相差一个牵连速度对应的角, 两者不混用.

灵敏度分两种口径:
  一阶 (first_order)   设计不变, 只重新配平四项终端条件. 最优点处一阶上等价于重新优化 (包络定理, 前提是活跃约束集不变).
  重新优化 (resolved)  在改动后的模型 / 限值 / 目标下从当前最优解出发再优化一遍, 是精确值.
"""
import csv
import dataclasses
import math
import time
from pathlib import Path

import numpy as np

from . import aero, columns, design, evaluate, impact, optimize, params
from .simulate import A_ETA, A_PHI, A_PSI, EV_IGN, EV_MECO, EV_RESTART, EV_SECO1, EV_TF, Program, Simulator

WINDOWS = ("stage1", "coast1", "burn1", "coast2", "burn2")
WINDOW_CN = dict(stage1="一级动力段", coast1="级间滑行段", burn1="二级一次点火段", coast2="二级滑行段", burn2="二级二次点火段")
ITEMS = ("ideal", "steer", "aero", "gravity")
ITEM_CN = dict(ideal="理想速度增量", steer="转向损失", aero="气动损失", gravity="重力损失")


class SerialEval:
    """单个仿真器的评估接口, 与并行评估器同构 (run), 供配平在单进程里使用."""

    def __init__(self, sim):
        self.sim = sim

    def run(self, xs, dt=0.5, dt_coast=5.0):
        out = []
        for x in xs:
            try:
                out.append(evaluate.digest(self.sim.fly(design.to_program(np.asarray(x, float)), float(x[0]), float(x[1]),
                                                           dt=dt, dt_coast=dt_coast), self.sim.R.re))
            except (ValueError, ZeroDivisionError, OverflowError) as exc:
                out.append(dict(ok=False, reason="%s: %s" % (type(exc).__name__, exc), mpl=float(x[0]), payload=None))
        return out


def retrim(sim, x, trim_names, target=None, dt=0.1):
    """在仿真器 sim 上 (可带扰动的火箭参数或 J2) 只重新配平四项终端条件 -> (新设计, 最大残差)."""
    x, res, _ = optimize.trim(SerialEval(sim), np.clip(np.asarray(x, float), *np.array(design.bounds()).T), names=trim_names,
                             dt=dt, dt_coast=dt, tol=1e-4, target=target)
    return x, res


# ---------------------------------------------------------------- 损失分解
def loss_breakdown(sim, res, az):
    """损失分解 (m/s), 惯性速度口径. res: 记录模式的仿真结果; 程序角与节流比取记录行上的实际值, 梯形积分."""
    R = sim.R
    t, y = res.t, res.y
    r, v, m = y[:, :3], y[:, 3:6], y[:, 6]
    vn = np.linalg.norm(v, axis=1)
    vh = v / vn[:, None]
    phi, psi, eta = res.aux[:, A_PHI], res.aux[:, A_PSI], res.aux[:, A_ETA]
    b = columns.thrust_direction(r, phi, psi, az, R.lat0, R.lon0)            # 推力方向 (惯性系)
    cos_t = np.clip(np.sum(b * vh, axis=1), -1.0, 1.0)                        # cos(theta_T)
    vrel = v - np.cross([0.0, 0.0, R.omega], r)
    vr = np.linalg.norm(vrel, axis=1)
    rho, sound, p = sim.atm.state(np.linalg.norm(r, axis=1) - R.re)
    on = rho > 0.0
    q = np.where(on, 0.5 * rho * vr * vr, 0.0)                                # 式 (4-9); 86 km 以上气动关闭
    ma = np.where(on, vr / np.where(on, sound, 1.0), 0.0)
    vrel_hat = columns.unit(vrel)
    alp = np.degrees(np.arccos(np.clip(np.sum(b * vrel_hat, axis=1), -1.0, 1.0)))   # 式 (4-12)
    cx, cy = sim.aero.eval(np.where(on, ma, sim.aero.ma[0]), alp)
    c = np.clip(np.sum(b * vrel_hat, axis=1), -1.0, 1.0)
    nhat = np.where(((1.0 - c * c > 1e-24) & on)[:, None], (b - c[:, None] * vrel_hat)
                    / np.sqrt(np.maximum(1.0 - c * c, 1e-30))[:, None], 0.0)       # 升力方向
    aero_f = (q * R.sref)[:, None] * (-cx[:, None] * vrel_hat + cy[:, None] * nhat)   # 式 (4-10)
    grav = -R.mu * r / np.linalg.norm(r, axis=1)[:, None] ** 3                   # 式 (4-4)
    p1 = R.s1_psl + (R.s1_pvac - R.s1_psl) * (1.0 - p / R.p0)                    # 式 (4-7)
    # (窗口, 是否点火段): 推力相关的两项只在点火段窗口内积分, 点火段的两端属于该点火段而不属于相邻的滑行段
    tl = res.tl
    bounds = dict(stage1=((0.0, tl["meco"]), True), coast1=((tl["meco"], tl["ign"]), False),
                  burn1=((tl["ign"], tl["seco1"]), True), coast2=((tl["seco1"], tl["restart"]), False),
                  burn2=((tl["restart"], tl["tf"]), True))
    # 推力在各点火段的闭区间上有效 (事件行记的是事件之后的发动机状态, 不能拿它判断推力是否为零).
    # 关机行上记录的节流比已经是 0, 而推力要到关机时刻才截止: 这三行的节流比取前一行的值
    eta = res.aux[:, A_ETA].copy()
    for t_end in (tl["meco"], tl["seco1"], tl["tf"]):
        k = int(np.argmin(np.abs(t - t_end)))
        eta[k] = eta[k - 1]
    firing = (t >= tl["meco"] * 0.0) & (t <= tl["meco"])
    for a, z in ((tl["ign"], tl["seco1"]), (tl["restart"], tl["tf"])):
        firing = firing | ((t >= a) & (t <= z))
    stage = np.where((t >= 0.0) & (t <= tl["meco"]), 1, np.where(firing, 2, 0))
    thrust = np.where(stage == 1, eta * p1, np.where(stage == 2, eta * R.s2_pvac, 0.0))
    at = thrust / m
    integ = dict(ideal=at, steer=at * (1.0 - cos_t), gravity=-np.sum(vh * grav, axis=1), aero=-np.sum(vh * aero_f, axis=1) / m)
    out = {}
    for name, ((a, z), firing) in bounds.items():
        w = (t >= a - 1e-9) & (t <= z + 1e-9)         # 含抛离事件的重复时刻行: 重复行之间 dt=0, 不贡献积分
        out[name] = {k: (0.0 if (k in ("ideal", "steer") and not firing)
                         else 0.5 * float(np.sum((integ[k][w][1:] + integ[k][w][:-1]) * np.diff(t[w])))) for k in integ}
    total = {k: sum(out[w][k] for w in bounds) for k in integ}
    d_v = float(vn[-1] - vn[0])
    s2 = stage == 2
    total.update(v0=float(vn[0]), vf=float(vn[-1]), dv=d_v,
                 residual=d_v - (total["ideal"] - total["steer"] - total["aero"] - total["gravity"]),
                 theta_max_deg=float(np.degrees(np.arccos(cos_t[stage > 0])).max()) if (stage > 0).any() else 0.0,
                 theta_max_s2_deg=float(np.degrees(np.arccos(cos_t[s2])).max()) if s2.any() else 0.0,
                 mass_err=float(y[-1, 6] - (R.s2_burnout_mass + res.payload())), dt=float(np.median(np.diff(t)[np.diff(t) > 0.0])))
    return dict(phases=out, total=total, windows=dict(bounds), tl=dict(tl), payload=float(res.payload()))


def baseline_ref_payload(pack):
    """数据包参考弹道的载荷: 参考表末行质量减二级燃尽后的质量 (与 README 的 8214.70 kg 一致)."""
    dp = params.DataPack(Path(pack))
    rocket, _ = dp.load()
    last = list(csv.DictReader(open(dp.ref_trajectory, encoding="utf-8")))[-1]
    return float(last["M[kg]"]) - rocket.s2_burnout_mass


def optimized_flight(sim, x, dt=0.05):
    """优化弹道的记录模式仿真 (损失分解与出图用)."""
    x = np.asarray(x, float)
    return sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=dt, dt_coast=dt, record=dt)


def baseline_flight(pack, dt=0.05):
    """回放数据包的基准弹道 (G1 条件), 记录间隔 dt. 返回 (积分器, 仿真结果)."""
    dp = params.DataPack(Path(pack))
    rocket, _ = dp.load()
    sim = Simulator(rocket, aero.AeroTable.load(dp.aero_table))
    nodes = tuple(("ABS", float(r["T[s]"]), float(r["PHI[deg]"])) for r in csv.DictReader(open(dp.baseline_program, encoding="utf-8")))
    b = params.BASELINE
    res = sim.fly(Program(phi=nodes, tb1=b["tb1"], tcoast=b["tcoast"]), b["mpl"], b["az"], dt=dt, record=dt, s1_glimit=4.0)
    if not res.ok:
        raise RuntimeError("基准弹道回放不完整: %s" % res.reason)
    return sim, res


# ---------------------------------------------------------------- 灵敏度
def first_order(sim, x, trim_names, cases):
    """一阶灵敏度: 每个情形改动火箭参数或目标 (或直接平移设计分量), 其余设计不变, 只重新配平四项终端条件.

    cases: [dict(name, rocket={字段: 新值}, target={h, v, gamma, inc}, shift={分量: 增量})], 三种改动可任意组合.
    """
    x = np.asarray(x, float)
    lo, hi = np.array(design.bounds()).T
    rows = []
    for c in cases:
        t0 = time.perf_counter()
        sim_p = Simulator(dataclasses.replace(sim.R, **c["rocket"]), sim.aero) if c.get("rocket") else sim
        x0 = x.copy()
        for k, d in (c.get("shift") or {}).items():
            x0[design.INDEX[k]] += d
        xt, res = retrim(sim_p, x0, trim_names, c.get("target"))
        d = evaluate.digest(sim_p.fly(design.to_program(xt), float(xt[0]), float(xt[1]), dt=0.1, dt_coast=0.1), sim_p.R.re)
        rows.append(dict(case=c["name"], payload_fine=float(xt[0]), d_payload=float(xt[0] - x[0]), trim_res=float(res),
                         endpoint=d.get("endpoint"), met=d.get("met"), tl=d.get("tl"), seconds=time.perf_counter() - t0))
    return float(x[0]), rows


def make_sim(ev):
    """与评估器 ev 同样的火箭参数、在当前进程里新建的积分器 (只重新配平用)."""
    return evaluate.make_simulator(ev.pack, ev.layout, ev.override)


def resolved(pack, x, trim_names, cases, fixed=(), maxiter=25, backoff_iter=15, verbose=False):
    """重新优化灵敏度: 每个情形在改动后的火箭参数 / 过程约束限值 / 节流下限 / 终端目标下, 从同一个起点出发再优化一遍.

    cases: [dict(name, rocket=..., tight={限值键: 新值}, eb_lo=节流下限, target=..., scale={分量: 缩放因子}, ramp=限值延续的级数)].
    scale 用来在起点上按比例挪动某个被固定的分量 (例如推力变大方差不变时, 二级一次点火时长要按同一比例缩短).
    各情形用同一流程、同一起点, 所以载荷差里不含 "重新优化没走到头" 的成分; 名义情形 (不做任何改动) 给出参照载荷.

    ramp (限值延续, 缺省不用): 起点不满足收紧后的限值时, optimize.solve 会把全部限值按同一倍数放宽到刚好让起点可行、再分级收到目标限值;
    放宽后的第一级高于规则限值, 外层优化会先跑向载荷更高、离目标可行域更远的另一族弹道, 后面收不回来 (实测: 动压与跨声速攻角的
    限值同时收紧 6% 的情形没有求到可行解). 给了 ramp (>= 1) 时改为: 把改动了的各项限值从内缩限值按几何级数分 ramp 级收到目标值,
    每一级直接在该级限值上求解 (optimize.solve_level, 不放宽; 迭代上限取一半), 从上一级的解出发, 末级就是目标限值 ——
    所以随后的 optimize.solve 起点可行, 不再触发放宽, 只做回退与终态配平.
    """
    x = np.asarray(x, float)
    layout = design.LAYOUT["name"]
    tight0, eb0 = dict(evaluate.TIGHT), tuple(design._VAL["eb"])
    rows = []
    for c in cases:
        t0 = time.perf_counter()
        ev = evaluate.Evaluator(pack, layout=layout, override=c.get("rocket"))
        ramp = int(c.get("ramp") or 0)
        try:
            evaluate.TIGHT.update(c.get("tight") or {})
            if c.get("eb_lo") is not None:
                design._VAL["eb"] = (float(c["eb_lo"]), 1.0, 1e-4, 0.05)
                design.use_layout(layout)
            x0 = x.copy()
            for k, f in (c.get("scale") or {}).items():
                x0[design.INDEX[k]] *= f
            if c.get("rocket") or c.get("target") or (c.get("scale") or {}):    # 先只重新配平, 让起点贴近改动后的可行域
                x0, _ = retrim(make_sim(ev), x0, trim_names, c.get("target"))
            for j in (range(1, ramp + 1) if ramp > 0 else ()):                  # 限值延续: 各级直接在该级限值上求解 (optimize.solve_level), 末级即目标限值
                evaluate.TIGHT.update({k: tight0[k] * (v / tight0[k]) ** (j / float(ramp)) for k, v in (c.get("tight") or {}).items()})
                x0, _ = optimize.solve_level(ev, x0, dict(evaluate.TIGHT), trim_names, fixed=fixed, maxiter=max(1, maxiter // 2),
                                             target=c.get("target"))
            evaluate.TIGHT.update(tight0)
            evaluate.TIGHT.update(c.get("tight") or {})                        # 最后一级: 目标限值
            xs, info = optimize.solve(ev, x0, fixed=fixed, maxiter=maxiter, backoff_iter=backoff_iter, trim_names=trim_names,
                                      target=c.get("target"), backoff_if_settled=True)
            xs, d = optimize.polish(ev, xs, trim_names, dt=0.1, target=c.get("target"))
        finally:
            evaluate.TIGHT.update(tight0)
            design._VAL["eb"] = eb0
            design.use_layout(layout)
            ev.close()
        lim = dict(tight0)
        lim.update(c.get("tight") or {})
        viol = [k for k, l in evaluate.INK.items() if d.get("met") and d["met"][k] > lim[l] * (1.0 + evaluate.NTOL)]
        if info["trim_res1"] >= 1e-2:
            viol.append("配平")
        if verbose:
            print("  [重新优化] %-22s 载荷 %9.3f (%+8.3f) %s  %.0fs" % (
                c["name"], xs[0], xs[0] - x[0], "可行" if not viol else "不可行:" + ",".join(viol), time.perf_counter() - t0), flush=True)
        rows.append(dict(case=c["name"], payload_fine=float(xs[0]), d_payload=float(xs[0] - x[0]), feasible=not viol,
                         violations=viol, trim_res=float(info["trim_res1"]), failed_start=bool(info.get("failed_start")),
                         endpoint=d.get("endpoint"), met=d.get("met"), tl=d.get("tl"), rule_met=d.get("met"),
                         vector={n: float(xs[i]) for n, i in design.INDEX.items()}, seconds=time.perf_counter() - t0,
                         stages=info["stages"]))
    return float(x[0]), rows


def robustness(sim, x, cases):
    """数值鲁棒性: 设计不变、不重新配平, 只改积分步长或给模型 / 初值一个微小扰动, 报告终端状态偏移.

    cases: [dict(name, rocket=..., aero=气动系数整体缩放, shift=..., dt=全程步长)].
    """
    x = np.asarray(x, float)
    ref = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.5, dt_coast=5.0)
    e0 = np.array(ref.endpoint())
    rows = []
    for c in cases:
        tab = sim.aero
        if c.get("aero"):
            tab = aero.AeroTable(tab.ma, tab.al, np.asarray(tab.cx) * c["aero"], np.asarray(tab.cy) * c["aero"])
        sim_p = Simulator(dataclasses.replace(sim.R, **(c.get("rocket") or {})), tab) if (c.get("rocket") or c.get("aero")) else sim
        xx = x.copy()
        for k, d in (c.get("shift") or {}).items():
            xx[design.INDEX[k]] += d
        step = c.get("dt")
        res = sim_p.fly(design.to_program(xx), float(xx[0]), float(xx[1]), dt=step, dt_coast=step) if step else \
            sim_p.fly(design.to_program(xx), float(xx[0]), float(xx[1]), dt=0.5, dt_coast=5.0)
        e = np.array(res.endpoint()) - e0
        rows.append(dict(case=c["name"], dh=float(e[0]), dv=float(e[1]), dgamma=float(e[2]), dinc=float(e[3]),
                         alp_max=float(res.met["alp_max"]), qmax=float(res.met["qmax"]), nx1=float(res.met["nx1"])))
    return rows


def _richford(a, b, c, key):
    """相邻三档 (步长依次折半) 的差 d1 = a - b、d2 = b - c、观测阶 p = log2(d1 / d2) 与外推极限; d1、d2 不同号时误差已落到噪声里, 阶记 None."""
    d1, d2 = a[key] - b[key], b[key] - c[key]
    if d1 * d2 <= 0.0 or d2 == 0.0:
        return d1, d2, None, None
    p = math.log(abs(d1 / d2)) / math.log(2.0)
    return d1, d2, p, c[key] + d2 / (2.0 ** p - 1.0)


def step_order(sim, x, steps=(2.0, 1.0, 0.5, 0.25, 0.125), fine=0.1, coast_steps=(80.0, 40.0, 20.0, 10.0, 5.0)):
    """积分步长的收敛阶: 设计不变、不重新配平, 两块.

    全程弹道: 步长 (滑行段同) 依次折半记终端高度与速度, 相邻三档按 Richardson 估计观测阶 (设误差 e(h) = C h^p, 两差之比是 2^p) 与外推极限,
    并给定稿导出用的步长 fine 相对外推极限的误差. 这条弹道的误差只有亚米级, 被大气层界面 (密度梯度不连续处) 上积分步的跨法打乱,
    阶不干净: 如实报告, 外推极限取含 fine 的那一组时也只作量级参考.
    滑行段 (只有中心引力, 光滑问题): 从二级一次关机时的状态出发, 用不同步长积分同样一段滑行时长, 看四阶 Runge-Kutta 的理论阶.
    """
    x = np.asarray(x, float)
    prog, mpl, az = design.to_program(x), float(x[0]), float(x[1])
    rows = []
    for h in list(steps) + [fine]:
        e = sim.fly(prog, mpl, az, dt=h, dt_coast=h).endpoint()
        rows.append(dict(dt=h, h=float(e[0]), v=float(e[1])))
    by = {r["dt"]: r for r in rows}
    seq = [by[h] for h in steps]                          # 只在依次折半的那几档里取三档 (fine 不参与)
    trip = [dict(steps=[a["dt"], b["dt"], c["dt"]], **dict(zip(("d1_h", "d2_h", "p_h", "limit_h"), _richford(a, b, c, "h"))),
                 **dict(zip(("d1_v", "d2_v", "p_v", "limit_v"), _richford(a, b, c, "v"))))
            for a, b, c in zip(seq, seq[1:], seq[2:])]
    half = [r for r in seq if r["dt"] <= steps[1]]            # 最粗的一档之外 (它的偏差比其余各档大一个量级)
    # 滑行段: 二级一次关机 -> 二次点火, 只有中心引力
    res = sim.fly(prog, mpl, az, dt=0.1, dt_coast=0.1, record=0.5)
    e1 = next(e for e in res.events if e["name"] == EV_SECO1)
    dur, body = res.tl["restart"] - res.tl["seco1"], impact.Body(sim.R, sim.atm, sim.aero, "vacuum", 1.0)
    rn = [dict(dt=h, r=float(np.linalg.norm(body.advance(e1["y"][:6], dur, h)[:3]))) for h in coast_steps]
    coast = [dict(steps=[a["dt"], b["dt"], c["dt"]], **dict(zip(("d1", "d2", "p", "limit"), _richford(a, b, c, "r")))) for a, b, c in zip(rn, rn[1:], rn[2:])]
    last = coast[-1]
    last = coast[-1]
    return dict(steps=rows, fine_dt=fine, dev_h=[r["h"] - by[fine]["h"] for r in rows], dev_v=[r["v"] - by[fine]["v"] for r in rows],
                triplets=trip, span_h=max(r["h"] for r in half) - min(r["h"] for r in half),
                span_steps=[min(r["dt"] for r in half), max(r["dt"] for r in half)],
                coast=dict(t0=float(e1["t"]), duration=float(dur), steps=rn, triplets=coast, limit=last["limit"],
                           fine_err=abs(rn[-1]["r"] - last["limit"]) if last["limit"] is not None else None, coarse_dt=coast_steps[0]))

# ---------------------------------------------------------------- 拓展模块
def j2_deviation(sim, x):
    """J2 拓展模块 (1): 设计不变、计入 J2 引力场重新积分 -> 终端状态的名义值、J2 值与偏差."""
    x = np.asarray(x, float)
    sim_j2 = Simulator(sim.R, sim.aero, j2=True)
    e0 = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.1, dt_coast=0.1).endpoint()
    e1 = sim_j2.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.1, dt_coast=0.1).endpoint()
    return dict(nominal=list(e0), j2=list(e1), deviation=dict(dh=e1[0] - e0[0], dv=e1[1] - e0[1], dgamma=e1[2] - e0[2],
                                                              dinc=e1[3] - e0[3]))


def j2_retrim(sim, x, trim_names):
    """J2 拓展模块 (2): 在 J2 场中只重新配平四项终端条件 -> 载荷变化 (从离参考系奇异点较远的设计出发)."""
    x = np.asarray(x, float)
    sim_j2 = Simulator(sim.R, sim.aero, j2=True)
    xj, res = retrim(sim_j2, x, trim_names)
    d = evaluate.digest(sim_j2.fly(design.to_program(xj), float(xj[0]), float(xj[1]), dt=0.1, dt_coast=0.1), sim_j2.R.re)
    return dict(payload_fine=float(xj[0]), d_payload=float(xj[0] - x[0]), trim_res=float(res), endpoint=d.get("endpoint"),
                tl=d.get("tl"), met=d.get("met"))


def secular_drift(R, a, inc_deg):
    """J2 拓展模块 (3): 圆轨道密切根数的一阶长期漂移 (度 / 天): 升交点赤经与近地点幅角."""
    inc = math.radians(inc_deg)
    k = 1.5 * math.sqrt(R.mu / a ** 3) * R.j2 * (R.re / a) ** 2
    return dict(raan_deg_day=math.degrees(-k * math.cos(inc)) * 86400.0,
                argp_deg_day=math.degrees(0.5 * k * (5.0 * math.cos(inc) ** 2 - 1.0)) * 86400.0)


def recovery_reserve(sim, x, trim_names, dv_list=(200.0, 300.0)):
    """回收预留: 一级为返回预留 Δv (按一级真空比冲折算), 扣减的可用推进剂 m_res = m_dry (1 - exp(-Δv / (Isp g0)));
    预留量取一级干重 (返回时一级发动机需要减速的质量). 其余设计不变、只重新配平 -> 载荷损失."""
    x = np.asarray(x, float)
    base = float(x[0])
    isp = sim.R.s1_pvac / (sim.R.s1_mdot * sim.R.g0)
    rows = []
    for dv in dv_list:
        t0 = time.perf_counter()
        m_res = (sim.R.s1_mass - sim.R.s1_prop) * (1.0 - math.exp(-dv / (isp * sim.R.g0)))
        # 预留的推进剂留在一级里随级抛离 (返回时由一级发动机使用), 所以可用推进剂减少的同时, 分离时抛离的质量增加同样的量
        sim_r = Simulator(dataclasses.replace(sim.R, s1_prop=sim.R.s1_prop - m_res, s1_jettison=sim.R.s1_jettison + m_res), sim.aero)
        xr, res = retrim(sim_r, x, trim_names)
        rows.append(dict(dv=dv, m_reserve=m_res, payload_fine=float(xr[0]), d_payload=float(xr[0] - base), trim_res=float(res),
                         seconds=time.perf_counter() - t0))
    return base, rows
