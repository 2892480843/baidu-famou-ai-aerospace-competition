"""分析模块: 损失分解、灵敏度、拓展模块 (J2 引力场精化、回收预留).

损失分解统一在惯性速度方向上定义 (v̂ · 加速度), 各项是恒等式中的真分量:
    d|v|/dt = (T/m) v̂·b̂ + v̂·(A/m) + v̂·g
    V_f - V_0 = Δv_ideal - L_steer - L_aero - L_grav
    Δv_ideal = ∫ T/m dt,   L_steer = ∫ (T/m)(1 - cos θ_T) dt  (θ_T: 推力方向与惯性速度的夹角),
    L_aero  = -∫ v̂·(A/m) dt,   L_grav = ∫ g sinγ dt.
表 3-3 中的总攻角 α 是相对大气速度定义的, 与 θ_T 相差一个牵连速度对应的角 (高速时约 2°~3°), 两者不混用.
"""
import dataclasses
import math

import numpy as np

from . import columns, design, optimize
from .simulate import Simulator

WINDOWS = ("stage1", "coast1", "burn1", "coast2", "burn2")


class SerialEval:
    """单个仿真器的评估接口, 与并行评估器同构 (run), 供配平在单进程里使用."""

    def __init__(self, sim):
        self.sim = sim

    def run(self, xs, dt=0.5, dt_coast=5.0):
        from . import evaluate
        out = []
        for x in xs:
            try:
                out.append(evaluate.digest(self.sim.fly(design.to_program(np.asarray(x, float)), float(x[0]), float(x[1]),
                                                           dt=dt, dt_coast=dt_coast), self.sim.R.re))
            except (ValueError, ZeroDivisionError, OverflowError) as exc:
                out.append(dict(ok=False, reason="%s: %s" % (type(exc).__name__, exc), mpl=float(x[0]), payload=None))
        return out


def _digest(sim, x, dt=0.1):
    from . import evaluate
    x = np.asarray(x, float)
    return evaluate.digest(sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=dt, dt_coast=dt), sim.R.re)


def retrim(sim, x, trim_names, target=None, dt=0.1):
    """在仿真器 sim 上 (可带扰动的火箭参数或 J2) 只重新配平四项终端条件 -> (新设计, 残差)."""
    x, res, _ = optimize.trim(SerialEval(sim), np.asarray(x, float), names=trim_names, dt=dt, dt_coast=dt, tol=1e-4, target=target)
    return x, res


def loss_breakdown(sim, x, dt=0.05):
    """损失分解 (m/s). 采样间隔 dt, 梯形积分; 各飞行阶段 (一级、滑行、二次点火段) 分别给出."""
    x = np.asarray(x, float)
    az = float(x[1])
    res = sim.fly(design.to_program(x), float(x[0]), az, dt=dt, dt_coast=dt, record=dt)
    t, y, tl = res.t, res.y, res.tl
    r, v, m = y[:, :3], y[:, 3:6], y[:, 6]
    vn = np.linalg.norm(v, axis=1)
    vh = v / vn[:, None]
    phi, psi = tab(res, "phi", t), tab(res, "psi", t)
    b = columns.thrust_direction(r, phi, psi, az, sim.R.lat0, sim.R.lon0)        # 推力方向 (惯性系)
    cos_t = np.clip(np.sum(b * vh, axis=1), -1.0, 1.0)                            # cos(theta_T)
    vrel = v - np.cross([0.0, 0.0, sim.R.omega], r)
    vr = np.linalg.norm(vrel, axis=1)
    rho, sound, p = sim.atm.state(np.linalg.norm(r, axis=1) - sim.R.re)
    on = rho > 0.0
    q = np.where(on, 0.5 * rho * vr * vr, 0.0)                                    # 式 (4-9); 86 km 以上气动关闭
    ma = np.where(on, vr / np.where(on, sound, 1.0), 0.0)
    alp = np.degrees(np.arccos(np.clip(np.sum(b * columns.unit(vrel), axis=1), -1.0, 1.0)))   # 式 (4-12)
    cx, cy = sim.aero.eval(np.where(on, ma, sim.aero.ma[0]), alp)
    vrel_hat = columns.unit(vrel)
    c = np.clip(np.sum(b * vrel_hat, axis=1), -1.0, 1.0)                          # cos(alpha), alpha 相对大气速度
    nhat = np.where(((1.0 - c * c > 1e-24) & on)[:, None], (b - c[:, None] * vrel_hat)
                    / np.sqrt(np.maximum(1.0 - c * c, 1e-30))[:, None], 0.0)       # 升力方向
    aero = (q * sim.R.sref)[:, None] * (-cx[:, None] * vrel_hat + cy[:, None] * nhat)   # 式 (4-10)
    grav = -sim.R.mu * r / np.linalg.norm(r, axis=1)[:, None] ** 3                 # 式 (4-4)
    eta = design.throttle_column(res).array(t)
    thrust = np.where(t <= tl["meco"], eta * (sim.R.s1_psl + (sim.R.s1_pvac - sim.R.s1_psl) * (1.0 - p / sim.R.p0)), eta * sim.R.s2_pvac)
    at = thrust / m                                                               # 推力加速度大小, 点火段两端按"点火"取值
    integ = dict(ideal=at, steer=at * (1.0 - cos_t), gravity=-np.sum(vh * grav, axis=1),
                 aero=-np.sum(vh * aero, axis=1) / m)
    # (窗口, 是否点火段): 推力相关的两项只在点火段窗口内积分, 点火段的两端属于该点火段而不属于相邻的滑行段
    bounds = dict(stage1=((0.0, tl["meco"]), True), coast1=((tl["meco"], tl["ign"]), False),
                  burn1=((tl["ign"], tl["seco1"]), True), coast2=((tl["seco1"], tl["restart"]), False),
                  burn2=((tl["restart"], tl["tf"]), True))
    out = {}
    for name, ((a, b_), firing) in bounds.items():
        w = (t >= a - 1e-9) & (t <= b_ + 1e-9)       # 含抛离事件的重复时刻行: 重复行之间 dt=0, 不贡献积分
        out[name] = {k: (0.0 if (k in ("ideal", "steer") and not firing)
                          else 0.5 * float(np.sum((integ[k][w][1:] + integ[k][w][:-1]) * np.diff(t[w])))) for k in integ}
    total = {k: sum(out[w][k] for w in bounds) for k in integ}
    d_v = float(vn[-1] - vn[0])
    total.update(v0=float(vn[0]), vf=float(vn[-1]), dv=d_v, residual=d_v - (total["ideal"] - total["steer"] - total["aero"] - total["gravity"]),
                 theta_max_deg=float(np.degrees(np.arccos(cos_t[at > 0.0])).max()), dt=dt)   # 起飞瞬间推力竖直、牵连速度水平, 恒为 90 度
    return dict(phases=out, total=total)


def tab(res, key, t):
    pw = res.tabs[key]
    return pw.array(t) if pw is not None else np.zeros(len(t))


def sensitivity(sim, aero, x, trim_names, cases):
    """灵敏度: 每个扰动情形改动火箭或目标参数, 其余设计不变、只重新配平四项终端条件, 报告载荷变化.

    cases: [(名称, {字段: 新值})], 字段为 params.Rocket 的字段名, 或 "target_h" / "target_inc".
    最优点处一阶上等价于重新优化 (包络定理, 前提是活跃约束集不变).
    """
    base, _ = retrim(sim, x, trim_names)
    rows = []
    for name, change in cases:
        kw = {k: v for k, v in change.items() if k not in ("target_h", "target_inc")}
        sim_p = Simulator(dataclasses.replace(sim.R, **kw), aero) if kw else sim
        th = change.get("target_h")
        target = dict(h=th if th is not None else 500e3, inc=change.get("target_inc", 55.0), gamma=0.0,
                      v=math.sqrt(sim.R.mu / (sim.R.re + th)) if th is not None else sim.R.v_circ)
        xp, res = retrim(sim_p, base, trim_names, target)
        rows.append(dict(case=name, payload=float(xp[0]), d_payload=float(xp[0] - base[0]), trim_res=res))
    return float(base[0]), rows


def j2_analysis(sim, aero, x, trim_names):
    """J2 拓展模块: (1) 设计不改动、在 J2 引力场中飞行时的入轨偏差; (2) 在 J2 场中重新配平后的载荷;
    (3) 入轨后轨道根数的一阶长期漂移 (每天)."""
    sim_j2 = Simulator(sim.R, aero, j2=True)
    d0, d1 = _digest(sim, x), _digest(sim_j2, x)
    xj, res = retrim(sim_j2, x, trim_names)
    dj = _digest(sim_j2, xj)
    rn, vn = np.linalg.norm(d0["final"][:3]), np.linalg.norm(d0["final"][3:6])
    a = 1.0 / (2.0 / rn - vn * vn / sim.R.mu)
    inc = np.radians(_digest(sim, x)["endpoint"][3])
    k = 1.5 * math.sqrt(sim.R.mu / a ** 3) * sim.R.j2 * (sim.R.re / a) ** 2
    return dict(nominal=d0, uncorrected=d1,
                deviation=dict(dh=d1["endpoint"][0] - d0["endpoint"][0], dv=d1["endpoint"][1] - d0["endpoint"][1],
                               dgamma=d1["endpoint"][2] - d0["endpoint"][2], dinc=d1["endpoint"][3] - d0["endpoint"][3]),
                payload_j2=float(dj["payload"]), d_payload=float(dj["payload"] - d0["payload"]), trim_res=res,
                raan_drift_deg_day=math.degrees(-k * math.cos(inc)) * 86400.0,
                argp_drift_deg_day=math.degrees(0.5 * k * (5.0 * math.cos(inc) ** 2 - 1.0)) * 86400.0)


def recovery_reserve(sim, aero, x, trim_names, dv_list=(200.0, 300.0), isp_vac=329.0):
    """回收预留: 一级为返回预留 Δv (按真空比冲), 扣减的可用推进剂 m_res = m_dry (1 - exp(-Δv / (Isp g0)));
    其余设计不变、只重新配平 -> 载荷损失."""
    base, _ = retrim(sim, x, trim_names)
    rows = []
    for dv in dv_list:
        m_res = (sim.R.s1_mass - sim.R.s1_prop) * (1.0 - math.exp(-dv / (isp_vac * sim.R.g0)))
        sim_r = Simulator(dataclasses.replace(sim.R, s1_prop=sim.R.s1_prop - m_res), aero)
        xr, res = retrim(sim_r, base, trim_names)
        rows.append(dict(dv=dv, m_reserve=m_res, payload=float(xr[0]), d_payload=float(xr[0] - base[0]), trim_res=res))
    return float(base[0]), rows
