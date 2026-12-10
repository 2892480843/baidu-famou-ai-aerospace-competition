"""三自由度弹道积分器 (RK4 定步长 + 事件定位) —— recon 版, 非交付代码.

程序角与节流均为时间分段线性; 一级可选限过载闭环节流.
飞行时序: S1(一级燃烧) -> C1(关机后滑行, +4s 分离, +10s 二级点火) -> S2a(一次燃烧 tb1)
          -> C2(滑行 tcoast) -> S2b(二次燃烧至耗尽 = 终端). 抛罩为状态事件 (高度达 fairing_h).
"""
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import model as M  # noqa: E402

DOT, NORM, CROSS = np.dot, np.linalg.norm, np.cross
DT_OUT = 0.5
EPS = 1e-9


class Traj:
    def __init__(self):
        self.ok = False
        self.reason = ""
        self.events = []      # dict(name, t, y, dM)
        self.t = []
        self.y = []
        self.aux = []
        self.tf = None
        self.yf = None
        self.met = {}


def fly(aero, mpl, az, tn, phi, psi=None, thr=None, tb1=166.2, tcoast=352.1, glim1=4.0,
        closed_loop_g=False, dt=0.25, tmax=4000.0, j2=False, fairing_h=1e5, record=True):
    """积分一条弹道, 返回 Traj.

    closed_loop_g=True: 一级节流 = clip(glim1*g0*m/P_full(h), 0.52, 1), 忽略节点表节流.
    """
    ea0 = M.aim_vector(az)
    mu, om, sref = M.MU, M.OMEGA, M.SREF
    j2c = -1.5 * M.J2 * mu * M.RE * M.RE if j2 else 0.0
    phi = np.asarray(phi, float)
    psi = np.zeros_like(phi) if psi is None else np.asarray(psi, float)
    thr = np.ones_like(phi) if thr is None else np.asarray(thr, float)
    psl, pvac1, p2, md1, md2 = M.S1_PSL, M.S1_PVAC, M.S2_PVAC, M.S1_MDOT, M.S2_MDOT
    eta_min, g0 = M.ETA_MIN, M.G0
    atmos, tdir, aero_f = M.atmos, M.thrust_dir, aero

    f0, _, _ = M.launch_geometry()
    y = np.concatenate([f0 * M.RE, CROSS(om, f0 * M.RE), [M.S1_M + M.S2_M + M.FAIRING + mpl]])
    m_final = M.S2_DRY + mpl
    m_meco = M.S1_DRY + M.S2_M + M.FAIRING + mpl

    tr = Traj()
    met = dict(qmax=0.0, alp_tr=0.0, alp_max=0.0, nx1=0.0, nx2=0.0, ny=0.0, nz=0.0, alp_rate=0.0)
    phase = "S1"
    fairing, s1on, burn1 = True, True, False
    sched = {}            # 阶段 -> 下一时间事件时刻
    st = {"prev_alp": None, "t_prev": None}

    def rhs(t, yy):
        pos, vel, mm = yy[0:3], yy[3:6], yy[6]
        rn = NORM(pos)
        rho, a_s, p = atmos(rn - M.RE)
        vrel = vel - CROSS(om, pos)
        b = tdir(np.interp(t, tn, phi), np.interp(t, tn, psi), pos, ea0)
        if phase == "S1":
            pf = psl + (pvac1 - psl) * (1.0 - p / M.P0)
            eta = min(1.0, max(eta_min, glim1 * g0 * mm / pf)) if closed_loop_g else np.interp(t, tn, thr)
            P, md = eta * pf, eta * md1
        elif phase == "S2":
            eta = np.interp(t, tn, thr)
            P, md = eta * p2, eta * md2
        else:
            eta, P, md = 0.0, 0.0, 0.0
        vr = NORM(vrel)
        # ALP 全程按式 (4-12) 计算 (与高度无关); 仅气动力在 86 km 以上关闭
        if vr > 1e-9:
            vh = vrel / vr
            alp = np.degrees(np.arccos(np.clip(DOT(b, vh), -1.0, 1.0)))
        else:
            vh = vrel
            alp = 0.0
        if rho > 0.0 and vr > 1e-9:
            q = 0.5 * rho * vr * vr
            ma = vr / a_s
            cx, cy = aero_f(ma, alp)
            nh = b - DOT(b, vh) * vh
            nh /= NORM(nh)
            A = q * sref * (-cx * vh + cy * nh)
            yb = vh - DOT(vh, b) * b
            n_yb = NORM(yb)
            yb = yb / n_yb if n_yb > 1e-12 else np.zeros(3)
            zb = CROSS(b, yb)
        else:
            q, ma, cx = 0.0, 0.0, 0.0
            A = np.zeros(3)
            yb = zb = np.zeros(3)
        W = (P * b + A) / mm
        acc = W - mu * pos / rn ** 3
        if j2:
            z2 = pos[2] * pos[2] / (rn * rn)
            acc += (j2c / rn ** 5) * np.array([pos[0] * (1.0 - 5.0 * z2), pos[1] * (1.0 - 5.0 * z2),
                                               pos[2] * (3.0 - 5.0 * z2)])
        aux = (DOT(W, b) / g0, DOT(W, yb) / g0, DOT(W, zb) / g0, q / 1000.0, ma, alp, eta, P, q * sref * cx)
        return np.concatenate([vel, acc, [-md]]), aux

    def step(t0, y0, h):
        k1, _ = rhs(t0, y0)
        k2, _ = rhs(t0 + 0.5 * h, y0 + 0.5 * h * k1)
        k3, _ = rhs(t0 + 0.5 * h, y0 + h * 0.5 * k2)
        k4, a4 = rhs(t0 + h, y0 + h * k3)
        return y0 + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), a4

    def metrics(t, yy, a):
        nx, ny, nz, q, ma, alp = a[0], a[1], a[2], a[3], a[4], a[5]
        met["qmax"] = max(met["qmax"], q)
        met["alp_max"] = max(met["alp_max"], alp)
        if 0.8 <= ma <= 1.4:
            met["alp_tr"] = max(met["alp_tr"], alp)
        if phase == "S1":
            met["nx1"] = max(met["nx1"], nx)
        elif phase == "S2":
            met["nx2"] = max(met["nx2"], nx)
        met["ny"] = max(met["ny"], abs(ny))
        met["nz"] = max(met["nz"], abs(nz))
        if st["prev_alp"] is not None:
            met["alp_rate"] = max(met["alp_rate"], abs(alp - st["prev_alp"]) / max(t - st["t_prev"], 1e-9))
        st["prev_alp"], st["t_prev"] = alp, t

    def record_state(t, yy):
        _, a = rhs(t, yy)
        tr.t.append(t)
        tr.y.append(yy.copy())
        tr.aux.append(a)

    def add_event(name, t, yy, dm):
        tr.events.append(dict(name=name, t=t, y=yy.copy(), dM=dm))

    def on_time_event(t):
        nonlocal phase, s1on, burn1, y
        if phase == "C1":
            if s1on:
                s1on = False
                y = y.copy()
                y[6] -= M.S1_DRY
                add_event("级间分离", t, y, M.S1_DRY)
                sched["C1"] = t + M.IGN_DELAY
            else:
                add_event("二级一次点火", t, y, 0.0)
                phase, burn1 = "S2", True
                sched["S2"] = t + tb1
        elif phase == "S2" and burn1:
            add_event("二级一次关机", t, y, 0.0)
            phase, burn1 = "C2", False
            sched["C2"] = t + tcoast
        elif phase == "C2":
            add_event("二级二次点火", t, y, 0.0)
            phase = "S2"
            sched.pop("S2", None)
        if record:
            record_state(t, y)

    t = 0.0
    add_event("一级点火", t, y, 0.0)
    if record:
        record_state(t, y)
    t_out = DT_OUT

    while t < tmax:
        t_hard = sched.get(phase, np.inf)
        if t_hard - t < EPS:                 # 时间事件到期
            t = t_hard
            on_time_event(t)
            continue
        h = min(dt, t_hard - t)
        if t_out - t >= EPS:
            h = min(h, t_out - t)
        y_new, a_new = step(t, y, h)

        # ---- 状态事件检测 ----
        cand = []
        if phase == "S1" and y[6] > m_meco >= y_new[6]:
            cand.append(("meco", m_meco, False))
        if phase == "S2" and y[6] > m_final >= y_new[6]:
            cand.append(("tf", m_final, False))
        if fairing:
            h0, h1 = NORM(y[0:3]) - M.RE - fairing_h, NORM(y_new[0:3]) - M.RE - fairing_h
            if h0 < 0.0 <= h1:
                cand.append(("fair", fairing_h, True))
        if cand:
            best = None
            for name, level, up in cand:
                lo, hi = 0.0, h
                while hi - lo > 1e-9:
                    mid = 0.5 * (lo + hi)
                    ym, _ = step(t, y, mid)
                    val = (NORM(ym[0:3]) - M.RE - fairing_h) if name == "fair" else (ym[6] - level)
                    if (val >= 0.0) if up else (val <= 0.0):
                        hi = mid
                    else:
                        lo = mid
                if best is None or hi < best[1]:
                    best = (name, hi)
            name, he = best
            y_new, a_new = step(t, y, he)
            t = t + he
            y = y_new
            metrics(t, y, a_new)
            if record:
                record_state(t, y)
            if name == "fair":
                fairing = False
                y = y.copy()
                y[6] -= M.FAIRING
                add_event("抛整流罩", t, y, M.FAIRING)
                if record:
                    tr.y[-1] = y.copy()
                    tr.aux[-1] = rhs(t, y)[1]
            elif name == "meco":
                add_event("一级关机", t, y, 0.0)
                phase = "C1"
                sched["C1"] = t + M.SEP_DELAY
            else:
                add_event("入轨(二级燃尽)" if not burn1 else "入轨(一次燃烧即耗尽)", t, y, 0.0)
                tr.ok, tr.tf, tr.yf = True, t, y.copy()
                break
            continue

        # ---- 接受该步 ----
        t_new = t + h
        if abs(t_new - t_hard) < EPS:
            t_new = t_hard
        elif abs(t_new - t_out) < EPS:
            t_new = t_out
        t, y = t_new, y_new
        metrics(t, y, a_new)
        if record and abs(t - t_out) < EPS:
            record_state(t, y)
        if abs(t - t_out) < EPS:
            t_out = (round(t / DT_OUT) + 1) * DT_OUT

    if not tr.ok:
        tr.reason = f"tmax 内未耗尽二级推进剂 (phase={phase})"
    tr.met = met
    tr.mpl = mpl
    return tr


def summary(tr):
    """终端状态与约束的简洁摘要 (供优化与调试)."""
    r, v, m = tr.yf[0:3], tr.yf[3:6], tr.yf[6]
    rn, vn = NORM(r), NORM(v)
    h = CROSS(r, v)
    return dict(ok=tr.ok, tf=tr.tf, mpl=m - M.S2_DRY, alt=rn - M.RE, vi=vn,
                gamma=np.degrees(np.arcsin(DOT(r, v) / (rn * vn))),
                inc=np.degrees(np.arccos(h[2] / NORM(h))), **tr.met)
