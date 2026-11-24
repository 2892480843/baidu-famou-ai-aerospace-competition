"""纯 Python (math 模块) 的快速三自由度积分器 —— recon 用, 与 sim.py 同口径.

与 sim.py 的差别只有实现方式 (标量运算, 快 ~12 倍); 口径要点:
  * ALP (总攻角) 全程按式 (4-12) 计算, 与高度无关 (官方对 traj 的 ALP 列全程核验);
  * 86 km 以上仅气动力与 Ma 置零; 推力压差修正仍用外推压强;
  * 一级节流: 闭环限过载 (缺省) 或 开环节点表 (s1_open=True).

fly() 返回 dict: ok, tf, r, v, m, mpl, met, ev, samples.
met: qmax[kPa], alp_tr, alp_max, nx1, nx2, ny, alp_rate (deg/s, 逐步差分).
"""
import bisect
import math

import model as M

_SQ = math.sqrt
_EXP = math.exp
_SIN = math.sin
_COS = math.cos
_ACOS = math.acos


class FastSim:
    def __init__(self, ma, al, cx, cy):
        self.ma = [float(x) for x in ma]
        self.al = [float(x) for x in al]
        self.cx = [[float(v) for v in row] for row in cx]
        self.cy = [[float(v) for v in row] for row in cy]
        g0, r = M.G0, M.R_AIR
        # 分层常数: (hb, Tb, Lb, Pb, 指数 g0/(R*L) 或 None)
        self.lay = [(hb, tb, lb, pb, (g0 / (r * lb)) if lb != 0.0 else None)
                    for (hb, tb, lb), pb in zip(M._LAYERS, M._LAYERS_P)]
        self.a86, self.p86, self.k86 = M._A86, M._P86, g0 / (r * M._T86)

    def aero(self, ma, alp):
        """cx, cy 线性插值 + 钳位."""
        if ma < self.ma[0]:
            ma = self.ma[0]
        elif ma > self.ma[-1]:
            ma = self.ma[-1]
        i = bisect.bisect_right(self.ma, ma) - 1
        if i >= len(self.ma) - 1:
            i = len(self.ma) - 2
        if alp < 0.0:
            alp = -alp
        if alp > self.al[-1]:
            alp = self.al[-1]
        j = bisect.bisect_right(self.al, alp) - 1
        if j >= len(self.al) - 1:
            j = len(self.al) - 2
        tm = (ma - self.ma[i]) / (self.ma[i + 1] - self.ma[i])
        ta = (alp - self.al[j]) / (self.al[j + 1] - self.al[j])
        c0, c1 = 1.0 - tm, 1.0 - ta
        cx, cy = self.cx, self.cy
        return (c0 * c1 * cx[i][j] + tm * c1 * cx[i + 1][j] + c0 * ta * cx[i][j + 1] + tm * ta * cx[i + 1][j + 1],
                c0 * c1 * cy[i][j] + tm * c1 * cy[i + 1][j] + c0 * ta * cy[i][j + 1] + tm * ta * cy[i + 1][j + 1])

    def fly(self, mpl, az, tn, phi, tb1, tcoast, thr=None, glim1=4.0, dt=0.25, tmax=6000.0,
            record=False, psi=None, s1_open=False, fairing_h=1e5):
        """thr=[(t, eta)...]; 缺省恒 1.0. s1_open=False 时一级用限过载闭环 (glim1*g0*m/P_full(h))."""
        mu, re, g0, sref, rair = M.MU, M.RE, M.G0, M.SREF, M.R_AIR
        om = M.OMEGA[2]
        ea = M.aim_vector(az)
        eax, eay, eaz = float(ea[0]), float(ea[1]), float(ea[2])
        f0 = M.launch_geometry()[0]
        x, y, z = float(f0[0]) * re, float(f0[1]) * re, float(f0[2]) * re
        m = M.S1_M + M.S2_M + M.FAIRING + mpl
        m_meco = M.S1_DRY + M.S2_M + M.FAIRING + mpl
        m_fin = M.S2_DRY + mpl
        tn = [float(v) for v in tn]
        phi = [float(v) for v in phi]
        psi = [0.0] * len(tn) if psi is None else [float(v) for v in psi]
        if thr is None:
            tt, tv = [0.0], [1.0]
        else:
            tt, tv = [float(v[0]) for v in thr], [float(v[1]) for v in thr]
        bis = bisect.bisect_right
        aero_f, lay, nlay, rad = self.aero, self.lay, len(self.lay), math.radians
        met = dict(qmax=0.0, alp_tr=0.0, alp_max=0.0, nx1=0.0, nx2=0.0, ny=0.0, alp_rate=0.0)
        st = {"phase": 0, "fair": True, "sep": True, "alp": None, "t": 0.0}   # phase: 0=S1,1=C1,2=S2a,3=C2,4=S2b

        def ip(vs, t, ts):
            i = bis(ts, t)
            if i == 0:
                return vs[0]
            if i >= len(ts):
                return vs[-1]
            t0, t1 = ts[i - 1], ts[i]
            return vs[i - 1] + (vs[i] - vs[i - 1]) * (t - t0) / (t1 - t0)

        def rhs(t, s):
            x, y, z, vx, vy, vz, m = s
            rn = _SQ(x * x + y * y + z * z)
            h = rn - re
            if h >= 86000.0:
                rho = 0.0
                a_s = self.a86
                p = self.p86 * _EXP(-(h - 86000.0) * self.k86)
            else:
                if h < 0.0:
                    h = 0.0
                for k in range(nlay - 1, -1, -1):
                    if h >= lay[k][0]:
                        break
                hb, tb, lb, pb, pw = lay[k]
                temp = tb + lb * (h - hb)
                p = pb * _EXP(-g0 * (h - hb) / (rair * tb)) if pw is None else pb * (temp / tb) ** (-pw)
                rho = p / (rair * temp)
                a_s = _SQ(1.4 * rair * temp)
            fx, fy, fz = x / rn, y / rn, z / rn
            up = rad(ip(phi, t, tn))
            d = eax * fx + eay * fy + eaz * fz
            qx, qy, qz = eax - d * fx, eay - d * fy, eaz - d * fz
            qn = _SQ(qx * qx + qy * qy + qz * qz)
            qx, qy, qz = qx / qn, qy / qn, qz / qn
            su, cu = _SIN(up), _COS(up)
            ps = rad(ip(psi, t, tn))
            if ps == 0.0:
                bx, by, bz = su * fx + cu * qx, su * fy + cu * qy, su * fz + cu * qz
            else:
                cp, sp = _COS(ps), _SIN(ps)
                sx, sy, sz = fy * qz - fz * qy, fz * qx - fx * qz, fx * qy - fy * qx
                bx = su * fx + cu * (cp * qx + sp * sx)
                by = su * fy + cu * (cp * qy + sp * sy)
                bz = su * fz + cu * (cp * qz + sp * sz)
            ph = st["phase"]
            if ph == 0:
                pf = M.S1_PSL + (M.S1_PVAC - M.S1_PSL) * (1.0 - p / M.P0)
                eta = ip(tv, t, tt) if s1_open else glim1 * g0 * m / pf
                eta = 1.0 if eta > 1.0 else (0.52 if eta < 0.52 else eta)
                P, md = eta * pf, eta * M.S1_MDOT
            elif ph == 2 or ph == 4:
                eta = ip(tv, t, tt)
                P, md = eta * M.S2_PVAC, eta * M.S2_MDOT
            else:
                eta = P = md = 0.0
            wx, wy, wz = vx + om * y, vy - om * x, vz
            vr = _SQ(wx * wx + wy * wy + wz * wz)
            q = ma = drag = 0.0
            ax_ = ay_ = az_ = 0.0
            n_yb = 0.0
            wxb = wyb = wzb = 0.0
            if vr > 1e-9:
                vhx, vhy, vhz = wx / vr, wy / vr, wz / vr
                c = bx * vhx + by * vhy + bz * vhz
                c = 1.0 if c > 1.0 else (-1.0 if c < -1.0 else c)
                alp = math.degrees(_ACOS(c))
                if rho > 0.0:
                    q = 0.5 * rho * vr * vr
                    ma = vr / a_s
                    cx, cy = aero_f(ma, alp)
                    s_ = _SQ(max(1.0 - c * c, 1e-30))
                    k = q * sref
                    drag = k * cx
                    ax_ = k * (-cx * vhx + cy * (bx - c * vhx) / s_)
                    ay_ = k * (-cx * vhy + cy * (by - c * vhy) / s_)
                    az_ = k * (-cx * vhz + cy * (bz - c * vhz) / s_)
                    wxb, wyb, wzb = vhx - c * bx, vhy - c * by, vhz - c * bz
                    n_yb = _SQ(wxb * wxb + wyb * wyb + wzb * wzb)
            else:
                alp = 0.0
            wx_ = (P * bx + ax_) / m
            wy_ = (P * by + ay_) / m
            wz_ = (P * bz + az_) / m
            nx = (wx_ * bx + wy_ * by + wz_ * bz) / g0
            ny = ((wx_ * wxb + wy_ * wyb + wz_ * wzb) / n_yb / g0) if n_yb > 1e-12 else 0.0
            if q / 1000.0 > met["qmax"]:
                met["qmax"] = q / 1000.0
            if alp > met["alp_max"]:
                met["alp_max"] = alp
            if 0.8 <= ma <= 1.4 and alp > met["alp_tr"]:
                met["alp_tr"] = alp
            if ph == 0:
                if nx > met["nx1"]:
                    met["nx1"] = nx
            elif ph == 2 or ph == 4:
                if nx > met["nx2"]:
                    met["nx2"] = nx
            if abs(ny) > met["ny"]:
                met["ny"] = abs(ny)
            if st["alp"] is not None and t > st["t"]:
                rate = abs(alp - st["alp"]) / (t - st["t"])
                if rate > met["alp_rate"]:
                    met["alp_rate"] = rate
            st["alp"], st["t"] = alp, t
            k3 = mu / (rn * rn * rn)
            return (vx, vy, vz, wx_ - k3 * x, wy_ - k3 * y, wz_ - k3 * z, -md), (nx, ny, q, ma, alp, eta, P, drag)

        def step(t, s, h):
            k1, _ = rhs(t, s)
            s2 = [s[i] + 0.5 * h * k1[i] for i in range(7)]
            k2, _ = rhs(t + 0.5 * h, s2)
            s3 = [s[i] + 0.5 * h * k2[i] for i in range(7)]
            k3, _ = rhs(t + 0.5 * h, s3)
            s4 = [s[i] + h * k3[i] for i in range(7)]
            k4, a4 = rhs(t + h, s4)
            c = h / 6.0
            return [s[i] + c * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(7)], a4

        ev = [("一级点火", 0.0, [x, y, z, -om * y, om * x, 0.0, m], 0.0)]
        t = 0.0
        s = list(ev[0][2])
        samples = []
        if record:
            samples.append((t, list(s), rhs(t, s)[1]))
        sched = {}
        t_out = 0.5
        ok = False
        while t < tmax:
            ph = st["phase"]
            t_hard = sched.get(ph, math.inf)
            if t_hard - t < 1e-9:                      # 时间事件到期
                t = t_hard
                if ph == 1:
                    if st["sep"]:
                        st["sep"] = False
                        s = list(s)
                        s[6] -= M.S1_DRY
                        ev.append(("级间分离", t, list(s), M.S1_DRY))
                        sched[1] = t + M.IGN_DELAY
                    else:
                        ev.append(("二级一次点火", t, list(s), 0.0))
                        st["phase"] = 2
                        sched[2] = t + tb1
                elif ph == 2:
                    ev.append(("二级一次关机", t, list(s), 0.0))
                    st["phase"] = 3
                    sched[3] = t + tcoast
                elif ph == 3:
                    ev.append(("二级二次点火", t, list(s), 0.0))
                    st["phase"] = 4
                if record:
                    samples.append((t, list(s), rhs(t, s)[1]))
                continue
            h = min(dt, t_hard - t)
            if 1e-9 <= t_out - t < h:
                h = t_out - t
            s_new, a_new = step(t, s, h)
            # ---- 状态事件检测 ----
            cand = 0
            if ph == 0 and s[6] > m_meco >= s_new[6]:
                cand = 1
            elif (ph == 2 or ph == 4) and s[6] > m_fin >= s_new[6]:
                cand = 2
            fcand = False
            if st["fair"]:
                rn0 = _SQ(s[0] ** 2 + s[1] ** 2 + s[2] ** 2) - re
                rn1 = _SQ(s_new[0] ** 2 + s_new[1] ** 2 + s_new[2] ** 2) - re
                fcand = rn0 < fairing_h <= rn1
            if cand or fcand:
                best = None
                for name in (["mass"] if cand else []) + (["fair"] if fcand else []):
                    lo, hi = 0.0, h
                    while hi - lo > 1e-9:
                        mid = 0.5 * (lo + hi)
                        sm, _ = step(t, s, mid)
                        if name == "fair":
                            hit = _SQ(sm[0] ** 2 + sm[1] ** 2 + sm[2] ** 2) - re >= fairing_h
                        else:
                            hit = sm[6] <= (m_meco if ph == 0 else m_fin)
                        if hit:
                            hi = mid
                        else:
                            lo = mid
                    if best is None or hi < best[1]:
                        best = (name, hi)
                name, he = best
                st["alp"], st["t"] = None, 0.0        # 事件定位后重置攻角差分基准
                s_new, a_new = step(t, s, he)
                t, s = t + he, s_new
                if name == "fair":
                    st["fair"] = False
                    s = list(s)
                    s[6] -= M.FAIRING
                    ev.append(("抛整流罩", t, list(s), M.FAIRING))
                    if record:
                        samples.append((t, list(s), rhs(t, s)[1]))
                    continue
                if ph == 0:
                    ev.append(("一级关机", t, list(s), 0.0))
                    st["phase"] = 1
                    sched[1] = t + M.SEP_DELAY
                    if record:
                        samples.append((t, list(s), a_new))
                    continue
                ev.append(("入轨(二级燃尽)" if ph == 4 else "入轨(一次燃烧即耗尽)", t, list(s), 0.0))
                ok = ph == 4
                if record:
                    samples.append((t, list(s), a_new))
                break
            # ---- 接受该步 ----
            t_new = t + h
            if abs(t_new - t_hard) < 1e-9:
                t_new = t_hard
            elif abs(t_new - t_out) < 1e-9:
                t_new = t_out
            t, s = t_new, s_new
            if record and abs(t - t_out) < 1e-9:
                samples.append((t, list(s), a_new))
            if abs(t - t_out) < 1e-9:
                t_out = (round(t / 0.5) + 1) * 0.5
        return dict(ok=ok, tf=t, r=s[0:3], v=s[3:6], m=s[6], mpl=mpl, met=met, ev=ev, samples=samples,
                    phase=st["phase"])


def endpoint(res):
    """终端状态量: alt[m], V, gamma, inc (deg)."""
    r, v = res["r"], res["v"]
    rn = _SQ(r[0] ** 2 + r[1] ** 2 + r[2] ** 2)
    vn = _SQ(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
    hx, hy, hz = r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0]
    dot = r[0] * v[0] + r[1] * v[1] + r[2] * v[2]
    c = hz / _SQ(hx * hx + hy * hy + hz * hz)
    return (rn - M.RE, vn, math.degrees(math.asin(dot / (rn * vn))), math.degrees(_ACOS(max(-1.0, min(1.0, c)))))
