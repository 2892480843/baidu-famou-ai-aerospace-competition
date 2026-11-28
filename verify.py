"""独立校验器: 只读四份 CSV 与数据包, 不 import 本项目的仿真模块.

物理公式按赛题说明第四章与附录 D 独立再写一遍 (大气、气动、推力方向、过载、轨道根数), 用来
(1) 核验交付数据的格式与自洽性, (2) 复算全部约束, (3) 只用程序表和数据包重新积分, 与 traj 逐行对比.

发射方位角不在四张表的标准列里, 而复算推力方向需要它: 校验器从 traj 表尾追加的 A0[deg] 列读取
(表 3-3 说明 6 允许在表尾增列并在报告中申报), 读不到时用 --az 给出的值.

用法: python verify.py --data <数据包目录> --dir <交付目录> --id <队号> [--az 方位角] [--dt 0.1]
退出码: 0 全部通过, 1 有未通过项. 核验明细同时写成 verify_<队号>.json.
"""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

TRAJ_HEADER = ["T[s]", "XI[m]", "YI[m]", "ZI[m]", "VXI[m/s]", "VYI[m/s]", "VZI[m/s]", "Altitude[m]", "L[deg]", "B[deg]",
               "Downrange[km]", "VI[m/s]", "THEfg[deg]", "INC[deg]", "PHI[deg]", "PSI[deg]", "ALP[deg]", "BET[deg]", "Ma",
               "Q[kPa]", "P[kN]", "Drag[kN]", "M[kg]", "DM[kg/s]", "NX[g]", "NY[g]", "NZ[g]"]
ORBIT_HEADER = ["T[s]", "a[km]", "e", "INC[deg]", "RAAN[deg]", "ARGP[deg]", "TA[deg]", "hp[km]", "ha[km]", "Period[s]"]
EVENT_HEADER = ["No", "Event", "T[s]", "Altitude[m]", "VI[m/s]", "THEfg[deg]", "M[kg]", "dM[kg]"]
PROGRAM_HEADER = ["T[s]", "PHI[deg]", "PSI[deg]", "Thr"]
EVENTS = ["一级点火", "一级关机", "级间分离", "二级一次点火", "抛整流罩", "二级一次关机", "二级二次点火", "入轨(二级燃尽)"]   # 事件集合; 顺序按实际发生时刻
LAYERS = ((0.0, 288.15, -6.5e-3), (11000.0, 216.65, 0.0), (20000.0, 216.65, 1.0e-3), (32000.0, 228.65, 2.8e-3),
          (47000.0, 270.65, 0.0), (51000.0, 270.65, -2.8e-3), (71000.0, 214.65, -2.0e-3))
DROPS = {"级间分离": "drop1", "抛整流罩": "fair"}          # 带质量抛离的事件


# ------------------------------------------------------------------ 数据包
def read_kv(path):
    out, sec = {}, None
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("["):
            sec = line[1:-1].strip()
            out[sec] = {}
        elif ":" in line:
            k, v = line.split(":", 1)
            out[sec][k.strip()] = v.strip()
    return out


class Pack:
    """数据包中的常数 (全部从文件读取)."""

    def __init__(self, root):
        rk, cn = read_kv(Path(root) / "rocket_params.txt"), read_kv(Path(root) / "constraints.txt")

        def num(sec, key):
            return float(rk[sec][key])

        (self.mu, self.re, self.g0, self.p0, self.om) = (num("constants", k) for k in (
            "地球引力常数_m3_s2", "地球平均半径_m", "参考重力加速度_m_s2", "海平面压强_Pa", "地球自转角速度_rad_s"))
        self.r_air, self.ga = num("constants", "气体常数_空气_J_kgK"), num("constants", "比热比_空气")
        self.psl, self.pvac = num("stage1", "海平面推力_kN") * 1e3, num("stage1", "真空推力_kN") * 1e3
        self.md1, self.p2, self.md2 = num("stage1", "秒流量_kg_s"), num("stage2", "真空推力_kN") * 1e3, num("stage2", "秒流量_kg_s")
        self.m1, self.mp1 = num("stage1", "级总质量_kg"), num("stage1", "可用推进剂_kg")
        self.m2, self.mp2 = num("stage2", "级总质量_kg"), num("stage2", "可用推进剂_kg")
        self.fair, self.fair_h, self.sref = num("fairing", "质量_kg"), num("fairing", "抛罩高度_m"), num("fairing", "参考面积_m2")
        self.sep_delay, self.ign_delay = num("sequence", "一级关机至分离_s"), num("sequence", "分离至二级一次点火_s")
        self.drop1, self.burnout = num("sequence", "一级分离抛离质量_kg"), num("sequence", "终端扣除质量_kg")
        self.lat, self.lon = num("site", "纬度_deg"), num("site", "经度_deg")
        self.v_circ = num("target", "圆轨道速度_m_s")
        self.h_t, self.inc_t = num("target", "高度_km") * 1e3, num("target", "轨道倾角_deg")

        def lim(sec, key):
            return float(cn[sec][key])

        self.lim = dict(dh=lim("terminal", "高度偏差限值_km") * 1e3, dv=lim("terminal", "速度偏差限值_m_s"),
                        dg=lim("terminal", "弹道倾角限值_deg"), di=lim("terminal", "轨道倾角偏差限值_deg"),
                        q=lim("path", "动压限值_kPa") * 1e3, atr=lim("path", "攻角限值_跨声速_deg"),
                        alp=lim("path", "攻角限值_其他段_deg"), nx1=lim("path", "轴向过载限值_一级_g"),
                        nx2=lim("path", "轴向过载限值_二级_g"), ny=lim("path", "法向过载限值_g"),
                        rate=lim("control", "攻角变化率限值_deg_s"), nodes=int(float(cn["control"]["程序角节点数上限"])))
        self.eta_lo, self.eta_hi = (float(v) for v in cn["control"]["节流范围"].replace("～", "~").split("~"))
        self.tr = tuple(float(v) for v in cn["path"]["跨声速窗口_Ma"].replace("～", "~").split("~"))
        self.hb = [l[0] for l in LAYERS]
        self.layers, p = [], self.p0
        for i, (h, t, lapse) in enumerate(LAYERS):
            if i > 0:
                hp, tp, lp = LAYERS[i - 1]
                p = p * math.exp(-self.g0 * (h - hp) / (self.r_air * tp)) if lp == 0.0 else p * (t / tp) ** (-self.g0 / (self.r_air * lp))
            self.layers.append((t, lapse, p))
        body = [ln for ln in (Path(root) / "aero_table.csv").read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
        tab = np.array([[float(v) for v in ln.split(",")] for ln in body[1:]])   # 首个非注释行为表头
        self.ma_g, self.al_g = np.unique(tab[:, 0]), np.unique(tab[:, 1])
        self.cx, self.cy = np.zeros((len(self.ma_g), len(self.al_g))), np.zeros((len(self.ma_g), len(self.al_g)))
        for m, a, x_, y_ in tab:
            self.cx[np.searchsorted(self.ma_g, m), np.searchsorted(self.al_g, a)] = x_
            self.cy[np.searchsorted(self.ma_g, m), np.searchsorted(self.al_g, a)] = y_
        b, l = math.radians(self.lat), math.radians(self.lon)
        self.r0 = self.re * np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])

    def aim(self, az):
        """瞄准方向单位矢 e_A0 (式 D-1 ~ D-3)."""
        b, l = math.radians(self.lat), math.radians(self.lon)
        n0 = np.array([-math.sin(b) * math.cos(l), -math.sin(b) * math.sin(l), math.cos(b)])
        e0 = np.array([-math.sin(l), math.cos(l), 0.0])
        return math.cos(math.radians(az)) * n0 + math.sin(math.radians(az)) * e0


# ------------------------------------------------------------------ 物理 (独立实现)
def atmos(pk, h):
    """US76 按几何高度取值 -> (密度, 声速, 压强). 86 km 以上密度与声速为 0, 压强按顶层等温外推."""
    if h >= 86000.0:
        tb, lapse, pb = pk.layers[-1]
        t86 = tb + lapse * (86000.0 - pk.hb[-1])
        return 0.0, 0.0, pb * (t86 / tb) ** (-pk.g0 / (pk.r_air * lapse)) * math.exp(-pk.g0 * (h - 86000.0) / (pk.r_air * t86))
    k = min(max(int(np.searchsorted(pk.hb, max(h, 0.0), side="right")) - 1, 0), len(pk.layers) - 1)
    tb, lapse, pb = pk.layers[k]
    t = tb + lapse * (max(h, 0.0) - pk.hb[k])
    p = pb * math.exp(-pk.g0 * (max(h, 0.0) - pk.hb[k]) / (pk.r_air * tb)) if lapse == 0.0 else pb * (t / tb) ** (-pk.g0 / (pk.r_air * lapse))
    return p / (pk.r_air * t), math.sqrt(pk.ga * pk.r_air * t), p


def coef(pk, mach, alp):
    """气动系数的双线性插值与钳位 (Ma ∈ [0.3, 10], |alpha| ≤ 12 度), 禁止外插."""
    m = min(max(mach, pk.ma_g[0]), pk.ma_g[-1])
    a = min(max(abs(alp), 0.0), pk.al_g[-1])
    i = min(int(np.searchsorted(pk.ma_g, m, side="right")) - 1, len(pk.ma_g) - 2)
    j = min(int(np.searchsorted(pk.al_g, a, side="right")) - 1, len(pk.al_g) - 2)
    u = (m - pk.ma_g[i]) / (pk.ma_g[i + 1] - pk.ma_g[i])
    w = (a - pk.al_g[j]) / (pk.al_g[j + 1] - pk.al_g[j])

    def bil(tab):
        return (1 - u) * (1 - w) * tab[i, j] + u * (1 - w) * tab[i + 1, j] + (1 - u) * w * tab[i, j + 1] + u * w * tab[i + 1, j + 1]
    return bil(pk.cx), bil(pk.cy)


def unit(v):
    return v / np.linalg.norm(v)


def derived(pk, ea, r, v, phi, psi):
    """由 (位置, 速度, 程序角) 算全部导出量. 攻角全程按式 (4-12) 定义; 86 km 以上气动关闭、Ma 记 0."""
    rn, vn = np.linalg.norm(r), np.linalg.norm(v)
    h = rn - pk.re
    rho, sound, p = atmos(pk, h)
    f = unit(r)
    qh = unit(ea - np.dot(ea, f) * f)
    u, ps = math.radians(phi), math.radians(psi)
    b = math.sin(u) * f + math.cos(u) * (math.cos(ps) * qh + math.sin(ps) * np.cross(f, qh))
    vrel = v - np.cross([0.0, 0.0, pk.om], r)
    vr = np.linalg.norm(vrel)
    has = vr > 1e-9
    vh = vrel / vr if has else np.zeros(3)
    c = min(1.0, max(-1.0, float(np.dot(b, vh)))) if has else 0.0
    alp = math.degrees(math.acos(c)) if has else 0.0
    sp = np.cross(b, f)                                   # 式 (4-12'): 垂直段退化时沿用参考表做法取 r_hat x e_A0 投影
    bet = 0.0
    if has:
        if np.linalg.norm(sp) < 1e-9:
            sp = np.cross(f, qh)
        bet = math.degrees(math.asin(min(1.0, max(-1.0, float(np.dot(vh, unit(sp)))))))
    on = rho > 0.0 and has
    q = 0.5 * rho * vr * vr if on else 0.0
    ma = vr / sound if on else 0.0
    cx, cy = coef(pk, ma, alp) if on else (0.0, 0.0)
    lift_dir = unit(b - c * vh) if (on and 1.0 - c * c > 1e-24) else np.zeros(3)
    ang = np.cross(r, v)
    return dict(h=h, rho=rho, p=p, b=b, vh=vh, c=c, alp=alp, bet=bet, q=q, ma=ma, cx=cx, drag=q * pk.sref * cx, vr=vr,
                aero=q * pk.sref * (-cx * vh + cy * lift_dir) if on else np.zeros(3), vi=vn,
                gam=math.degrees(math.asin(min(1.0, max(-1.0, float(np.dot(r, v)) / (rn * vn))))),
                inc=math.degrees(math.acos(min(1.0, max(-1.0, float(ang[2]) / np.linalg.norm(ang))))))


def elements(pk, r, v):
    """二体轨道根数 (与表 3-4 的列一一对应)."""
    h = np.cross(r, v)
    rn, vn, hn = np.linalg.norm(r), np.linalg.norm(v), np.linalg.norm(h)
    ev = np.cross(v, h) / pk.mu - r / rn
    e = float(np.linalg.norm(ev))
    a = 1.0 / (2.0 / rn - vn * vn / pk.mu)
    node = np.cross([0.0, 0.0, 1.0], h)
    nn = np.linalg.norm(node)
    if e < 1e-12:                                        # 圆轨道: 近地点幅角无定义, 记 0
        nh = node / nn
        argp, ta = 0.0, math.degrees(math.atan2(np.dot(r, np.cross(h / hn, nh)), np.dot(r, nh))) % 360.0
    else:
        argp = math.degrees(math.acos(min(1.0, max(-1.0, float(np.dot(node, ev)) / (nn * e)))))
        argp = 360.0 - argp if ev[2] < 0.0 else argp
        ta = math.degrees(math.acos(min(1.0, max(-1.0, float(np.dot(ev, r)) / (e * rn)))))
        ta = 360.0 - ta if np.dot(r, v) < 0.0 else ta
    return [a / 1e3, e, math.degrees(math.acos(min(1.0, max(-1.0, float(h[2]) / hn)))), math.degrees(math.atan2(node[1], node[0])) % 360.0,
            argp, ta, a * (1.0 - e) / 1e3 - pk.re / 1e3, a * (1.0 + e) / 1e3 - pk.re / 1e3, 2.0 * math.pi * math.sqrt(a ** 3 / pk.mu)]


def subpoint(pk, r, t):
    """式 (D-6): 星下点经度 (0~360 度) 与纬度 (度)."""
    th = pk.om * np.asarray(t, float)
    xef, yef = np.cos(th) * r[..., 0] + np.sin(th) * r[..., 1], -np.sin(th) * r[..., 0] + np.cos(th) * r[..., 1]
    return np.degrees(np.arctan2(yef, xef)) % 360.0, np.degrees(np.arcsin(r[..., 2] / np.linalg.norm(r, axis=-1)))


def downrange(pk, r):
    """式 (D-8): 相对发射点初始位置的大圆弧长 (km)."""
    cosang = np.sum(r * pk.r0, axis=-1) / (np.linalg.norm(r, axis=-1) * pk.re)
    return pk.re * np.arccos(np.clip(cosang, -1.0, 1.0)) / 1e3


# ------------------------------------------------------------------ 独立重放
def propellant_used(pk, t_nodes, eta, a, b):
    """∫_a^b eta dt (节流比为节点的分段线性函数)."""
    total, tp, vp = 0.0, a, float(np.interp(a, t_nodes, eta))
    for tn, en in zip(t_nodes, eta):
        if a < tn < b:
            total += 0.5 * (vp + en) * (tn - tp)
            tp, vp = tn, float(en)
    return total + 0.5 * (vp + float(np.interp(b, t_nodes, eta))) * (b - tp)


def replay(pk, prog, mpl, az, t_sep, t_ign, t_seco1, t_restart, dt, marks):
    """只用程序表与数据包重新积分 (RK4 定步长, 在程序节点与记录时刻处切分步长).

    一级关机与二级燃尽按质量判据在步内二分定位, 抛罩按高度二分定位; 级间分离、二级一次点火 / 关机与
    二次点火的时刻来自事件表 (它们是时序指令). 返回 (记录字典, 时序).
    """
    tn, phi_n, psi_n, eta_n = prog
    ea = pk.aim(az)
    y = np.concatenate([pk.r0, np.cross([0.0, 0.0, pk.om], pk.r0), [pk.m1 + pk.m2 + pk.fair + mpl]])
    m_meco = pk.m1 - pk.mp1 + pk.m2 + pk.fair + mpl
    m_end = pk.burnout + mpl
    out = {"t": [], "y": [], "q": [], "ma": [], "alp": [], "bet": [], "P": [], "drag": [], "md": [], "nx": [], "ny": [], "nz": []}

    def acc(t, yy, eng, full=False):
        d = derived(pk, ea, yy[:3], yy[3:6], float(np.interp(t, tn, phi_n)), float(np.interp(t, tn, psi_n)))
        eta = float(np.interp(t, tn, eta_n))
        if eng == 1:
            p_wr, md = eta * (pk.psl + (pk.pvac - pk.psl) * (1.0 - d["p"] / pk.p0)), eta * pk.md1
        elif eng == 2:
            p_wr, md = eta * pk.p2, eta * pk.md2
        else:
            p_wr = md = 0.0
        w = (p_wr * d["b"] + d["aero"]) / yy[6]
        a = w - pk.mu * yy[:3] / np.linalg.norm(yy[:3]) ** 3
        if not full:
            return np.concatenate([yy[3:6], a, [-md]])
        sal = math.sqrt(max(1.0 - d["c"] ** 2, 0.0))
        yb = (d["vh"] - d["c"] * d["b"]) / sal if (d["c"] ** 2 < 1.0 and np.linalg.norm(d["vh"]) > 0.0) else np.zeros(3)
        zb = np.cross(d["b"], yb)
        for k, val in (("q", d["q"]), ("ma", d["ma"]), ("alp", d["alp"]), ("bet", d["bet"]), ("P", p_wr), ("drag", d["drag"]),
                       ("md", md), ("nx", np.dot(w, d["b"]) / pk.g0), ("ny", np.dot(w, yb) / pk.g0), ("nz", np.dot(w, zb) / pk.g0)):
            out[k].append(float(val))
        return np.concatenate([yy[3:6], a, [-md]])

    def step(t, yy, eng, h):
        k1 = acc(t, yy, eng)
        k2 = acc(t + h / 2, yy + h / 2 * k1, eng)
        k3 = acc(t + h / 2, yy + h / 2 * k2, eng)
        k4 = acc(t + h, yy + h * k3, eng)
        return yy + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

    def bisect(t, yy, eng, h, hit):
        lo, hi = 0.0, h
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            lo, hi = (lo, mid) if hit(step(t, yy, eng, mid)) else (mid, hi)
        return hi

    def record(t, eng):
        out["t"].append(t)
        out["y"].append(np.array(y))
        acc(t, y, eng, True)

    state = {"t": 0.0, "fair": True}
    im = [0]                                              # 下一个尚未到达的记录时刻在 marks 中的下标

    def next_mark(tnow):
        """严格晚于 tnow 的下一个记录时刻 (与当前时刻重合的已记录过, 跳过); 没有则返回 None."""
        while im[0] < len(marks) and marks[im[0]] <= tnow + 1e-12:
            im[0] += 1
        return marks[im[0]] if im[0] < len(marks) else None

    def run(eng, t1):
        """把当前状态以发动机状态 eng 积分到 t1 (None 为积分到燃尽); 沿途在每个记录时刻记录状态. 返回是否燃尽."""
        m_level = m_meco if eng == 1 else m_end
        while t1 is None or state["t"] < t1 - 1e-12:
            t = state["t"]
            h = dt if t1 is None else min(dt, t1 - t)
            mk = next_mark(t)                             # 记录时刻与程序节点处切分步长, 到点即记录
            hit = None
            if mk is not None and mk <= t + h + 1e-9 and (t1 is None or mk < t1 - 1e-9):
                hit, h = mk, mk - t                       # 这一步会到达记录时刻: 把步长收到该点 (浮点累积误差按 1e-9 s 容差)
            yn = step(t, y, eng, h)
            if eng and y[6] > m_level >= yn[6]:
                he = bisect(t, y, eng, h, lambda s: s[6] <= m_level)
                y[:] = step(t, y, eng, he)
                state["t"] = t + he
                return True
            if state["fair"] and np.linalg.norm(y[:3]) - pk.re < pk.fair_h <= np.linalg.norm(yn[:3]) - pk.re:
                he = bisect(t, y, eng, h, lambda s: np.linalg.norm(s[:3]) - pk.re >= pk.fair_h)
                y[:] = step(t, y, eng, he)
                state["t"] += he
                record(state["t"], eng)                   # 抛离前
                state["fair"] = False
                y[6] -= pk.fair
                record(state["t"], eng)                   # 抛离后
                continue
            y[:] = yn
            state["t"] = t + h if hit is None else hit     # 到达记录时刻时把时刻对齐到该点
            if hit is not None:
                record(state["t"], eng)
        return False

    record(0.0, 1)
    run(1, None)
    tl = dict(meco=state["t"])
    record(tl["meco"], 0)                               # 一级关机 (燃尽)
    run(0, t_sep)                                       # 关机到分离: 一级仍连着, 质量不变
    record(t_sep, 0)                                    # 分离前
    y[6] -= pk.drop1
    record(t_sep, 0)                                    # 分离后
    run(0, t_ign)
    record(t_ign, 2)
    run(2, t_seco1)
    record(t_seco1, 0)
    run(0, t_restart)
    record(t_restart, 2)
    run(2, None)
    tl["tf"] = state["t"]
    record(tl["tf"], 2)
    out["y"] = np.array(out["y"])
    return out, tl


# ------------------------------------------------------------------ 校验
class Report:
    def __init__(self):
        self.items, self.metrics = [], {}

    def add(self, name, ok, detail=""):
        self.items.append(dict(check=name, passed=bool(ok), detail=detail))
        print("  [%s] %s%s" % ("通过" if ok else "失败", name, ("  (" + detail + ")") if detail else ""))

    @property
    def failed(self):
        return [it for it in self.items if not it["passed"]]


def read_numeric(path, header, rep, name, allow_extra=False):
    """读数值表并核验格式: UTF-8 无 BOM、英文逗号、列名列序与表头逐字一致、各行列数一致、全部可解析为数值."""
    raw = Path(path).read_bytes()
    text = raw.decode("utf-8")
    rows = [r for r in csv.reader(text.splitlines()) if r]
    head_ok = rows[0] == header or (allow_extra and rows[0][:len(header)] == header and len(rows[0]) > len(header))
    rep.add("%s: UTF-8 无 BOM、英文逗号、列名列序与表头逐字一致、各行列数一致、全部可解析" % name,
            not raw.startswith(b"\xef\xbb\xbf") and head_ok and all(len(r) == len(rows[0]) for r in rows),
            "" if head_ok else "表头不符: %s" % rows[0])
    try:
        tab = np.array([[float(v) for v in r] for r in rows[1:]])
    except ValueError:
        tab = None
        rep.add("%s: 全部字段可解析为数值" % name, False)
    return tab, rows[0]


def effective_nodes(t, v, tol=2e-5):
    """分段线性折线的有效节点数 (与相邻点共线、删去不改变函数的点不计; 整列为 0 记 0).

    tol 取 2e-5: 程序表给 6 位小数, 插值点的舍入偏差约 1e-6 量级, 应判为共线.
    """
    t, v = np.asarray(t, float), np.asarray(v, float)
    if np.all(v == 0.0):
        return 0
    n, last = 1, 0
    for i in range(1, len(t) - 1):
        if abs(v[i] - (v[last] + (v[i + 1] - v[last]) * (t[i] - t[last]) / (t[i + 1] - t[last]))) > tol:
            n, last = n + 1, i
    return n + 1


def verify(data, folder, team, az=None, dt=0.1, skip_replay=False, out_json=None):
    d, pk, rep = Path(folder), Pack(data), Report()
    traj, th = read_numeric(d / ("traj_%s.csv" % team), TRAJ_HEADER, rep, "traj", allow_extra=True)
    orb, _ = read_numeric(d / ("orbit_%s.csv" % team), ORBIT_HEADER, rep, "orbit")
    prog, _ = read_numeric(d / ("program_%s.csv" % team), PROGRAM_HEADER, rep, "program")
    ev_raw = [r for r in csv.reader((d / ("events_%s.csv" % team)).read_text(encoding="utf-8").splitlines()) if r]
    rep.add("events: 表头逐字一致、各行列数一致", ev_raw[0] == EVENT_HEADER and all(len(r) == 8 for r in ev_raw))
    if traj is None or orb is None or prog is None or ev_raw[0] != EVENT_HEADER:
        return rep
    orb = orb[0]
    ev = [[int(r[0]), r[1]] + [float(v) for v in r[2:]] for r in ev_raw[1:]]
    extra = th[len(TRAJ_HEADER):]
    if az is None:
        az = float(traj[-1, len(TRAJ_HEADER) + extra.index("A0[deg]")]) if "A0[deg]" in extra else None
    rep.add("发射方位角: 由 traj 表尾追加列 A0[deg] 给出 (或由 --az 给出)", az is not None, "" if az is not None else "缺方位角")
    if az is None:
        return rep
    rep.metrics["azimuth_deg"] = az
    col = {k: traj[:, i] for i, k in enumerate(TRAJ_HEADER)}
    T = col["T[s]"]
    n = len(T)
    ev_t = {e[1]: e[2] for e in ev}
    t_meco, t_sep, t_ign, t_fair, t_seco1, t_restart, t_f = (ev_t[k] for k in EVENTS[1:])

    # ---------------- 结构 ----------------
    ev_times = [e[2] for e in ev]
    rep.add("events: 8 个事件齐全、按发生时刻升序、序号 1~8", sorted(e[1] for e in ev) == sorted(EVENTS)
            and [e[0] for e in ev] == list(range(1, 9)) and all(a <= b for a, b in zip(ev_times, ev_times[1:])))
    gaps = np.diff(np.unique(T))
    rep.add("traj: 时间非降、首行 t=0、不同时刻的相邻间隔 ≤ 0.5 s、末行 t 等于 orbit 表的终端时刻",
            bool(np.all(np.diff(T) >= 0) and T[0] == 0 and gaps.max() <= 0.5 + 1e-9 and abs(T[-1] - orb[0]) < 1e-6 and abs(T[-1] - t_f) < 1e-6),
            "最大间隔 %.3f s, t_f = %.3f s, 共 %d 行" % (gaps.max(), T[-1], n))
    rep.add("traj: 包含事件表的全部时刻 (误差 < 1e-3 s)", all(np.min(np.abs(T - e[2])) < 1e-3 for e in ev))
    dup = [t for t, c in zip(*np.unique(T, return_counts=True)) if c > 1]
    two_rows = all(np.sum(T == ev_t[k]) == 2 for k in DROPS) and all(
        abs(traj[np.where(T == ev_t[k])[0][-1], 22] - (traj[np.where(T == ev_t[k])[0][0], 22] - getattr(pk, DROPS[k]))) < 0.01 for k in DROPS)
    rep.add("traj: 抛离质量的两个事件处同一时刻各有两行 (抛离前、后), 其余时刻无重复行",
            two_rows and sorted(dup) == sorted(ev_t[k] for k in DROPS), "重复时刻: %s" % dup)
    rep.add("时序: 一级关机至级间分离 4 s、级间分离至二级一次点火 6 s、抛罩高度 100 km",
            abs(t_sep - t_meco - pk.sep_delay) < 1e-3 and abs(t_ign - t_sep - pk.ign_delay) < 1e-3
            and abs(next(e[3] for e in ev if e[1] == "抛整流罩") - pk.fair_h) < 1.0)

    # ---------------- 程序表 ----------------
    pt, pphi, ppsi, peta = prog.T
    lim = pk.lim
    n_phi, n_psi = effective_nodes(pt, pphi), effective_nodes(pt, ppsi)
    rep.metrics.update(program_rows=len(pt), nodes_phi=n_phi, nodes_psi=n_psi)
    rep.add("program: 节点时刻严格递增、覆盖 [0, t_f]", bool(np.all(np.diff(pt) > 0) and pt[0] == 0 and pt[-1] >= t_f - 1e-6))
    rep.add("program: 节流比落在 52%~100%", bool(np.all(peta >= pk.eta_lo - 1e-4) and np.all(peta <= pk.eta_hi + 1e-4)),
            "Thr ∈ [%.4f, %.4f]" % (peta.min(), peta.max()))
    rep.add("program: 程序角节点数 (宽松读法: 两通道非共线节点合计) ≤ %d" % lim["nodes"], n_phi + n_psi <= lim["nodes"],
            "俯仰 %d + 偏航 %d = %d" % (n_phi, n_psi, n_phi + n_psi))
    rep.add("program: 程序表行数 (严格读法: 各通道共用节点时刻) ≤ %d" % lim["nodes"], len(pt) <= lim["nodes"], "共 %d 行" % len(pt))
    rep.add("program: 与 traj 的 PHI / PSI 列自洽 (节点间线性插值, < 1e-3 度)",
            np.max(np.abs(col["PHI[deg]"] - np.interp(T, pt, pphi))) < 1e-3 and np.max(np.abs(col["PSI[deg]"] - np.interp(T, pt, ppsi))) < 1e-3)

    # ---------------- 逐行复算 ----------------
    R, V = traj[:, 1:4], traj[:, 4:7]
    ea = pk.aim(az)
    D = [derived(pk, ea, R[j], V[j], col["PHI[deg]"][j], col["PSI[deg]"][j]) for j in range(n)]

    def engine(j):
        """各行的发动机状态, 沿用参考表的事件行记法 (关机行记关机后, 点火与入轨行记点火后)."""
        t = T[j]
        if t < t_meco - 1e-9:
            return 1
        if t_ign - 1e-9 <= t < t_seco1 - 1e-9 or t >= t_restart - 1e-9:
            return 2
        return 0

    eng = np.array([engine(j) for j in range(n)])
    eta = np.interp(T, pt, peta)
    P = np.where(eng == 1, eta * np.array([pk.psl + (pk.pvac - pk.psl) * (1.0 - D[j]["p"] / pk.p0) for j in range(n)]),
                 np.where(eng == 2, eta * pk.p2, 0.0))
    MD = np.where(eng == 1, eta * pk.md1, np.where(eng == 2, eta * pk.md2, 0.0))
    W = [(P[j] * D[j]["b"] + D[j]["aero"]) / traj[j, 22] for j in range(n)]
    NX = np.array([np.dot(W[j], D[j]["b"]) for j in range(n)]) / pk.g0
    NY = np.array([np.dot(W[j], (D[j]["vh"] - D[j]["c"] * D[j]["b"]) / math.sqrt(max(1.0 - D[j]["c"] ** 2, 1e-30)))
                   if np.linalg.norm(D[j]["vh"]) > 0.0 else 0.0 for j in range(n)]) / pk.g0
    NZ = np.array([np.dot(W[j], np.cross(D[j]["b"], (D[j]["vh"] - D[j]["c"] * D[j]["b"]) / math.sqrt(max(1.0 - D[j]["c"] ** 2, 1e-30))))
                   if np.linalg.norm(D[j]["vh"]) > 0.0 else 0.0 for j in range(n)]) / pk.g0
    lon, lat = subpoint(pk, R, T)
    vr = np.array([D[j]["vr"] for j in range(n)])
    # 容差 = 该列输出末位的半个单位, 再加上位置速度与程序角列的末位舍入经公式传播的量
    cmp_cols = [("Altitude[m]", np.array([D[j]["h"] for j in range(n)]), 1e-2), ("VI[m/s]", np.array([D[j]["vi"] for j in range(n)]), 1.5e-4),
                ("THEfg[deg]", np.array([D[j]["gam"] for j in range(n)]), 1.5e-4), ("INC[deg]", np.array([D[j]["inc"] for j in range(n)]), 1.5e-4),
                ("L[deg]", lon, 1e-4), ("B[deg]", lat, 1e-4), ("Downrange[km]", downrange(pk, R), 1e-3),
                ("Q[kPa]", np.array([D[j]["q"] for j in range(n)]) / 1e3, 1e-4), ("Ma", np.array([D[j]["ma"] for j in range(n)]), 1e-4),
                ("P[kN]", P / 1e3, 5e-3), ("Drag[kN]", np.array([D[j]["drag"] for j in range(n)]) / 1e3, 5e-3),
                ("DM[kg/s]", MD, 1e-2), ("NX[g]", NX, 2e-4), ("NZ[g]", NZ, 2e-4)]
    devs = [(float(np.max(np.abs(col[k] - v))) / tol, k) for k, v, tol in cmp_cols]
    ang_ok = vr > 1e-3                                     # 相对速度近零处 (起飞瞬间) 攻角、侧滑角无定义, 不比
    for name, key in (("ALP", "alp"), ("BET", "bet")):     # 攻角的舍入传播 ~ 速度末位 / 相对速度
        dv = np.abs(col[name + "[deg]"][ang_ok] - np.array([D[j][key] for j in range(n) if ang_ok[j]]))
        devs.append((float(np.max(dv / np.maximum(1e-4, np.degrees(2e-4 / vr[ang_ok])))), name + "[deg]"))
    worst = max(devs)
    rep.add("traj: 位置速度列之外的各列由前 7 列与程序角复算一致 (差值在输出位数的舍入传播以内)",
            worst[0] <= 1.0, "最大偏差 %s 为容差的 %.2f 倍" % (worst[1], worst[0]))
    rep.add("traj: 法向过载 NY 的幅值与复算一致 (符号约定见报告)", float(np.max(np.abs(np.abs(col["NY[g]"]) - np.abs(NY)))) < 2e-4,
            "max|NY| = %.4f g" % np.abs(NY).max())
    rep.metrics["downrange_max_km"] = float(downrange(pk, R).max())

    # ---------------- 质量收支 ----------------
    used1 = pk.md1 * propellant_used(pk, pt, peta, 0.0, t_meco)
    used2 = pk.md2 * (propellant_used(pk, pt, peta, t_ign, t_seco1) + propellant_used(pk, pt, peta, t_restart, t_f))
    M = col["M[kg]"]
    payload = M[-1] - pk.burnout

    def used_mass(tt):
        """到时刻 tt 为止按程序表的节流积分得到的累计推进剂耗量."""
        u = pk.md1 * propellant_used(pk, pt, peta, 0.0, min(tt, t_meco))
        if tt > t_ign + 1e-9:
            u += pk.md2 * propellant_used(pk, pt, peta, t_ign, min(tt, t_seco1))
        if tt > t_restart + 1e-9:
            u += pk.md2 * propellant_used(pk, pt, peta, t_restart, min(tt, t_f))
        return u

    mass_err = 0.0
    for j in range(n):                                   # 解析质量: 初重 - 累计耗量 - 已抛离质量
        m_calc = pk.m1 + pk.m2 + pk.fair + payload - used_mass(T[j])
        m_calc -= pk.drop1 * (T[j] > t_sep + 1e-9) + pk.fair * (T[j] > t_fair + 1e-9)
        same = np.where(T == T[j])[0]
        if len(same) > 1:                                # 抛离事件的两行: 第一行抛离前, 第二行抛离后
            m_calc -= (pk.drop1 if abs(T[j] - t_sep) < 1e-9 else pk.fair) * (j == same[1])
        mass_err = max(mass_err, abs(m_calc - M[j]))
    closure = M[0] - M[-1] - pk.drop1 - pk.fair - used_mass(t_f)
    rep.metrics.update(payload_kg=payload, used_stage1_kg=used1, used_stage2_kg=used2, mass_closure_kg=closure)
    rep.add("质量: 一级耗量 = 可用推进剂 (差 < 1 kg)", abs(used1 - pk.mp1) < 1.0, "%.3f kg 对 %.1f kg" % (used1, pk.mp1))
    rep.add("质量: 二级两次点火耗量 = 可用推进剂 (耗尽关机, 无剩余; 差 < 1 kg)", abs(used2 - pk.mp2) < 1.0, "%.3f kg 对 %.1f kg" % (used2, pk.mp2))
    rep.add("质量: M 列与程序表的节流积分、事件抛离量自洽 (逐行 < 0.05 kg, 总闭合 < 1 kg)", mass_err < 0.05 and abs(closure) < 1.0,
            "逐行最大偏差 %.4f kg, 总闭合 %.4f kg" % (mass_err, closure))

    # ---------------- 事件表 ----------------
    ev_ok, ev_detail = True, []
    for e in ev:
        idx = np.where(np.abs(T - e[2]) < 1e-9)[0]
        if not len(idx):
            ev_ok = False
            continue
        j = idx[0]
        dm = getattr(pk, DROPS[e[1]]) if e[1] in DROPS else 0.0
        ev_ok &= abs(e[3] - traj[j, 7]) < 0.02 and abs(e[4] - traj[j, 11]) < 2e-4 and abs(e[5] - traj[j, 12]) < 2e-4
        ev_ok &= abs(e[6] - M[j]) < 0.02 and abs(e[7] - dm) < 0.02
    rep.add("events: 各事件的高度、速度、弹道倾角、抛离前质量与抛离量同 traj 一致", bool(ev_ok))

    # ---------------- 终端与约束 ----------------
    hf, vf, gam_f = traj[-1, 7], traj[-1, 11], traj[-1, 12]
    inc_f = traj[-1, 13]
    el = elements(pk, R[-1], V[-1])
    rep.add("终端: 四项入轨条件 (高度 ±10 km、速度 ±50 m/s、弹道倾角 ±0.5 度、倾角 ±0.5 度)",
            abs(hf - pk.h_t) <= lim["dh"] and abs(vf - pk.v_circ) <= lim["dv"] and abs(gam_f) <= lim["dg"] and abs(inc_f - pk.inc_t) <= lim["di"],
            "h = %.1f m, V = %.4f m/s, gam = %.4f deg, inc = %.4f deg" % (hf, vf, gam_f, inc_f))
    a_, e_, inc_, raan_, argp_, ta_, hp_, ha_, per_ = el
    u_diff = abs((orb[5] + orb[6] - argp_ - ta_ + 180.0) % 360.0 - 180.0)     # 纬度幅角 = 近地点幅角 + 真近点角
    ang_tol = max(1e-3, math.degrees(2e-4 / (e_ * vf)))            # 近圆轨道的近地点方向对速度末位舍入敏感, 容差按偏心率放大
    rep.add("orbit: 与末行位置速度复算的轨道根数一致",
            abs(orb[1] - a_) <= 1e-3 and abs(orb[2] - e_) <= 1e-5 and abs(orb[3] - inc_) <= 1e-3 and abs(orb[4] - raan_) <= 1e-3
            and u_diff <= 1e-3 and abs(orb[5] - argp_) <= ang_tol and abs(orb[6] - ta_) <= ang_tol
            and abs(orb[7] - hp_) <= 1e-3 and abs(orb[8] - ha_) <= 1e-3 and abs(orb[9] - per_) <= 2e-2,
            "e = %.6f, hp = %.3f km, ha = %.3f km" % (e_, hp_, ha_))

    # ---------------- 过程与控制约束 (按表内列, 即评委复算的口径) ----------------
    Q, MA, ALP = col["Q[kPa]"], col["Ma"], col["ALP[deg]"]
    uniq = np.concatenate([[True], np.diff(T) > 0])        # 抛离事件的重复时刻只取一行
    rate = np.abs(np.diff(ALP[uniq])) / np.diff(T[uniq])
    tr = (MA >= pk.tr[0]) & (MA <= pk.tr[1])
    m_ = dict(q_kPa=float(Q.max()), alp_max_deg=float(ALP.max()), alp_transonic_deg=float(ALP[tr].max()) if tr.any() else 0.0,
              alp_rate_deg_s=float(rate.max()), nx_stage1_g=float(col["NX[g]"][eng == 1].max()), nx_stage2_g=float(col["NX[g]"][eng == 2].max()),
              ny_abs_g=float(np.abs(col["NY[g]"]).max()))
    lims = dict(q_kPa=lim["q"] / 1e3, alp_max_deg=lim["alp"], alp_transonic_deg=lim["atr"], alp_rate_deg_s=lim["rate"],
                nx_stage1_g=lim["nx1"], nx_stage2_g=lim["nx2"], ny_abs_g=lim["ny"])
    rep.metrics.update(m_)
    rep.metrics["constraint_margin_pct"] = {k: 100.0 * (1.0 - m_[k] / lims[k]) for k in m_}
    rep.add("过程约束: 动压 ≤ 40 kPa", m_["q_kPa"] <= lims["q_kPa"], "%.4f kPa" % m_["q_kPa"])
    rep.add("过程约束: 跨声速段 (Ma 0.8~1.4) 攻角 ≤ 3 度", m_["alp_transonic_deg"] <= lims["alp_transonic_deg"], "%.4f 度" % m_["alp_transonic_deg"])
    rep.add("过程约束: 其余段攻角 ≤ 8 度 (全程)", m_["alp_max_deg"] <= lims["alp_max_deg"], "%.4f 度" % m_["alp_max_deg"])
    rep.add("过程约束: 一级段轴向过载 ≤ 4 g", m_["nx_stage1_g"] <= lims["nx_stage1_g"], "%.4f g" % m_["nx_stage1_g"])
    rep.add("过程约束: 二级段轴向过载 ≤ 12 g", m_["nx_stage2_g"] <= lims["nx_stage2_g"], "%.4f g" % m_["nx_stage2_g"])
    rep.add("过程约束: 法向过载 ≤ 2 g", m_["ny_abs_g"] <= lims["ny_abs_g"], "%.4f g" % m_["ny_abs_g"])
    rep.add("控制约束: 攻角变化率 (ALP 列逐差) ≤ 5 度/s", m_["alp_rate_deg_s"] <= lims["alp_rate_deg_s"], "%.4f 度/s" % m_["alp_rate_deg_s"])
    rep.metrics["payload_kg"] = payload

    # ---------------- 独立重放 ----------------
    if not skip_replay:
        marks = sorted(set(np.unique(T).tolist()) | set(pt.tolist()))
        rp, tl = replay(pk, (pt, pphi, ppsi, peta), payload, az, t_sep, t_ign, t_seco1, t_restart, dt, marks)
        rt, ry = np.array(rp["t"]), rp["y"]
        idx = np.empty(n, dtype=int)
        for j in range(n):                               # 每行对应 1e-3 s 内质量最接近的重放记录 (抛离前、后各有一条)
            cand = np.where(np.abs(rt - T[j]) < 1e-3)[0]
            if not len(cand):
                cand = np.array([int(np.argmin(np.abs(rt - T[j])))])
            idx[j] = cand[int(np.argmin(np.abs(ry[cand, 6] - M[j])))]
        exact = np.abs(rt[idx] - T) < 1e-3
        dpos = np.linalg.norm(ry[idx, :3] - R, axis=1)
        dvel = np.linalg.norm(ry[idx, 3:6] - V, axis=1)
        dmass = np.abs(ry[idx, 6] - M)
        rep.add("重放: 由程序表与数据包独立积分, 事件时刻与事件表一致 (< 0.01 s)",
                abs(tl["meco"] - t_meco) < 0.01 and abs(tl["tf"] - t_f) < 0.01, "一级关机差 %+.4f s, 入轨差 %+.4f s" % (
                    tl["meco"] - t_meco, tl["tf"] - t_f))
        rep.add("重放: 与 traj 逐行对比 (位置 < 10 m、速度 < 0.01 m/s、质量 < 0.05 kg)",
                bool(exact.all() and dpos.max() < 10.0 and dvel.max() < 0.01 and dmass.max() < 0.05),
                "最大位置差 %.3f m, 速度差 %.5f m/s, 质量差 %.4f kg" % (dpos.max(), dvel.max(), dmass.max()))
        rep.metrics.update(replay_max_pos_m=float(dpos.max()), replay_max_vel_m_s=float(dvel.max()))
    if out_json:
        Path(out_json).write_text(json.dumps(dict(passed=not rep.failed, checks=rep.items, metrics=rep.metrics), ensure_ascii=False, indent=1),
                                  encoding="utf-8")
    return rep


def main():
    ap = argparse.ArgumentParser(description="赛题一交付数据独立校验器")
    ap.add_argument("--data", required=True, help="数据包目录")
    ap.add_argument("--dir", required=True, help="交付文件所在目录")
    ap.add_argument("--id", required=True, help="队号 (文件名后缀)")
    ap.add_argument("--az", type=float, default=None, help="发射方位角 (deg); traj 表尾无 A0[deg] 列时必须给出")
    ap.add_argument("--dt", type=float, default=0.1, help="重放的积分步长 (s)")
    ap.add_argument("--skip-replay", action="store_true")
    ap.add_argument("--json", default=None, help="核验明细输出路径")
    args = ap.parse_args()
    for _s in (sys.stdout, sys.stderr):           # 控制台编码 (如 Windows 的 GBK) 里没有的字符用问号代替, 不让一行打印中断整个流程
        if hasattr(_s, "reconfigure"):
            _s.reconfigure(errors="replace")
    try:
        rep = verify(args.data, args.dir, args.id, args.az, args.dt, args.skip_replay, args.json)
    except Exception as exc:  # noqa: BLE001
        print("校验器无法完成: %s: %s" % (type(exc).__name__, exc))
        return 1
    print("合计 %d 项, 未通过 %d 项: %s" % (len(rep.items), len(rep.failed), "全部通过" if not rep.failed else "、".join(it["check"] for it in rep.failed)))
    return 0 if not rep.failed else 1


if __name__ == "__main__":
    sys.exit(main())
