"""赛题一 官方模型 (V2.2) 的独立实现 —— 用于对数与摸底 (recon, 非交付代码).

口径全部取自赛题说明第四章 / 附录 A, C, D 与数据包 constraints.txt.
"""
import csv
import os

import numpy as np

# ---- 常量 (表 4-5) ----
MU = 3.986004418e14
RE = 6378137.0
G0 = 9.80665
P0 = 101325.0
OMEGA = np.array([0.0, 0.0, 7.292115e-5])
J2 = 1.082626e-3
R_AIR = 287.05287
GAMMA_AIR = 1.4
SREF = 21.24
LAT0 = 36.633
LON0 = 121.198
H_AERO_CUT = 86000.0

# ---- 火箭参数 (附录 A) ----
S1_M, S1_MP = 385000.0, 340000.0
S1_PSL, S1_PVAC, S1_MDOT = 6300e3, 7140e3, 2213.0
S2_M, S2_MP = 70000.0, 63000.0
S2_PVAC, S2_MDOT = 1020e3, 316.0
S1_DRY = S1_M - S1_MP          # 45 t, 分离时整体抛离
S2_DRY = S2_M - S2_MP          # 7 t
FAIRING = 2000.0
SEP_DELAY, IGN_DELAY = 4.0, 6.0
FAIRING_H = 100000.0
ETA_MIN, ETA_MAX = 0.52, 1.0

# US76 分层: (基准几何高度 m, 基准温度 K, 温度梯度 K/m) —— 不作位势换算
_LAYERS = [(0.0, 288.15, -0.0065), (11000.0, 216.65, 0.0), (20000.0, 216.65, 0.001),
           (32000.0, 228.65, 0.0028), (47000.0, 270.65, 0.0), (51000.0, 270.65, -0.0028),
           (71000.0, 214.65, -0.002)]
_LAYERS_P = [P0]
for _i in range(1, len(_LAYERS)):
    _hb, _tb, _lb = _LAYERS[_i - 1]
    _ht, _tt, _lt = _LAYERS[_i]
    _pb = _LAYERS_P[-1]
    if _lb == 0.0:
        _p = _pb * np.exp(-G0 * (_ht - _hb) / (R_AIR * _tb))
    else:
        _p = _pb * (_tt / _tb) ** (-G0 / (R_AIR * _lb))
    _LAYERS_P.append(_p)


def atmos(h):
    """US76, 几何高度直接代入分层公式; 86 km 以上 rho=0. 返回 (rho, 声速, p).

    注意: 86 km 截断的只是气动; 一级推力的高度压差修正 (式 4-7) 在 86 km 以上仍需压强,
    故压强按 86 km 处等温外推 (量级 0.36 Pa -> 0.03 Pa, 对推力影响 < 0.003 kN).
    """
    if h < 0.0:
        h = 0.0
    if h >= H_AERO_CUT:
        return 0.0, _A86, _p_above86(h)
    for (hb, tb, lb), pb in zip(reversed(_LAYERS), reversed(_LAYERS_P)):
        if h >= hb:
            t = tb + lb * (h - hb)
            if lb == 0.0:
                p = pb * np.exp(-G0 * (h - hb) / (R_AIR * tb))
            else:
                p = pb * (t / tb) ** (-G0 / (R_AIR * lb))
            return p / (R_AIR * t), np.sqrt(GAMMA_AIR * R_AIR * t), p
    raise ValueError("h<0")


_T86 = _LAYERS[-1][1] + _LAYERS[-1][2] * (H_AERO_CUT - _LAYERS[-1][2] * 0 - _LAYERS[-1][0])
_P86 = _LAYERS_P[-1] * (_T86 / _LAYERS[-1][1]) ** (-G0 / (R_AIR * _LAYERS[-1][2]))
_A86 = np.sqrt(GAMMA_AIR * R_AIR * _T86)


def _p_above86(h):
    """86 km 以上按等温外推 (仅用于推力压差修正与诊断, 气动已关闭)."""
    return _P86 * np.exp(-G0 * (h - H_AERO_CUT) / (R_AIR * _T86))


def load_aero(path):
    rows = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or line.startswith("mach,"):
                continue
            rows.append([float(x) for x in line.strip().split(",")])
    arr = np.array(rows)
    ma = np.unique(arr[:, 0])
    al = np.unique(arr[:, 1])
    cx = np.zeros((len(ma), len(al)))
    cy = np.zeros((len(ma), len(al)))
    for m, a, x, y in arr:
        cx[np.searchsorted(ma, m), np.searchsorted(al, a)] = x
        cy[np.searchsorted(ma, m), np.searchsorted(al, a)] = y
    return ma, al, cx, cy


class Aero:
    def __init__(self, path):
        self.ma, self.al, self.cx, self.cy = load_aero(path)

    def __call__(self, mach, alpha_deg):
        """线性插值 + 钳位 (Ma∈[0.3,10], |alpha|<=12). 返回 (cx, cy, cy_signed)."""
        m = min(max(mach, self.ma[0]), self.ma[-1])
        a = min(max(abs(alpha_deg), 0.0), self.al[-1])
        cx = self._interp2(m, a, self.cx)
        cy = self._interp2(m, a, self.cy)
        if alpha_deg < 0:
            cy = -cy
        return cx, cy

    def _interp2(self, m, a, tab):
        i = min(np.searchsorted(self.ma, m, side="right") - 1, len(self.ma) - 2)
        j = min(np.searchsorted(self.al, a, side="right") - 1, len(self.al) - 2)
        i, j = max(i, 0), max(j, 0)
        tm = (m - self.ma[i]) / (self.ma[i + 1] - self.ma[i])
        ta = (a - self.al[j]) / (self.al[j + 1] - self.al[j])
        return ((1 - tm) * (1 - ta) * tab[i, j] + tm * (1 - ta) * tab[i + 1, j]
                + (1 - tm) * ta * tab[i, j + 1] + tm * ta * tab[i + 1, j + 1])


def launch_geometry(lat=LAT0, lon=LON0):
    b0, l0 = np.radians(lat), np.radians(lon)
    f0 = np.array([np.cos(b0) * np.cos(l0), np.cos(b0) * np.sin(l0), np.sin(b0)])
    n0 = np.array([-np.sin(b0) * np.cos(l0), -np.sin(b0) * np.sin(l0), np.cos(b0)])
    e0 = np.array([-np.sin(l0), np.cos(l0), 0.0])
    return f0, n0, e0


def aim_vector(az_deg):
    f0, n0, e0 = launch_geometry()
    a = np.radians(az_deg)
    return np.cos(a) * n0 + np.sin(a) * e0


def thrust_dir(phi_deg, psi_deg, r, ea0):
    """式 (4-11): 当地程序角 -> 推力方向单位矢 (ECI)."""
    f = r / np.linalg.norm(r)
    q = ea0 - np.dot(ea0, f) * f
    q = q / np.linalg.norm(q)
    s = np.cross(f, q)
    up, ph = np.radians(phi_deg), np.radians(psi_deg)
    return np.sin(up) * f + np.cos(up) * (np.cos(ph) * q + np.sin(ph) * s)


def unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


def orbit_elements(r, v):
    h = np.cross(r, v)
    rn = np.linalg.norm(r)
    vn = np.linalg.norm(v)
    evec = np.cross(v, h) / MU - r / rn
    e = np.linalg.norm(evec)
    energy = vn * vn / 2.0 - MU / rn
    a = -MU / (2.0 * energy)
    inc = np.degrees(np.arccos(h[2] / np.linalg.norm(h)))
    n = np.cross([0.0, 0.0, 1.0], h)
    raan = np.degrees(np.arctan2(n[1], n[0])) % 360.0
    argp = np.degrees(np.arccos(np.dot(unit(n), evec) / e)) if e > 1e-12 else 0.0
    if evec[2] < 0:
        argp = 360.0 - argp
    ta = np.degrees(np.arccos(np.dot(evec, r) / (e * rn))) if e > 1e-12 else 0.0
    if np.dot(r, v) < 0:
        ta = 360.0 - ta
    period = 2.0 * np.pi * np.sqrt(a ** 3 / MU)
    return dict(a=a, e=e, inc=inc, raan=raan, argp=argp, ta=ta,
                hp=a * (1 - e) - RE, ha=a * (1 + e) - RE, period=period)


def subpoint(r, t):
    """式 (D-6): 惯性位置 -> 地固系星下点经纬度."""
    th = OMEGA[2] * t
    c, s = np.cos(th), np.sin(th)
    x_ef = c * r[0] + s * r[1]
    y_ef = -s * r[0] + c * r[1]
    z_ef = r[2]
    return np.degrees(np.arctan2(y_ef, x_ef)) % 360.0, np.degrees(np.arcsin(z_ef / np.linalg.norm(r)))


def read_kv(path):
    out, sec = {}, None
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("["):
                sec = line.strip("[]")
                out[sec] = {}
            elif ":" in line:
                k, v = line.split(":", 1)
                out[sec][k.strip()] = v.strip()
    return out


def read_program(path):
    """飞行程序表 T,PHI,PSI,Thr -> ndarray."""
    rows = []
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rows.append([float(row[k]) for k in ("T[s]", "PHI[deg]", "PSI[deg]", "Thr")])
    return np.array(rows)
