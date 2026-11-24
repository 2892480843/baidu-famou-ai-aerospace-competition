"""表 3-3 弹道时间序列的导出列 (27 列), 全部由 (t, r, v, m) 与飞行程序向量化重算.

积分器在运行中记录的辅助量与这里的结果互相对拍 (tests/test_units.py), 保证同一套物理在
标量热循环与向量化两条路径上一致. verify.py 不使用本模块, 它独立重算同样的公式.
"""
import math

import numpy as np

from . import geometry as geo

# 各表列名 (与数据包参考文件的表头逐字一致)
TRAJ_HEADER = ["T[s]", "XI[m]", "YI[m]", "ZI[m]", "VXI[m/s]", "VYI[m/s]", "VZI[m/s]", "Altitude[m]", "L[deg]",
               "B[deg]", "Downrange[km]", "VI[m/s]", "THEfg[deg]", "INC[deg]", "PHI[deg]", "PSI[deg]", "ALP[deg]",
               "BET[deg]", "Ma", "Q[kPa]", "P[kN]", "Drag[kN]", "M[kg]", "DM[kg/s]", "NX[g]", "NY[g]", "NZ[g]"]
ORBIT_HEADER = ["T[s]", "a[km]", "e", "INC[deg]", "RAAN[deg]", "ARGP[deg]", "TA[deg]", "hp[km]", "ha[km]", "Period[s]"]
EVENT_HEADER = ["No", "Event", "T[s]", "Altitude[m]", "VI[m/s]", "THEfg[deg]", "M[kg]", "dM[kg]"]
PROGRAM_HEADER = ["T[s]", "PHI[deg]", "PSI[deg]", "Thr"]


def unit(v):
    """按最后一维归一化 (零矢量保持为零)."""
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.where(n > 0.0, n, 1.0)


def state_angles(r, v):
    """由位置、速度求 (地心距, 惯性速度, 弹道倾角 deg, 轨道倾角 deg). 式 (4-13), (4-14)."""
    rn, vn = np.linalg.norm(r, axis=-1), np.linalg.norm(v, axis=-1)
    ang = np.cross(r, v)
    return (rn, vn, np.degrees(np.arcsin(np.clip(np.sum(r * v, axis=-1) / (rn * vn), -1.0, 1.0))),
            np.degrees(np.arccos(np.clip(ang[..., 2] / np.linalg.norm(ang, axis=-1), -1.0, 1.0))))


def thrust_direction(r, phi, psi, az, lat, lon):
    """式 (4-11) 的向量化形式: 程序角 (度) -> 推力方向单位矢."""
    f = unit(r)
    ea0 = geo.aim_vector(az, lat, lon)
    q = unit(ea0 - np.sum(ea0 * f, axis=-1, keepdims=True) * f)
    up, ps = np.radians(np.asarray(phi, float))[..., None], np.radians(np.asarray(psi, float))[..., None]
    return np.sin(up) * f + np.cos(up) * (np.cos(ps) * q + np.sin(ps) * np.cross(f, q))


def slip_normal(b, r, az, lat, lon):
    """式 (4-12') 的 s_p = normalize(b x r_hat); 垂直段 (b 与地心矢径平行) 退化, 沿用参考表做法取 s_hat.

    参考表在垂直段的 BET 为负、转入程序段后为正, 对应官方生成器在垂直段取 r_hat x e_A0 方向.
    """
    f = unit(r)
    sp = np.cross(b, f)
    weak = np.linalg.norm(sp, axis=-1) < 1e-9
    ea0 = geo.aim_vector(az, lat, lon)
    q = unit(ea0 - np.sum(ea0 * f, axis=-1, keepdims=True) * f)
    return np.where(weak[..., None], np.cross(f, q), unit(sp))


def trajectory_columns(sim, az, t, r, v, m, eng, eta, phi, psi):
    """计算表 3-3 的全部列.

    sim: Simulator (提供大气、气动表与火箭参数); eng: 各行发动机状态 (0 关机 / 1 一级 / 2 二级);
    eta: 各行节流比; phi/psi: 各行程序角 (度). 返回 {列名: 数组}, 单位与表头一致.
    """
    R, atm, aero = sim.R, sim.atm, sim.aero
    t, m, eng, eta, phi, psi = (np.asarray(a, float) for a in (t, m, eng, eta, phi, psi))
    r, v = np.asarray(r, float), np.asarray(v, float)
    vrel = v - np.cross([0.0, 0.0, R.omega], r)                # v_rel = v - omega_E x r
    vr = np.linalg.norm(vrel, axis=-1)
    has = vr > 1e-9
    vh = vrel / np.where(has, vr, 1.0)[..., None]
    rn, vn, gamma, inc = state_angles(r, v)
    h = rn - R.re
    rho, sound, p = atm.state(h)
    in_atm = (rho > 0.0) & has                                  # 86 km 以上气动关闭, Ma 记 0
    ma = np.where(in_atm, vr / np.where(in_atm, sound, 1.0), 0.0)
    b = thrust_direction(r, phi, psi, az, R.lat0, R.lon0)
    c = np.clip(np.sum(b * vh, axis=-1), -1.0, 1.0)
    alp = np.where(has, np.degrees(np.arccos(c)), 0.0)         # 式 (4-12)
    q = np.where(in_atm, 0.5 * rho * vr * vr, 0.0)             # 式 (4-9)
    cx, cy = aero.eval(ma, alp)
    drag = q * R.sref * cx
    sal = np.sqrt(np.maximum(1.0 - c * c, 0.0))
    side = (sal > 1e-12) & has
    nhat = np.where(side[..., None], (b - c[..., None] * vh) / np.maximum(sal, 1e-300)[..., None], 0.0)
    A = q[..., None] * R.sref * (-cx[..., None] * vh + cy[..., None] * nhat)      # 式 (4-10)
    p1 = R.s1_psl + (R.s1_pvac - R.s1_psl) * (1.0 - p / R.p0)
    P = np.where(eng == 1, eta * p1, np.where(eng == 2, eta * R.s2_pvac, 0.0))
    dm = np.where(eng == 1, eta * R.s1_mdot, np.where(eng == 2, eta * R.s2_mdot, 0.0))
    W = (P[..., None] * b + A) / m[..., None]                   # 式 (4-16)
    yb = np.where(side[..., None], (vh - c[..., None] * b) / np.maximum(sal, 1e-300)[..., None], 0.0)
    sp = slip_normal(b, r, az, R.lat0, R.lon0)
    lon, lat = geo.subpoint(r, t, R.omega)
    r0 = geo.initial_state(R.lat0, R.lon0, R.re, R.omega)[0]
    return {
        "T[s]": t, "XI[m]": r[..., 0], "YI[m]": r[..., 1], "ZI[m]": r[..., 2],
        "VXI[m/s]": v[..., 0], "VYI[m/s]": v[..., 1], "VZI[m/s]": v[..., 2],
        "Altitude[m]": h, "L[deg]": lon, "B[deg]": lat, "Downrange[km]": geo.downrange(r, r0, R.re) / 1e3,
        "VI[m/s]": vn, "THEfg[deg]": gamma, "INC[deg]": inc,
        "PHI[deg]": phi, "PSI[deg]": psi,
        "ALP[deg]": alp, "BET[deg]": np.where(has, np.degrees(np.arcsin(np.clip(np.sum(vh * sp, axis=-1), -1.0, 1.0))), 0.0),
        "Ma": ma, "Q[kPa]": q / 1e3, "P[kN]": P / 1e3, "Drag[kN]": drag / 1e3,
        "M[kg]": m, "DM[kg/s]": dm,
        "NX[g]": np.sum(W * b, axis=-1) / R.g0,
        "NY[g]": np.sum(W * yb, axis=-1) / R.g0,
        "NZ[g]": np.sum(W * np.cross(b, yb), axis=-1) / R.g0,
    }


def event_table(res, sim):
    """表 3-5 的行 (按时刻升序; M 为事件抛离前的质量, dM 为抛离量, 无抛离记 0)."""
    rows = []
    for k, e in enumerate(sorted(res.events, key=lambda d: d["t"])):
        x, y, z, vx, vy, vz, m = e["y"]
        rn, vn, gamma, inc = state_angles(np.array([x, y, z]), np.array([vx, vy, vz]))
        rows.append([k + 1, e["name"], e["t"], float(rn) - sim.R.re, float(vn), float(gamma), m, e["dm"]])
    return rows


def orbit_row(sim, t, y):
    """表 3-4 的行: 终端时刻轨道根数."""
    x, yy, z, vx, vy, vz, m = y
    el = geo.orbit_elements(np.array([x, yy, z]), np.array([vx, vy, vz]), sim.R.mu, sim.R.re)
    return [t, el["a"] / 1e3, el["e"], el["inc"], el["raan"], el["argp"], el["ta"], el["hp"] / 1e3, el["ha"] / 1e3, el["period"]]


def row_number_format():
    """各列输出位数 (沿用参考表的位数)."""
    four = ["XI[m]", "YI[m]", "ZI[m]", "VXI[m/s]", "VYI[m/s]", "VZI[m/s]", "L[deg]", "B[deg]", "VI[m/s]", "THEfg[deg]",
            "INC[deg]", "PHI[deg]", "ALP[deg]", "BET[deg]", "Ma", "Q[kPa]", "P[kN]", "Drag[kN]", "NX[g]", "NY[g]", "NZ[g]"]
    fmt = {k: "{:.4f}" for k in four}
    fmt.update({k: "{:.2f}" for k in ("T[s]", "Altitude[m]", "M[kg]", "DM[kg/s]")})
    fmt["PHI[deg]"] = fmt["PSI[deg]"] = "{:.6f}"          # 程序角给 6 位, 与程序表一致 (参考表 PHI 4 位、PSI 整列为 0)
    fmt["Downrange[km]"] = "{:.3f}"
    return fmt
