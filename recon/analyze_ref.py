"""逐列复核基准弹道: 只用 ref_trajectory 的 r,v (及 PHI/PSI/P/Thr) 按官方公式重算导出量.

用法: python -I analyze_ref.py <数据包目录>
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M  # noqa: E402


def main(pkg):
    import csv
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    with open(os.path.join(pkg, "ref_trajectory.csv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    cols = list(rows[0].keys())
    d = {c: np.array([float(r[c]) for r in rows]) for c in cols}
    n = len(rows)
    f0, n0, e0 = M.launch_geometry()
    print("rows:", n, " dt(unique):", np.unique(np.round(np.diff(d["T[s]"]), 4))[:8])

    rec = {k: np.zeros(n) for k in ("alt", "vi", "gamma", "inc", "q", "ma", "alp", "bet", "nx", "ny", "nz",
                                     "drag", "p", "dm", "L", "B", "down")}
    for i in range(n):
        r = np.array([d["XI[m]"][i], d["YI[m]"][i], d["ZI[m]"][i]])
        v = np.array([d["VXI[m/s]"][i], d["VYI[m/s]"][i], d["VZI[m/s]"][i]])
        t = d["T[s]"][i]
        m = d["M[kg]"][i]
        rn, vn = np.linalg.norm(r), np.linalg.norm(v)
        rec["alt"][i] = rn - M.RE
        rec["vi"][i] = vn
        rec["gamma"][i] = np.degrees(np.arcsin(np.dot(r, v) / (rn * vn)))
        h = np.cross(r, v)
        rec["inc"][i] = np.degrees(np.arccos(h[2] / np.linalg.norm(h)))
        rho, a_snd, p = M.atmos(rn - M.RE)
        vrel = v - np.cross(M.OMEGA, r)
        vr = np.linalg.norm(vrel)
        vrel_hat = vrel / vr if vr > 0 else vrel
        rec["q"][i] = 0.5 * rho * vr * vr / 1000.0
        rec["ma"][i] = vr / a_snd if rho > 0 else 0.0
        # 推力方向: 用 PHI/PSI 反推需要 A0 —— 用 r=0 行的朝向无法定 A0, 由 RAAN/倾角反解:
        # 轨道面法向 h 与发射点 r0 的夹角决定方位角. 先用基准 A0=42.94.
        ea0 = M.aim_vector(42.94)
        b = M.thrust_dir(d["PHI[deg]"][i], d["PSI[deg]"][i], r, ea0)
        rec["alp"][i] = np.degrees(np.arccos(np.clip(np.dot(b, vrel_hat), -1, 1)))
        f = r / rn
        sp = M.unit(np.cross(b, f))
        rec["bet"][i] = np.degrees(np.arcsin(np.clip(np.dot(vrel_hat, sp), -1, 1)))
        cx, cy = aero(rec["ma"][i], rec["alp"][i]) if rho > 0 else (0.0, 0.0)
        rec["drag"][i] = rec["q"][i] * 1000.0 * M.SREF * cx / 1000.0
        nhat = M.unit(b - np.dot(b, vrel_hat) * vrel_hat)
        A = rec["q"][i] * 1000.0 * M.SREF * (-cx * vrel_hat + cy * nhat)
        P = d["P[kN]"][i] * 1000.0
        W = (P * b + A) / m
        # 箭体系: x=b, y=垂直于 b 且指向速度一侧(速度-推力平面内), z=x×y
        yb = M.unit(vrel_hat - np.dot(vrel_hat, b) * b) if vr > 0 else M.unit(np.cross(np.cross(b, f), b))
        zb = np.cross(b, yb)
        rec["nx"][i], rec["ny"][i], rec["nz"][i] = np.dot(W, b) / M.G0, np.dot(W, yb) / M.G0, np.dot(W, zb) / M.G0
        rec["p"][i] = p
        rec["L"][i], rec["B"][i] = M.subpoint(r, t)
        rec["down"][i] = M.RE * np.arccos(np.dot(r, f0 * M.RE) / (rn * M.RE)) / 1000.0

    t_all = d["T[s]"]

    def cmp(name, key, col, unit="", mask=None):
        """mask: 只统计这些行 (退化点单独说明). 相对误差只在参考值 > 1e-3 的行上统计."""
        diff = rec[key] - d[col]
        sel = np.ones(n, bool) if mask is None else mask
        ad = np.abs(diff)
        big = sel & (np.abs(d[col]) > 1e-3)
        i = np.argmax(np.where(sel, ad, -1.0))
        print(f"{name:10s} max|diff|={ad[sel].max():12.5g} {unit:6s} @t={t_all[i]:.1f}"
              + (f"  max rel(|ref|>1e-3)={np.max(ad[big] / np.abs(d[col][big])):9.3g}" if big.any() else ""))

    print("\n--- 重算量 vs 参考列 ---")
    cmp("Altitude", "alt", "Altitude[m]", "m")
    cmp("VI", "vi", "VI[m/s]", "m/s")
    cmp("THEfg", "gamma", "THEfg[deg]", "deg")
    cmp("INC", "inc", "INC[deg]", "deg")
    cmp("Q", "q", "Q[kPa]", "kPa")
    cmp("Ma", "ma", "Ma")
    cmp("ALP", "alp", "ALP[deg]", "deg", t_all > 0.0)             # t=0 相对速度≈0, 攻角退化
    cmp("BET", "bet", "BET[deg]", "deg", t_all > 15.0)            # 垂直段 b×f→0, 侧滑角退化
    cmp("Drag", "drag", "Drag[kN]", "kN")
    cmp("NX", "nx", "NX[g]", "g")
    cmp("NY", "ny", "NY[g]", "g")                                 # 符号随箭体 y 轴取向, 看幅值
    cmp("NZ", "nz", "NZ[g]", "g")
    cmp("L", "L", "L[deg]", "deg")
    cmp("B", "B", "B[deg]", "deg")
    cmp("Downrange", "down", "Downrange[km]", "km")

    # 质量收支复核
    mt = d["M[kg]"]
    mdot_int = np.trapezoid(d["DM[kg/s]"], d["T[s]"])
    print("\n--- 质量收支 ---")
    print("M0 =", mt[0], " (457000+8214.70 =", 457000 + 8214.70, ")")
    print("∫dm dt =", mdot_int, " ; 一级 340000 + 二级 63000 = 403000 (梯形积分, 含事件跳变)")

    # DM 与 Thr 的一致性, P 与节流/高度模型的一致性
    print("\n--- 节流反推 (P / P_full(h)) ---")
    eta = np.zeros(n)
    for i in range(n):
        h = rec["alt"][i]
        p = rec["p"][i]
        if d["DM[kg/s]"][i] > 0:
            full = M.S1_PSL + (M.S1_PVAC - M.S1_PSL) * (1 - p / M.P0) if d["DM[kg/s]"][i] > 1000 else M.S2_PVAC
            eta[i] = d["P[kN]"][i] * 1000.0 / full
    burn = eta > 0
    print("eta range:", eta[burn].min(), eta[burn].max())
    print("dm/eta consistency S1:", np.max(np.abs(d["DM[kg/s]"][burn][:1580] / eta[burn][:1580] - M.S1_MDOT)))
    i2 = np.where(d["DM[kg/s]"] < 1000)[0]
    i2 = i2[d["DM[kg/s]"][i2] > 0]
    print("dm/eta consistency S2:", np.max(np.abs(d["DM[kg/s]"][i2] / eta[i2] - M.S2_MDOT)))
    # 节流开始时刻
    th = np.where(np.abs(eta - 1.0) > 1e-6)[0]
    th = th[burn[th]]
    if len(th):
        i0 = th[0]
        print("first throttled sample: t =", d["T[s]"][i0], " eta =", eta[i0])
        for i in th[::40]:
            print(f"   t={d['T[s]'][i]:7.2f} eta={eta[i]:.4f} NX={d['NX[g]'][i]:.3f} M={d['M[kg]'][i]:.1f}")

    # 终端
    r = np.array([d["XI[m]"][-1], d["YI[m]"][-1], d["ZI[m]"][-1]])
    v = np.array([d["VXI[m/s]"][-1], d["VYI[m/s]"][-1], d["VZI[m/s]"][-1]])
    el = M.orbit_elements(r, v)
    print("\n--- 终端轨道根数 (重算) ---")
    print({k: round(float(x), 4) for k, x in el.items()})
    print("V_circ sqrt(mu/r):", np.sqrt(M.MU / (M.RE + 500e3)))

    # 约束峰值
    print("\n--- 过程约束峰值 (按参考列) ---")
    s1 = d["T[s]"] < 158.74
    print("Qmax =", d["Q[kPa]"].max(), "@t=", d["T[s]"][d["Q[kPa]"].argmax()])
    trans = (d["Ma"] >= 0.8) & (d["Ma"] <= 1.4) & (d["Q[kPa]"] > 0)
    print("ALP max transonic =", d["ALP[deg]"][trans].max(), " ALP max overall =", d["ALP[deg]"].max())
    print("NX max stage1 =", d["NX[g]"][s1].max(), " NX max after stage1 =", d["NX[g]"][~s1].max())
    print("NY max =", np.abs(d["NY[g]"]).max(), " NZ max =", np.abs(d["NZ[g]"]).max())
    alp_rate = np.diff(d["ALP[deg]"]) / np.diff(d["T[s]"])
    print("max |dALP/dt| (0.5 s 逐差) =", np.abs(alp_rate).max(), " deg/s @t=", d["T[s]"][np.abs(alp_rate).argmax()])

    np.savez("/tmp/famou_cup/ref_recalc.npz", t=d["T[s]"], alp=rec["alp"], alp_ref=d["ALP[deg]"],
             bet=rec["bet"], bet_ref=d["BET[deg]"], nx=rec["nx"], nx_ref=d["NX[g]"], eta=eta)


if __name__ == "__main__":
    main(sys.argv[1])
