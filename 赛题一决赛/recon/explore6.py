"""稳健摸底: 内层最小二乘配平 (固定载荷), 外层对载荷区间搜索 -> 给定滑行时长的最大载荷.

用法: python -I -u explore6.py <数据包目录> <起点: baseline|x.npy> <tc1,tc2,...> [起始载荷kg]
"""
import os
import sys

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fastsim  # noqa: E402
import model as M  # noqa: E402
import opt_recon as O  # noqa: E402

HT, VC = O.HT, O.VC
# 过程约束内缩裕度 (避免贴边)
LIM = dict(q=39.90, a_tr=2.95, a_max=7.90, rate=4.90)


def residuals(pb, x):
    o = pb.run(x)
    if not o["ok"]:
        return np.full(8, 50.0)
    m = o["met"]
    return np.array([(o["alt"] - HT) / 300.0, (o["vi"] - VC) / 0.3, o["gam"] / 0.003, (o["inc"] - 55.0) / 0.003,
                     max(0.0, m["qmax"] - LIM["q"]) / 0.05, max(0.0, m["alp_tr"] - LIM["a_tr"]) / 0.03,
                     max(0.0, m["alp_max"] - LIM["a_max"]) / 0.03, max(0.0, m["alp_rate"] - LIM["rate"]) / 0.05])


def feasible(x, pb, slack=0.0):
    o = pb.run(x)
    m = o["met"]
    return (o["ok"] and abs(o["alt"] - HT) < 60.0 and abs(o["vi"] - VC) < 0.06 and abs(o["gam"]) < 6e-4
            and abs(o["inc"] - 55.0) < 6e-4 and m["qmax"] <= 40.0 - slack and m["alp_tr"] <= 3.0 - slack
            and m["alp_max"] <= 8.0 - slack and m["alp_rate"] <= 5.0 - slack and m["nx1"] <= 4.0 + 2e-3 and m["nx2"] <= 12.0)


def trim(pb, x0, mpl, tc=None, max_nfev=2500, reg=3e-3):
    """固定载荷 mpl (及可选 tc), 最小二乘配平终端+过程约束."""
    free = [1, 2] + ([] if tc is not None else [3]) + list(range(4, len(x0)))
    idx = np.array(free)
    z_prev = np.array(x0, float)[idx]
    scale = np.concatenate([[1.0, 1.0, 1.0, 60.0], np.full(len(x0) - 4, 3.0)])[idx]
    x_full = np.array(x0, float)
    x_full[0] = mpl
    if tc is not None:
        x_full[3] = tc
    lo = np.concatenate([[0.0, 25.0, 20.0, 10.0], np.full(len(x0) - 4, -12.0)])[idx]
    hi = np.concatenate([[0.0, 65.0, 199.3, 3300.0], np.full(len(x0) - 4, 92.0)])[idx]

    def expand(z):
        x = x_full.copy()
        x[idx] = z
        return x

    def fun(z):
        return np.concatenate([residuals(pb, expand(z)), reg * (z - z_prev) / scale])

    z0 = np.clip(z_prev, lo + 1e-6, hi - 1e-6)
    r = least_squares(fun, z0, bounds=(lo, hi), method="trf", diff_step=1e-5, xtol=1e-12, ftol=1e-12, gtol=1e-12,
                      max_nfev=max_nfev)
    x = expand(r.x)
    x[0] = mpl
    if tc is not None:
        x[3] = tc
    return x, r


def show(tag, x, pb):
    o = pb.run(x)
    seco = [e for e in o["res"]["ev"] if e[0] == "二级一次关机"][0]
    alt1 = fastsim._SQ(sum(c * c for c in seco[2][:3])) - M.RE
    v1 = fastsim._SQ(sum(c * c for c in seco[2][3:6]))
    m = o["met"]
    print(f"{tag} tc={x[3]:7.1f} mpl={x[0]:7.1f} tb1={x[2]:6.2f} A0={x[1]:.3f} tf={o['tf']:7.1f} feas={feasible(x, pb)} "
          f"dAlt={o['alt']-HT:+7.1f} dV={o['vi']-VC:+7.3f} gam={o['gam']:+.5f} dInc={o['inc']-55:+.5f} q={m['qmax']:.2f} "
          f"aTr={m['alp_tr']:.2f} aMax={m['alp_max']:.2f} rate={m['alp_rate']:.2f} nx1={m['nx1']:.3f} "
          f"SECO1 alt={alt1/1000:6.1f} v={v1:7.1f}", flush=True)
    return o


def max_payload(pb, x_feas, tc, step=150.0, tol=12.0, tag=""):
    """x_feas: 当前可行解; 区间搜索 + 二分."""
    lo = float(x_feas[0])
    x_lo = x_feas.copy()
    hi = None
    while True:
        m_try = lo + step
        x_try, r = trim(pb, x_lo, m_try, tc=tc)
        show(f"   try{tag}", x_try, pb)
        if feasible(x_try, pb):
            lo, x_lo = m_try, x_try
        else:
            hi, x_hi = m_try, x_try
            break
    while hi - lo > tol:
        m_try = 0.5 * (lo + hi)
        x_try, r = trim(pb, x_lo, m_try, tc=tc)
        show(f"   bis{tag}", x_try, pb)
        if feasible(x_try, pb):
            lo, x_lo = m_try, x_try
        else:
            hi = m_try
    return x_lo, hi


def main(pkg, start, tcs, mpl0=None):
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    fs = fastsim.FastSim(aero.ma, aero.al, aero.cx, aero.cy)
    pb = O.Problem(fs, "A", 0.5)
    if start == "baseline":
        x = O.baseline_x(fs, pkg, "A")[0]
    else:
        x = np.load(start)
    for tc in [float(v) for v in tcs.split(",")]:
        m0 = mpl0 if mpl0 is not None else x[0]
        x, r = trim(pb, x, m0, tc=tc)
        show(f"[trim @{m0:.0f}]", x, pb)
        if not feasible(x, pb):
            # 载荷往回退直到可行
            for _ in range(6):
                m0 -= 150.0
                x, r = trim(pb, x, m0, tc=tc)
                show(f"   [trim back @{m0:.0f}]", x, pb)
                if feasible(x, pb):
                    break
        if feasible(x, pb):
            xf, hi = max_payload(pb, x, tc, tag=f" tc={tc:.0f}")
            show(f"[MAX tc={tc:.0f}]", xf, pb)
            print(f"   >>> tc={tc:.1f}: 最大载荷 ≈ {xf[0]:.0f} kg (可行) ~ {hi:.0f} kg (不可行)", flush=True)
            np.save(f"/tmp/famou_cup/z_tc{int(round(tc))}.npy", xf)
            x = xf
        else:
            print(f"   >>> tc={tc:.1f}: 未得到可行解", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else None)
