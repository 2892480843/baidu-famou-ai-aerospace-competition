"""用 numpy 版 sim.py (细步长) 独立复核一个摸底解 x.npy.

用法: python -I xcheck.py <数据包目录> <x.npy> [dt]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fastsim  # noqa: E402
import model as M  # noqa: E402
import opt_recon as O  # noqa: E402
import sim  # noqa: E402


def main(pkg, xfile, dt=0.1):
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    x = np.load(xfile)
    mpl, az, tb1, tc = float(x[0]), float(x[1]), float(x[2]), float(x[3])
    phis = [90.0] + [float(v) for v in x[4:]] + [float(x[-1])]
    tn = O.node_times(tb1, tc, "A")
    tr = sim.fly(aero, mpl, az, np.array(tn), np.array(phis), None, None, tb1=tb1, tcoast=tc, closed_loop_g=True,
                 dt=dt, record=True)
    s = sim.summary(tr)
    r, v = np.array(tr.yf[0:3]), np.array(tr.yf[3:6])
    el = M.orbit_elements(r, v)
    print(f"numpy dt={dt}: ok={tr.ok} mpl={x[0]:.1f} A0={az:.4f} tb1={tb1:.2f} tcoast={tc:.1f} tf={tr.tf:.2f}")
    print(f"   终端: alt={s['alt']:.1f} m  V={s['vi']:.3f} m/s  gamma={s['gamma']:.5f} deg  inc={s['inc']:.5f} deg")
    print(f"   根数: a={el['a']/1000:.3f} km e={el['e']:.6f} hp={el['hp']/1000:.2f} ha={el['ha']/1000:.2f} km period={el['period']:.2f} s")
    print("   峰值:", {k: round(float(v_), 4) for k, v_ in tr.met.items()})
    t = np.array(tr.t)
    al = np.array([a[5] for a in tr.aux])
    d = np.diff(t)
    ok = d > 1e-9
    rate = np.abs(np.diff(al)[ok] / d[ok])
    print(f"   ALP: max={al.max():.4f} @t={t[al.argmax()]:.1f}   |dALP/dt| (严格递增时刻逐差, <=0.5 s) max={rate.max():.3f} deg/s")
    for e in tr.events:
        rn = np.linalg.norm(e["y"][0:3])
        print(f"      {e['name']:10s} t={e['t']:8.2f} alt={rn - M.RE:9.0f} v={np.linalg.norm(e['y'][3:6]):8.2f} m={e['y'][6]:9.1f}")
    print("   PHI 节点:", [(round(float(a), 1), round(float(b), 2)) for a, b in zip(tn[:-1], phis[:-1])])
    # 理想速度与损失粗算
    m0 = M.S1_M + M.S2_M + M.FAIRING + mpl
    print(f"   理想 Δv 粗算: 一级 ≈ {3150*np.log(m0/(125000+mpl)):.0f} m/s (ve≈3150), 二级 = {3226.4*np.log((70000+mpl)/(7000+mpl)):.0f} m/s")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 0.1)
