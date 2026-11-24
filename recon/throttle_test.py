"""闭环节流 -> 开环节点表: 弦高效应量化 (NX1 是否超 4 g).

做法: 闭环律 eta(t)=min(1, L*g0*m/P_full(h)) 采样为 K 个线性节点; 开环回放; 统计 NX1.
对照: 闭环限值取 L=4.0 / 3.98 / 3.95 g, 以及"节点值下压"方案 (每节点 eta 乘以 (1-delta)).

用法: python -I throttle_test.py <数据包目录> <x.npy> [闭环限值g]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fastsim  # noqa: E402
import model as M  # noqa: E402
import opt_recon as O  # noqa: E402


def run_case(fs, mpl, az, tn, phis, tb1, tc, glim, K, t_ign, shave=0.0):
    res = fs.fly(mpl, az, tn, phis, tb1, tc, glim1=glim, dt=0.25, record=True)
    a0 = fastsim.endpoint(res)
    meco = [e for e in res["ev"] if e[0] == "一级关机"][0][1]
    ts = np.array([s[0] for s in res["samples"]])
    eta = np.array([s[2][5] for s in res["samples"]])
    s1 = ts <= meco + 1e-9
    idx = np.where(eta[s1] < 1.0 - 1e-9)[0]
    t_s = ts[s1][idx[0]]
    tk = np.linspace(t_s, meco, K)
    ek = np.interp(tk, ts[s1], eta[s1]) * (1.0 - shave)
    table = [(0.0, 1.0), (float(t_s), 1.0)] + [(float(t), float(e)) for t, e in zip(tk, ek)] + [(float(t_ign), 1.0)]
    r2 = fs.fly(mpl, az, tn, phis, tb1, tc, thr=table, dt=0.25, s1_open=True, record=True)
    a2 = fastsim.endpoint(r2)
    meco2 = [e for e in r2["ev"] if e[0] == "一级关机"][0][1]
    nx_s = max(s[2][0] for s in r2["samples"] if s[0] <= meco2 + 1e-9)
    return dict(nx_closed=max(s[2][0] for s in res["samples"] if s[0] <= meco + 1e-9), meco=meco, a0=a0,
                nx_open=nx_s, meco2=meco2, a2=a2, eta_end=float(eta[s1][-1]))


def main(pkg, xfile, glim=4.0):
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    fs = fastsim.FastSim(aero.ma, aero.al, aero.cx, aero.cy)
    x = np.load(xfile)
    mpl, az, tb1, tc = x[0], x[1], x[2], x[3]
    phis = [90.0] + [float(v) for v in x[4:]] + [float(x[-1])]
    tn = O.node_times(tb1, tc, "A")
    for L in (4.0, 3.98, 3.95):
        c = run_case(fs, mpl, az, tn, phis, tb1, tc, L, 4, 168.74)
        print(f"闭环限值 {L:.2f} g: 闭环 NX1max(0.5s)={c['nx_closed']:.4f}  eta_end={c['eta_end']:.4f}  MECO={c['meco']:.3f}")
        for K in (3, 4, 6, 10):
            c = run_case(fs, mpl, az, tn, phis, tb1, tc, L, K, c["meco"] + 10.0)
            print(f"   开环 K={K:2d} 节点: NX1max={c['nx_open']:.4f} (d={c['nx_open']-c['nx_closed']:+.4f})  MECO d={c['meco2']-c['meco']:+.3f}s  "
                  f"终端: dAlt={c['a2'][0]-c['a0'][0]:+8.1f} m  dV={c['a2'][1]-c['a0'][1]:+.3f} m/s  dgam={c['a2'][2]-c['a0'][2]:+.4f}")
        for sh in (0.002, 0.005):
            c = run_case(fs, mpl, az, tn, phis, tb1, tc, L, 6, c["meco"] + 10.0, shave=sh)
            print(f"   开环 K=6, 节点下压 {sh*100:.1f}%: NX1max={c['nx_open']:.4f}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 4.0)
