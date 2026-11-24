"""回放基准飞行程序, 与数据包参考弹道逐事件 / 逐时刻对比 (闭环动力学对数).

用法: python -I replay.py <数据包目录>
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import model as M  # noqa: E402
import sim  # noqa: E402

REF_EVENTS = {"一级关机": 158.74, "级间分离": 162.74, "抛整流罩": 165.09, "二级一次点火": 168.74,
              "二级一次关机": 334.93, "二级二次点火": 687.06, "入轨(二级燃尽)": 720.24}
REF_FINAL = dict(alt=499827.19, vi=7613.0856, gamma=-0.0533, inc=55.0002, m=15214.70)
REF_PEAKS = dict(qmax=35.5337, nx1=4.0, nx2=6.8362, alp_tr=0.5546, alp_max=2.9813, ny=0.0132)


def main(pkg):
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    prog = M.read_program(os.path.join(pkg, "baseline_pitch_program.csv"))
    tn, phi, psi, thr = prog[:, 0], prog[:, 1], prog[:, 2], prog[:, 3]
    print("program nodes:", len(tn), " t0..tN:", tn[0], tn[-1])
    thr_idx = np.where(np.abs(thr - 1.0) > 1e-9)[0]
    print("throttle<1 nodes: n =", len(thr_idx), " first t =", tn[thr_idx[0]] if len(thr_idx) else None,
          " min thr =", thr.min())
    for tb1, tcoast in [(166.19, 352.13), (166.2, 352.1)]:
        for cloop in (False, True):
            for dt in (0.1, 0.25):
                t0 = time.perf_counter()
                tr = sim.fly(aero, 8214.70, 42.94, tn, phi, psi, None if cloop else thr, tb1=tb1, tcoast=tcoast,
                             closed_loop_g=cloop, dt=dt, record=True)
                el = time.perf_counter() - t0
                s = sim.summary(tr)
                ev = {e["name"]: e["t"] for e in tr.events}
                print(f"\n== tb1={tb1} tcoast={tcoast} closed_loop={cloop} dt={dt}  ({el:.2f}s, ok={tr.ok}) ==")
                for k, tv in REF_EVENTS.items():
                    print(f"   {k:10s} ref={tv:8.2f}  sim={ev.get(k, float('nan')):9.3f}  d={ev.get(k, float('nan'))-tv:+.3f}")
                print(f"   终端: alt={s['alt']:.1f} (ref {REF_FINAL['alt']})  VI={s['vi']:.3f} (ref {REF_FINAL['vi']})  "
                      f"gam={s['gamma']:.4f} (ref {REF_FINAL['gamma']})  inc={s['inc']:.4f} (ref {REF_FINAL['inc']})  "
                      f"m={tr.yf[6]:.2f} (ref {REF_FINAL['m']})")
                print(f"   峰值: Q={s['qmax']:.3f} (ref {REF_PEAKS['qmax']})  nx1={s['nx1']:.3f}  nx2={s['nx2']:.3f} "
                      f"(ref {REF_PEAKS['nx2']})  alp_tr={s['alp_tr']:.3f} (ref {REF_PEAKS['alp_tr']})  alp_max={s['alp_max']:.3f} "
                      f"(ref {REF_PEAKS['alp_max']})  ny={s['ny']:.4f}  alp_rate={s['alp_rate']:.3f} deg/s")

    # 逐时刻位置/速度对比 (闭环, dt=0.1)
    import csv
    tr = sim.fly(aero, 8214.70, 42.94, tn, phi, psi, thr, tb1=166.19, tcoast=352.13, closed_loop_g=False, dt=0.1)
    rows = list(csv.DictReader(open(os.path.join(pkg, "ref_trajectory.csv"), encoding="utf-8")))
    rt = np.array([float(r["T[s]"]) for r in rows])
    rref = np.array([[float(r["XI[m]"]), float(r["YI[m]"]), float(r["ZI[m]"])] for r in rows])
    vref = np.array([[float(r["VXI[m/s]"]), float(r["VYI[m/s]"]), float(r["VZI[m/s]"])] for r in rows])
    st = np.array(tr.t)
    sr = np.array([y[0:3] for y in tr.y])
    sv = np.array([y[3:6] for y in tr.y])
    r_i = np.array([np.interp(rt, st, sr[:, k]) for k in range(3)]).T
    v_i = np.array([np.interp(rt, st, sv[:, k]) for k in range(3)]).T
    dp = np.linalg.norm(r_i - rref, axis=1)
    dv = np.linalg.norm(v_i - vref, axis=1)
    print("\n--- 逐时刻偏差 (开环回放 Thr 表, dt=0.1) ---")
    for tt in (10, 50, 100, 150, 158.74, 200, 300, 334.93, 500, 687, 720.2):
        i = np.argmin(np.abs(rt - tt))
        print(f"   t={rt[i]:7.2f}  |dr|={dp[i]:10.1f} m   |dv|={dv[i]:8.3f} m/s")
    print(f"   max |dr|={dp.max():.1f} m, max |dv|={dv.max():.3f} m/s")


if __name__ == "__main__":
    main(sys.argv[1])
