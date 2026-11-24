"""fastsim 自检: 与 numpy 版 sim.fly 在基准回放上对比, 并计时.

用法: python -I check_fast.py <数据包目录>
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fastsim  # noqa: E402
import model as M  # noqa: E402
import sim  # noqa: E402


def main(pkg):
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    fs = fastsim.FastSim(aero.ma, aero.al, aero.cx, aero.cy)
    prog = M.read_program(os.path.join(pkg, "baseline_pitch_program.csv"))
    tn, phi, psi, thr = prog[:, 0], prog[:, 1], prog[:, 2], prog[:, 3]
    tb1, tcoast = 166.19, 352.13
    for dt in (0.1, 0.25, 0.5, 1.0):
        t0 = time.perf_counter()
        res = fs.fly(8214.70, 42.94, tn, phi, tb1, tcoast, dt=dt)
        el = time.perf_counter() - t0
        alt, vi, gam, inc = fastsim.endpoint(res)
        print(f"fast dt={dt:4.2f} ok={res['ok']} {el:6.3f}s  alt={alt:10.1f} VI={vi:9.3f} gam={gam:8.4f} inc={inc:8.4f} "
              f"tf={res['tf']:8.3f} q={res['met']['qmax']:.3f} nx1={res['met']['nx1']:.3f} nx2={res['met']['nx2']:.3f} "
              f"alp_tr={res['met']['alp_tr']:.3f} alp={res['met']['alp_max']:.3f} ny={res['met']['ny']:.4f}")
    print("numpy 参考 (dt=0.25): alt=499862.9 VI=7613.046 gam=-0.0523 inc=54.9999 tf=720.234")
    t0 = time.perf_counter()
    tr = sim.fly(aero, 8214.70, 42.94, tn, phi, psi, None, tb1=tb1, tcoast=tcoast, closed_loop_g=True, dt=0.25)
    print(f"numpy dt=0.25: {time.perf_counter()-t0:.3f}s", {k: round(float(v), 4) for k, v in sim.summary(tr).items()})

    # 大气表自检: 赛题给出的密度校核点
    print("\n--- US76 密度自检 (应与 1.225/0.3639/0.0880/0.01323/1.428e-3/6.42e-5 偏差<1%) ---")
    for h, ref in [(0, 1.225), (11000, 0.3639), (20000, 0.0880), (32000, 0.01323), (47000, 1.428e-3), (71000, 6.42e-5)]:
        rho, a_s, p = M.atmos(h)
        print(f"   h={h/1000:5.1f} km rho={rho:.5e} (ref {ref:.5e}, dev {100*(rho/ref-1):+.2f}%)  a={a_s:.2f} p={p:.3f}")
    rho, a_s, p = M.atmos(86000)
    print(f"   86 km: rho={rho:.4e} p={p:.4f} Pa  a={a_s:.2f}")
    rho, a_s, p = M.atmos(50000)
    print(f"   50 km: rho={rho:.4e} p={p:.3f}  (US76 标准值 rho=1.0269e-3, p=79.77)")
    rho, a_s, p = M.atmos(90000)
    print(f"   90 km: rho={rho:.4e} p={p:.5f} (外推, 仅供推力修正)")


if __name__ == "__main__":
    main(sys.argv[1])
