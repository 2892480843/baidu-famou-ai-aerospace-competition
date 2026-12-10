"""带中间输出的 SLSQP 摸底: 每轮 maxiter 次迭代后打印一次.

用法: python -I -u explore8.py <数据包目录> <起点x.npy> <free|tc数值> [轮数]
"""
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import explore5  # noqa: E402
import fastsim  # noqa: E402
import model as M  # noqa: E402
import opt_recon as O  # noqa: E402


def solve_passes(pb, x0, fix_tc, maxiter, passes):
    free = [0, 1, 2] + ([] if fix_tc is not None else [3]) + list(range(4, len(x0)))
    idx = np.array(free)
    n = len(x0)
    st = np.concatenate([[1.0, 0.005, 0.01, 0.01], np.full(n - 4, 0.005)])[idx]
    lo = np.concatenate([[3000.0, 25.0, 20.0, 10.0], np.full(n - 4, -12.0)])[idx]
    hi = np.concatenate([[17000.0, 65.0, 199.3, 3300.0], np.full(n - 4, 92.0)])[idx]
    x_full = np.array(x0, float)
    if fix_tc is not None:
        x_full[3] = fix_tc

    def expand(z):
        x = x_full.copy()
        x[idx] = z
        return x

    def pack(fun):
        def f(z):
            return fun(expand(z))

        def g(z):
            f0 = np.atleast_1d(fun(expand(z)))
            G = np.zeros((len(f0), len(z)))
            for i in range(len(z)):
                zp, zm = z.copy(), z.copy()
                zp[i] += st[i]
                zm[i] -= st[i]
                G[:, i] = (np.atleast_1d(fun(expand(zp))) - np.atleast_1d(fun(expand(zm)))) / (2 * st[i])
            return G
        return f, g

    F, gF = pack(pb.f)
    E, gE = pack(pb.eq)
    I, gI = pack(pb.ineq)
    r = None
    for k in range(passes):
        r = minimize(F, x_full[idx], jac=lambda z: gF(z)[0], bounds=list(zip(lo, hi)),
                     constraints=[dict(type="eq", fun=E, jac=gE), dict(type="ineq", fun=I, jac=gI)],
                     method="SLSQP", options=dict(maxiter=maxiter, ftol=1e-12))
        x_full = expand(r.x)
        explore5.show(f"   pass{k+1}", x_full, pb.run(x_full), pb, r)
        np.save(f"/tmp/famou_cup/w8_{'free' if fix_tc is None else int(fix_tc)}.npy", x_full)
        if r.success:
            break
    return x_full


def main(pkg, start_file, mode, passes=6):
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    fs = fastsim.FastSim(aero.ma, aero.al, aero.cx, aero.cy)
    pb = O.Problem(fs, "A", 0.5)
    x = np.load(start_file)
    solve_passes(pb, x, None if mode == "free" else float(mode), 80, passes)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 6)
