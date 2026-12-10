"""同伦延续扫描 (修正攻角度量后): 滑行时长 -> 最大载荷.

用法: python -I -u explore5.py <数据包目录> <L|F|T>
  L: 从基准(高抛族)出发, 滑行 352 s -> 短
  F: 从扁平族解出发, 滑行 -> 长 (末尾放开 tcoast)
  T: 容差价值 (tc 固定, 不同终端目标)
"""
import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fastsim  # noqa: E402
import model as M  # noqa: E402
import opt_recon as O  # noqa: E402

TC_L = [352.13, 300.0, 250.0, 200.0, 160.0, 120.0, 80.0, 40.0]
TC_F = [600.0, 750.0, 900.0, 1102.0, 1300.0, 1500.0, 1800.0, 2200.0, 2700.0]


def solve(pb, x0, fix_tc=None, fix_tb1=None, dt=0.5, maxiter=120, passes=3):
    free = [0, 1] + ([] if fix_tb1 is not None else [2]) + ([] if fix_tc is not None else [3]) + list(range(4, len(x0)))
    idx = np.array(free)
    n = len(x0)
    st = np.concatenate([[1.0, 0.005, 0.01, 0.01], np.full(n - 4, 0.005)])[idx]
    lo = np.concatenate([[3000.0, 25.0, 20.0, 10.0], np.full(n - 4, -12.0)])[idx]
    hi = np.concatenate([[17000.0, 65.0, 199.3, 3300.0], np.full(n - 4, 92.0)])[idx]
    x_full = np.array(x0, float)
    if fix_tb1 is not None:
        x_full[2] = fix_tb1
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
                zp = z.copy()
                zp[i] += st[i]
                G[:, i] = (np.atleast_1d(fun(expand(zp))) - f0) / st[i]
            return G
        return f, g

    F, gF = pack(pb.f)
    E, gE = pack(pb.eq)
    I, gI = pack(pb.ineq)
    r = None
    for _ in range(passes):
        r = minimize(F, x_full[idx], jac=lambda z: gF(z)[0], bounds=list(zip(lo, hi)),
                     constraints=[dict(type="eq", fun=E, jac=gE), dict(type="ineq", fun=I, jac=gI)],
                     method="SLSQP", options=dict(maxiter=maxiter, ftol=1e-12))
        x_full = expand(r.x)
        if r.success:
            break
    return x_full, r


def feasible(o, pb):
    m = o["met"]
    return (o["ok"] and abs(o["alt"] - pb.htarget) < 100.0 and abs(o["vi"] - pb.vtarget) < 0.1 and abs(o["gam"]) < 0.002
            and abs(o["inc"] - 55.0) < 0.003 and m["qmax"] <= 40.0 + 1e-6 and m["alp_tr"] <= 3.0 + 1e-6
            and m["alp_max"] <= 8.0 + 1e-6 and m["nx1"] <= 4.0 + 1e-6 and m["nx2"] <= 12.0 and m["ny"] <= 2.0
            and m["alp_rate"] <= 5.0 + 1e-6)


def show(tag, x, o, pb, r):
    seco = [e for e in o["res"]["ev"] if e[0] == "二级一次关机"][0]
    alt1 = fastsim._SQ(sum(c * c for c in seco[2][:3])) - M.RE
    v1 = fastsim._SQ(sum(c * c for c in seco[2][3:6]))
    print(f"{tag} tc={x[3]:7.1f} mpl={x[0]:8.1f} tb1={x[2]:6.2f} A0={x[1]:.3f} tf={o['tf']:7.1f} feas={feasible(o, pb)} "
          f"dAlt={o['alt']-pb.htarget:+6.0f} dV={o['vi']-pb.vtarget:+6.3f} gam={o['gam']:+.4f} dInc={o['inc']-55:+.4f} "
          f"q={o['met']['qmax']:.2f} aTr={o['met']['alp_tr']:.2f} aMax={o['met']['alp_max']:.2f} nx1={o['met']['nx1']:.3f} "
          f"rate={o['met']['alp_rate']:.2f} SECO1: alt={alt1/1000:6.1f} v={v1:7.1f}  nit={r.nit} {r.message}", flush=True)


def main(pkg, branch):
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    fs = fastsim.FastSim(aero.ma, aero.al, aero.cx, aero.cy)
    pb = O.Problem(fs, "A", 0.5)
    rows = []
    if branch == "L":
        xs, tcs = O.baseline_x(fs, pkg, "A")[0], TC_L
    elif branch == "F":
        xs, tcs = np.load("/tmp/famou_cup/x_free.npy"), TC_F
    else:
        tol_main(fs, pb)
        return
    # 起点自身
    tc0 = float(xs[3])
    x, r = solve(pb, xs, fix_tc=tc0)
    o = pb.run(x)
    show("start", x, o, pb, r)
    if feasible(o, pb):
        xs = x
    for tc in tcs:
        best = None
        for cand in (xs, x):
            xx, r = solve(pb, cand, fix_tc=tc)
            oo = pb.run(xx)
            if feasible(oo, pb) and (best is None or xx[0] > best[0][0]):
                best = (xx, oo, r)
        if best is None:
            xx, r = solve(pb, xs, fix_tc=tc)
            show(f"  [{branch}] (不可行)", xx, pb.run(xx), pb, r)
            continue
        x, o, r = best
        show(f"  [{branch}]", x, o, pb, r)
        np.save(f"/tmp/famou_cup/y{branch}_tc{int(round(tc))}.npy", x)
        rows.append((tc, x[0], x[2], o["tf"]))
        xs = x
    np.save(f"/tmp/famou_cup/pareto5_{branch}.npy", np.array(rows))
    if branch == "F":          # 放开 tcoast
        x2, r = solve(pb, x, maxiter=200, passes=3)
        o2 = pb.run(x2)
        show("  [F free]", x2, o2, pb, r)
        np.save("/tmp/famou_cup/yF_free.npy", x2)


def tol_main(fs, pb):
    x0 = np.load("/tmp/famou_cup/x_A.npy")
    vc510 = float(np.sqrt(M.MU / (M.RE + 510e3)))
    for name, ht, vt in [("名义 500 km 圆轨道", 500e3, 7612.6), ("510 km 圆轨道", 510e3, vc510),
                         ("505 km 圆轨道", 505e3, float(np.sqrt(M.MU / (M.RE + 505e3)))),
                         ("容差角点 510 km/7562.6", 510e3, 7562.6)]:
        p = O.Problem(fs, "A", 0.5, ht, vt)
        xs = x0
        for tc in (352.13, 900.0):
            x, r = solve(p, xs, fix_tc=tc)
            o = p.run(x)
            el = M.orbit_elements(np.array(o["res"]["r"]), np.array(o["res"]["v"]))
            show(f"  [T] {name}", x, o, p, r)
            print(f"        e={el['e']:.5f} hp={el['hp']/1000:.1f} ha={el['ha']/1000:.1f}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
