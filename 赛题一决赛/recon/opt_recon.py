"""载荷能力摸底优化 (recon): SLSQP, <=12 俯仰节点, 限过载闭环节流.

用法: python -I opt_recon.py <数据包目录> [方案名]
"""
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fastsim  # noqa: E402
import model as M  # noqa: E402

TB_TOT = M.S2_MP / M.S2_MDOT          # 199.37 s 二级满推力总燃烧时间
T_IGN = 168.74                        # 二级一次点火 (一级闭环节流下近似恒定)
HT, VC, INC_T = 500e3, 7612.6, 55.0


def node_times(tb1, tc, scheme="A"):
    tb2 = TB_TOT - tb1
    if scheme == "A":
        return [0.0, 10.0, 30.0, 60.0, 110.0, T_IGN, T_IGN + tb1, T_IGN + tb1 + 0.5 * tc, T_IGN + tb1 + tc,
                T_IGN + tb1 + tc + 0.5 * tb2, T_IGN + tb1 + tc + tb2, 1e9]
    if scheme == "B":     # 二次燃烧段多一个节点
        return [0.0, 10.0, 30.0, 60.0, 110.0, T_IGN, T_IGN + tb1, T_IGN + tb1 + 0.5 * tc, T_IGN + tb1 + tc,
                T_IGN + tb1 + tc + 0.25 * tb2, T_IGN + tb1 + tc + tb2, 1e9]
    if scheme == "C":     # 大气段更细
        return [0.0, 8.0, 18.0, 35.0, 60.0, 100.0, T_IGN, T_IGN + tb1, T_IGN + tb1 + 0.5 * tc, T_IGN + tb1 + tc,
                T_IGN + tb1 + tc + tb2, 1e9]
    if scheme == "D":     # 滑行段 3 节点 (近拱点跟踪更准)
        return [0.0, 10.0, 30.0, 65.0, T_IGN, T_IGN + tb1, T_IGN + tb1 + 0.33 * tc, T_IGN + tb1 + 0.66 * tc,
                T_IGN + tb1 + tc, T_IGN + tb1 + tc + 0.5 * tb2, T_IGN + tb1 + tc + tb2, 1e9]
    raise ValueError(scheme)


class Problem:
    def __init__(self, fs, scheme="A", dt=0.25, htarget=HT, vtarget=VC):
        self.fs, self.scheme, self.dt = fs, scheme, dt
        self.htarget, self.vtarget = htarget, vtarget
        self.cache = {}
        self.n_eval = 0

    def unpack(self, x):
        mpl, az, tb1, tc = x[0], x[1], x[2], x[3]
        rest = [float(v) for v in x[4:]]
        phis = [90.0] + rest + [rest[-1]]        # 末尾哨兵节点保持终值
        return mpl, az, tb1, tc, phis

    def run(self, x):
        key = tuple(np.round(np.asarray(x, float), 9))
        if key in self.cache:
            return self.cache[key]
        mpl, az, tb1, tc, phis = self.unpack(x)
        tn = node_times(tb1, tc, self.scheme)
        try:
            res = self.fs.fly(mpl, az, tn, phis, tb1, tc, dt=self.dt)
        except Exception as e:  # noqa: BLE001
            res = dict(ok=False, r=[M.RE, 0, 0], v=[0, 0, 0], mpl=mpl, met=dict(qmax=1e3, alp_tr=99, alp_max=99, nx1=99, nx2=99, ny=99, alp_rate=99))
        self.n_eval += 1
        names = [e[0] for e in res["ev"]]
        if (not res["ok"] or len(names) < 8 or not names[-1].startswith("入轨")
                or names.count("二级二次点火") != 1 or names.count("抛整流罩") != 1):
            res["ok"] = False
        if res["ok"]:
            alt, vi, gam, inc = fastsim.endpoint(res)
        else:
            s = res
            alt = fastsim._SQ(sum(c * c for c in s["r"])) - M.RE
            vi = fastsim._SQ(sum(c * c for c in s["v"]))
            gam, inc = 0.0, 0.0
            if alt < 86000.0:
                vi -= 3000.0
        out = dict(ok=res["ok"], mpl=mpl, alt=alt, vi=vi, gam=gam, inc=inc, met=res["met"], tf=res["tf"], res=res)
        self.cache[key] = out
        return out

    def f(self, x):
        o = self.run(x)
        if not o["ok"]:
            return 1e3 - o["mpl"] / 1000.0
        return -o["mpl"] / 1000.0

    def eq(self, x):
        o = self.run(x)
        if not o["ok"]:
            return np.array([1e3, 1e3, 1e3, 1e3])
        return np.array([(o["alt"] - self.htarget) / 1e3, (o["vi"] - self.vtarget) / 10.0, o["gam"], o["inc"] - INC_T])

    def ineq(self, x):
        o = self.run(x)
        if not o["ok"]:
            return np.full(7, -1e3)
        m = o["met"]
        return np.array([(40.0 - m["qmax"]) / 5.0, (3.0 - m["alp_tr"]), (8.0 - m["alp_max"]) / 2.0,
                         (4.0 - m["nx1"]) * 10.0, (12.0 - m["nx2"]) / 2.0, 2.0 - m["ny"],
                         (5.0 - m["alp_rate"]) / 2.0])


def grad(fun, x, steps):
    n = len(x)
    g = np.zeros((n, len(fun(x)))) if np.ndim(fun(x)) else np.zeros(n)
    f0 = np.atleast_1d(fun(x))
    G = np.zeros((len(f0), n))
    for i in range(n):
        xp = np.array(x, float)
        xm = np.array(x, float)
        xp[i] += steps[i]
        xm[i] -= steps[i]
        G[:, i] = (np.atleast_1d(fun(xp)) - np.atleast_1d(fun(xm))) / (2 * steps[i])
    return G


def baseline_x(fs, pkg, scheme="A"):
    prog = M.read_program(os.path.join(pkg, "baseline_pitch_program.csv"))
    tn0, phi0 = prog[:, 0], prog[:, 1]
    tb1, tc = 166.19, 352.13
    tn = node_times(tb1, tc, scheme)
    phis = np.interp(np.array(tn[:-1]), tn0, phi0)
    # 末节点取基准终端前 5 s 的值附近 (t=1e9 处 np.interp 取末值)
    return np.concatenate([[8214.7, 42.94, tb1, tc], phis[1:]]), tn


def solve(fs, pkg, scheme="A", x0=None, dt=0.25, htarget=HT, vtarget=VC, maxiter=120, verbose=True):
    pb = Problem(fs, scheme, dt, htarget, vtarget)
    if x0 is None:
        x0, tn = baseline_x(fs, pkg, scheme)
    n = len(x0)
    lo = np.concatenate([[3000.0, 25.0, 40.0, 15.0], np.full(n - 4, -12.0)])
    hi = np.concatenate([[16000.0, 65.0, 195.0, 900.0], np.full(n - 4, 92.0)])
    steps = np.concatenate([[2.0, 0.01, 0.02, 0.05], np.full(n - 4, 0.01)])
    o = pb.run(x0)
    if verbose:
        print(f"初值: ok={o['ok']} mpl={o['mpl']:.1f} alt={o['alt']-htarget:+.0f} m dV={o['vi']-vtarget:+.2f} gam={o['gam']:+.3f} "
              f"inc={o['inc']-INC_T:+.3f} met={ {k: round(v, 3) for k, v in o['met'].items()} }")
    cons = [dict(type="eq", fun=pb.eq, jac=lambda x: grad(pb.eq, x, steps)),
            dict(type="ineq", fun=pb.ineq, jac=lambda x: grad(pb.ineq, x, steps))]
    it = {"k": 0}
    t0 = time.perf_counter()

    def cb(xk):
        it["k"] += 1
        if verbose and it["k"] % 10 == 0:
            o = pb.run(xk)
            print(f"  it={it['k']:3d} evals={pb.n_eval:5d} {time.perf_counter()-t0:6.1f}s mpl={o['mpl']:.1f} ok={o['ok']} "
                  f"dAlt={o['alt']-htarget:+7.0f} dV={o['vi']-vtarget:+6.2f} gam={o['gam']:+.3f} dInc={o['inc']-INC_T:+.3f} "
                  f"q={o['met']['qmax']:.2f} aTr={o['met']['alp_tr']:.2f} aMax={o['met']['alp_max']:.2f} nx2={o['met']['nx2']:.2f}")

    r = minimize(pb.f, x0, jac=lambda x: grad(pb.f, x, steps)[0], bounds=list(zip(lo, hi)), constraints=cons,
                 method="SLSQP", options=dict(maxiter=maxiter, ftol=1e-9), callback=cb)
    o = pb.run(r.x)
    if verbose:
        print(f"SLSQP: success={r.success} msg={r.message} nit={r.nit} evals={pb.n_eval} {time.perf_counter()-t0:.1f}s")
    return r.x, o, pb


def report(x, o, pb, label=""):
    tn = node_times(x[2], x[3], pb.scheme)
    print(f"\n[{label}] mpl={x[0]:.2f} kg  A0={x[1]:.4f}  tb1={x[2]:.3f}  tcoast={x[3]:.3f}  tf={o['tf']:.2f}")
    print(f"   终端: alt={o['alt']:.1f} m  VI={o['vi']:.3f}  gam={o['gam']:.4f}  inc={o['inc']:.4f}")
    print(f"   峰值: { {k: round(v, 4) for k, v in o['met'].items()} }")
    print("   节点 (t, PHI):", [(round(t, 1), round(p, 3)) for t, p in zip(tn[:-1], [90.0] + list(x[4:]))])
    for e in o["res"]["ev"]:
        print(f"      {e[0]:8s} t={e[1]:8.2f} alt={fastsim._SQ(sum(c*c for c in e[2][:3]))-M.RE:9.0f} v={fastsim._SQ(sum(c*c for c in e[2][3:6])):8.2f}")


if __name__ == "__main__":
    pkg = sys.argv[1]
    scheme = sys.argv[2] if len(sys.argv) > 2 else "A"
    aero = M.Aero(os.path.join(pkg, "aero_table.csv"))
    fs = fastsim.FastSim(aero.ma, aero.al, aero.cx, aero.cy)
    x, o, pb = solve(fs, pkg, scheme=scheme)
    report(x, o, pb, f"scheme {scheme}")
    np.save(f"/tmp/famou_cup/x_{scheme}.npy", x)
