"""诊断 SLSQP 收敛: 从一个保存解出发继续迭代, 逐轮打印. 用法: python scripts/diag_conv.py <数据包> <json> [固定分量逗号表] [轮数]"""
import sys, time, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize


def main():
    ev = evaluate.Evaluator(sys.argv[1])
    try:
        x, _ = evaluate.load_design(sys.argv[2])
        fixed = tuple(sys.argv[3].split(",")) if len(sys.argv) > 3 and sys.argv[3] else ()
        n_it = int(sys.argv[4]) if len(sys.argv) > 4 else 100
        d = ev.run([x], dt=0.5)[0]
        optimize.describe(x, d, "起点")
        prob = optimize.Problem(ev, fixed=fixed)
        f0, eq0, in0 = prob.at(x)
        print("f=%.6f eq=%s ineq=%s" % (f0, np.round(eq0, 4), np.round(in0, 5)))
        J = prob.batch_jac(prob.reduce(x), x, 0)[1]
        Je = prob.batch_jac(prob.reduce(x), x, 1)[1]
        Ji = prob.batch_jac(prob.reduce(x), x, 2)[1]
        names = [n for n, fr in zip(design.NAMES, prob.free) if fr]
        print("分量       df/dx(每单位)   等式梯度 (dh, dv, dgam, dinc)")
        for k, n in enumerate(names):
            print("  %-7s f=%+.3e  eq=%s  in=%s" % (n, J[k], np.array2string(Je[:, k], precision=3), np.array2string(Ji[:, k], precision=4)))
        x2, info = optimize.solve_slsqp(prob, x, maxiter=n_it, ftol=1e-12, verbose=False)
        h = np.array(info["hist"])
        print("轮  载荷      |eq|    最小裕度   活跃裕度 (q, alp, alp_tr, nx1, nx2, ny, rate, 结构)")
        for row in h:
            print("%3d %10.4f %8.1e %+.5f   %s" % (row[0], row[1], np.max(np.abs(row[2:6])), row[6:].min(), np.array2string(row[6:], precision=5, suppress_small=True)))
        d2 = ev.run([x2], dt=0.5)[0]
        optimize.describe(x2, d2, "终点")
        print(info["message"], "nit", info["nit"], "%.1fs" % info["seconds"])
    finally:
        ev.close()


if __name__ == "__main__":
    main()
