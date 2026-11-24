"""诊断函数光滑性: 沿单个设计分量细扫, 看各输出的二阶差分与不同差分步长下的梯度. 用法: python scripts/diag_smooth.py <数据包> <json>"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize


def main():
    ev = evaluate.Evaluator(sys.argv[1])
    try:
        x, _ = evaluate.load_design(sys.argv[2])
        x = x.copy()
        x[design.INDEX["t1"]] = round(x[design.INDEX["t1"]], 2)       # 避开恰好落在网格上的时刻
        x[design.INDEX["tcoast"]] = round(x[design.INDEX["tcoast"]], 1)
        prob = optimize.Problem(ev, fixed=("tb1",))
        f0, eq0, in0 = prob.at(x)
        print("基准 f=%.6f eq=%s ineq=%s" % (f0, np.round(eq0, 5), np.round(in0, 5)))
        names_o = ["f", "dh", "dv", "dgam", "dinc", "q", "alp", "alptr", "nx1", "nx2", "ny", "rate", "struct"]
        for nm in ("t1", "p2", "p3", "p4", "tcoast", "mpl", "ta", "eb"):
            i = design.INDEX[nm]
            grad = []
            for mult in (0.1, 1.0, 10.0, 100.0):
                xp, xm = x.copy(), x.copy()
                xp[i] += mult * prob.step[i]
                xm[i] -= mult * prob.step[i]
                a, b = prob.at(xp), prob.at(xm)
                den = 2 * mult * prob.step[i]
                grad.append(np.array([(a[0] - b[0]) / den] + [(ra - rb) / den for ra, rb in zip(a[1], b[1])]
                                     + [(ra - rb) / den for ra, rb in zip(a[2], b[2])]) * prob.scale[i])
            grad = np.array(grad)
            spread = (grad.max(axis=0) - grad.min(axis=0)) / (np.abs(grad).max(axis=0) + 1e-12)
            top = np.argsort(-spread)[:4]
            print("%-7s 梯度随差分步长 (0.1/1/10/100 倍) 的相对离散度: %s" % (nm, ", ".join(
                "%s %.1e (值 %s)" % (names_o[k], spread[k], np.array2string(grad[:, k], precision=4, suppress_small=True)) for k in top)))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
