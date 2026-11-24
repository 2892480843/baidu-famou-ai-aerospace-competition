"""诊断降维梯度: 隐函数定理给出的梯度 vs 扰动后重新配平的数值差分. 用法: python scripts/diag_grad.py <数据包> <起点 json>"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize


def main():
    x, _ = evaluate.load_design(sys.argv[1])
    ev = evaluate.Evaluator(sys.argv[2], layout=design.LAYOUT["name"])
    try:
        x, res, _ = optimize.trim(ev, x, dt=0.5, dt_coast=5.0)
        rp = optimize.ReducedProblem(ev, tight=evaluate.TIGHT, dt=0.5, dt_coast=5.0)
        z = rp.prob.reduce(x)[rp.z_pos]
        f0, g0, xt, res = rp.eval(z, x)
        names = [design.NAMES[i] for i in np.where(rp.prob.free)[0][rp.z_pos]]
        print("配平后: 载荷=%.3f 残差=%.1e 最小裕度=%+.4f" % (xt[0], res, min(g0)))
        gf, gi = rp.jac(z, x)
        print("外层分量     解析梯度(目标)   数值差分(目标)   比值    | 约束梯度最大相对偏差  (数值步长 = 设计步长 ×5)")
        for k, nm in enumerate(names):
            i = design.INDEX[nm]
            for mult in (5.0, 25.0):
                h = rp.prob.step[i] * mult / rp.prob.scale[i]
                fp, gp, xp, rp_ = rp.eval(z + h * np.eye(len(z))[k], x)
                fm, gm, xm, rm_ = rp.eval(z - h * np.eye(len(z))[k], x)
                num = (fp - fm) / (2 * h)
                act = np.abs(gi[:, k]) + np.abs(g0) > -0.05          # 只比较接近活跃的约束
                rel = np.max(np.abs((gp - gm)[act] / (2 * h) - gi[act, k]) / (np.abs(gi[act, k]) + 1e-6)) if act.any() else 0.0
                print("  %-7s x%4.0f  %+10.4f      %+10.4f      %6.3f   |  %.2e   (扰动后配平残差 %.1e / %.1e)" % (
                    nm, mult, gf[k], num, num / gf[k] if abs(gf[k]) > 1e-12 else float("nan"), rel, rp_, rm_))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
