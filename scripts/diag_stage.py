"""诊断: 逐阶段求解并观察限值收紧那一級的逐轮行为. 用法: python scripts/diag_stage.py <数据包>"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize

BASE = dict(mpl=8214.7, az=42.94, tb1=166.19, tcoast=352.13, t1=15.0, dt2=20.0, dt3=45.0,
            p1=88.13, p2=79.33, p3=58.0, p4=28.1, p_ign=26.6, p_end1=10.9, p_r=0.75, p_f=2.13, ta=128.0, eb=0.6941)


def main():
    ev = evaluate.Evaluator(sys.argv[1])
    try:
        x0 = np.zeros(design.N)
        for k, v in BASE.items():
            x0[design.INDEX[k]] = v
        x, _, _ = optimize.trim(ev, x0, names=("mpl", "az", "tcoast", "p_f"), dt=0.5, dt_coast=5.0)
        optimize.describe(x, ev.run([x], dt=0.5)[0], "配平后")
        for fac, mi in ((4.0, 60), (2.0, 80), (1.4, 120)):
            tight = {k: v * fac for k, v in evaluate.TIGHT.items()}
            prob = optimize.Problem(ev, fixed=("tb1",), tight=tight)
            d = ev.run([x], dt=0.5)[0]
            print("== 进入 限值x%.1f: 载荷 %.3f  全局峰值 q=%.2f alp=%.2f alptr=%.2f nx1=%.3f  区间数=%d" % (
                fac, x[0], d["met"]["qmax"] / 1e3, d["met"]["alp_max"], d["met"]["alp_tr"], d["met"]["nx1"], len(d["segs"])))
            x, info = optimize.solve_slsqp(prob, x, maxiter=mi, verbose=True, label="x%.1f" % fac)
            h = np.array([row[:6] + row[6:-1][:7] for row in info["hist"]])
            print("   历史最后 8 轮 (载荷, 等式残差, 首区间 7 个裕度):")
            for row in info["hist"][-8:]:
                print("     it=%3d 载荷=%9.3f eq=%s in0=%s" % (row[0], row[1], np.array2string(np.array(row[2:6]), precision=3), np.array2string(np.array(row[6:13]), precision=3, suppress_small=True)))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
