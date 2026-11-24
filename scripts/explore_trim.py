"""探索: 从粗糙初值做牛顿配平. 用法: python scripts/explore_trim.py <数据包>"""
import sys, time, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize

BASE = dict(mpl=8214.7, az=42.94, tb1=166.19, tcoast=352.13, t1=15.0, dt2=20.0, dt3=45.0,
            p1=88.13, p2=79.33, p3=58.0, p4=28.1, p_ign=26.6, p_end1=10.9, p_r=0.75, p_f=2.13,
            ta=128.0, eb=0.6941)


def main():
    ev = evaluate.Evaluator(sys.argv[1])
    try:
        x0 = np.zeros(design.N)
        for k, v in BASE.items():
            x0[design.INDEX[k]] = v
        for names in (("mpl", "az", "tcoast", "p_f"), ("mpl", "az", "tb1", "p_f"), ("mpl", "az", "tb1", "tcoast")):
            t0 = time.perf_counter()
            x, rn, it = optimize.trim(ev, x0, names=names, dt=0.5, dt_coast=5.0, tol=1e-3)
            d = ev.run([x], dt=0.5)[0]
            print("配平变量 %s: 残差范数 %.2e, %d 次迭代, %.2fs" % (names, rn, it, time.perf_counter() - t0))
            optimize.describe(x, d, "配平后")
    finally:
        ev.close()


if __name__ == "__main__":
    main()
