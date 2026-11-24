"""探索 a: 从粗糙初值出发做多阶段求解 (固定 tb1). 用法: python scripts/explore_a.py <数据包目录> [tb1] [起点 json]"""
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
        tb1 = float(sys.argv[2]) if len(sys.argv) > 2 else 166.19
        if len(sys.argv) > 3:
            x0, _ = evaluate.load_design(sys.argv[3])
        else:
            x0 = np.zeros(design.N)
            for k, v in BASE.items():
                x0[design.INDEX[k]] = v
        x0[design.INDEX["tb1"]] = tb1
        t0 = time.perf_counter()
        x, info = optimize.solve(ev, x0, fixed=("tb1",), verbose=True, label="tb1=%.2f" % tb1)
        d = ev.run([x], dt=0.5)[0]
        optimize.describe(x, d, "求解 tb1=%.2f" % tb1)
        print("用时 %.1fs; 各阶段:" % (time.perf_counter() - t0))
        for st in info["stages"]:
            print("   限值x%.1f 载荷=%.3f nit=%d %.1fs 终点最大等式残差 %.1e 最小裕度 %+.4f %s" % (
                st["factor"], st["payload"], st["nit"], st["seconds"], st["max_eq"], st["min_ineq"], st["message"][:40]))
        evaluate.save_design("results/explore/solve_tb1_%.2f.json" % tb1, x, dict(info=info))
        print("设计:", {n: round(float(x[i]), 4) for n, i in design.INDEX.items()})
    finally:
        ev.close()


if __name__ == "__main__":
    main()
