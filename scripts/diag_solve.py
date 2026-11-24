"""诊断: 从基准投影初值出发求解一个设计点, 逐步打印 (配平分量、每轮迭代的载荷 / 裕度 / 配平残差).

用法: python scripts/diag_solve.py <数据包目录> <布局> <tb1> [迭代上限]
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize, params, seed  # noqa: E402


def main():
    pack, layout, tb1 = sys.argv[1], sys.argv[2], float(sys.argv[3])
    maxiter = int(sys.argv[4]) if len(sys.argv) > 4 else 60
    x0, tl = seed.from_baseline(params.DataPack(pack), layout, tb1=tb1)
    ev = evaluate.Evaluator(pack, layout=layout)
    try:
        d0 = ev.run([x0])[0]
        optimize.describe(x0, d0, "初值")
        x, info = optimize.solve(ev, x0, fixed=("tb1",), maxiter=maxiter, verbose=True, label="tb1=%.2f" % tb1)
        x, d = optimize.polish(ev, x, info["trim_names"], dt=0.1)
        optimize.describe(x, d, "解")
    finally:
        ev.close()


if __name__ == "__main__":
    main()
