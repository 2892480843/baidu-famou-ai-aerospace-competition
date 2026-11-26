"""诊断: 在安全起点上做一次固定 tb1 的求解, 逐步打印 (用于查重新优化灵敏度为什么慢).

用法: python scripts/diag_resolved.py <数据包目录> <设计 json> [迭代上限]
"""
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402


def main():
    x, _ = evaluate.load_design(sys.argv[2])
    maxiter = int(sys.argv[3]) if len(sys.argv) > 3 else 25
    ev = evaluate.Evaluator(sys.argv[1], layout=design.LAYOUT["name"])
    t0 = time.perf_counter()
    try:
        xs, info = optimize.solve(ev, x, fixed=("tb1",), maxiter=maxiter, backoff_iter=15,
                                  trim_names=("mpl", "az", "tcoast", "p_end1"), verbose=True, label="dbg")
        print("solve 用时 %.1fs, 弹道 %d, 载荷 %.3f" % (time.perf_counter() - t0, ev.n_eval, xs[0]))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
