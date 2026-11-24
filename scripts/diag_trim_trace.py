"""诊断: 逐步打印一次内层配平的试探步, 看牛顿迭代在哪里发散.

用法: python scripts/diag_trim_trace.py <数据包目录> <起点 json> <布局> <分量:值,...> [配平分量(逗号分隔)]
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402


def show(tag, names, z, r):
    print("      %-4s %s  残差 h=%+9.1f m V=%+7.2f g=%+6.3f i=%+6.4f  |r|=%.1f" % (
        tag, " ".join("%s=%.4g" % (n, v) for n, v in zip(names, z)), r[0] * 100, r[1] * 0.5, r[2] * 0.005, r[3] * 0.005,
        np.max(np.abs(r))))


def main():
    pack, start, layout = sys.argv[1], sys.argv[2], sys.argv[3]
    x, _ = evaluate.load_design(start)
    for kv in sys.argv[4].split(","):
        k, v = kv.split(":")
        x[design.INDEX[k]] = float(v)
    names = tuple(sys.argv[5].split(",")) if len(sys.argv) > 5 else ("mpl", "az", "tcoast", "p_end1")
    trace = []
    ev = evaluate.Evaluator(pack, layout=layout)
    try:
        x1, res, it = optimize.trim(ev, x, names=names, dt=0.5, dt_coast=5.0, tol=1e-3, max_iter=15, trace=trace)
    finally:
        ev.close()
    for k, (z, r, zn, rn, mu, cond) in enumerate(trace):
        if k == 0 or np.max(np.abs(rn)) < np.max(np.abs(r)) or k % 4 == 0:
            show("当前" if k == 0 or True else "", names, z, r)
            show("试探", names, zn, rn)
            print("           阻尼 %.0e 雅可比条件数 %.0f" % (mu, cond))
    print("结果: 迭代 %d 次, 最大残差 %.2f" % (it, res))
    show("终", names, x1[[design.INDEX[n] for n in names]], res if not isinstance(res, float) else np.full(4, res))


if __name__ == "__main__":
    main()
