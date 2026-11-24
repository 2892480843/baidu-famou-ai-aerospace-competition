"""诊断: 沿一个标量参数走出若干小步时, 内层配平在哪里开始失败, 换配平分量是否有救.

用法: python scripts/diag_trim_path.py <数据包目录> <起点 json> <布局> <tb1 值列表>
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402

SETS = (("mpl", "az", "tcoast", "p_end1"), ("mpl", "az", "tcoast", "p_r"), ("mpl", "az", "tcoast", "p_f"),
        ("mpl", "az", "p_end1", "p_r"), ("mpl", "az", "tcoast", "p_ign"), ("mpl", "az", "tcoast", "p4"))


def main():
    pack, start, layout = sys.argv[1], sys.argv[2], sys.argv[3]
    vals = [float(v) for v in sys.argv[4].split(",")]
    x0, _ = evaluate.load_design(start)
    ev = evaluate.Evaluator(pack, layout=layout)
    try:
        for names in SETS:
            X = np.tile(x0, (len(vals), 1))
            for k, v in enumerate(vals):
                X[k, design.INDEX["tb1"]] = v
            X, res = optimize.batch_trim(ev, X, names, max_iter=20)
            out = ev.run([x for x in X])
            print("配平分量 %s" % "+".join(names))
            for v, x, r, d in zip(vals, X, res, out):
                ok, dev, viol = evaluate.check(d)
                m = d.get("met", {})
                print("   tb1=%.3f 载荷 %9.3f 残差 %.1e %s 滑行=%.2f%s" % (
                    v, x[0], r, "可行" if ok else "不可行:" + ",".join(viol), x[design.INDEX["tcoast"]],
                    "" if d.get("ok") else "  不完整:" + str(d.get("reason"))), flush=True)
    finally:
        ev.close()


if __name__ == "__main__":
    main()
