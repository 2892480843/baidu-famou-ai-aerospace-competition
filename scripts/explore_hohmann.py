"""探索另一支弹道族: 二级一次点火打出一个远地点 500 km 的转移轨道, 滑行约半个轨道后在远地点圆化.

用法: python scripts/explore_hohmann.py <数据包目录> <起点 json> <布局> "<tb1:滑行,.tb1:滑行,...>"
对每个时序组合, 用同一组配平分量 (载荷、方位角、滑行时长、一次关机俯仰角) 整批做牛顿配平, 报告配平后的载荷与时序.
"""
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402

NAMES = ("mpl", "az", "tcoast", "p_end1")


def main():
    pack, start, layout = sys.argv[1], sys.argv[2], sys.argv[3]
    pts = [(float(a), float(b)) for a, b in (p.split(":") for p in sys.argv[4].split(","))]
    x0, _ = evaluate.load_design(start)
    X = np.tile(x0, (len(pts), 1))
    for k, (tb1, tc) in enumerate(pts):
        X[k, design.INDEX["tb1"]], X[k, design.INDEX["tcoast"]] = tb1, tc
    ev = evaluate.Evaluator(pack, layout=layout)
    try:
        t0 = time.perf_counter()
        X, res = optimize.batch_trim(ev, X, NAMES, max_iter=20)
        out = ev.run([x for x in X])
        print("整批配平 %.0fs" % (time.perf_counter() - t0))
        for (tb1, tc), x, r, d in zip(pts, X, res, out):
            if not d.get("ok"):
                print("tb1=%.2f 滑行=%.0f -> 不完整: %s" % (tb1, tc, d.get("reason")))
                continue
            e = {ev_[0]: ev_ for ev_ in d["events"]}
            s1 = e["二级一次关机"]
            ok, dev, viol = evaluate.check(d)
            print("tb1=%6.2f 滑行=%7.1f -> 载荷 %9.3f %s 配平残差 %.1e 滑行'=%7.2f t_f=%7.2f 一次关机 h=%6.2f km V=%7.2f 活跃=%s" % (
                tb1, tc, d["payload"], "可行" if ok else "不可行:" + ",".join(viol), r, x[design.INDEX["tcoast"]], d["tl"]["tf"],
                s1[2] / 1e3, s1[3], "+".join(evaluate.active_set(d))), flush=True)
        k = int(np.argmax([d["payload"] if d.get("ok") else -1.0 for d in out]))
        evaluate.save_design(start.replace(".json", "_hohmann_best.json"), X[k], dict(tb1=pts[k][0], coast=pts[k][1]))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
