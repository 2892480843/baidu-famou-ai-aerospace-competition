"""越过程序角参考系的 90 度航程奇异点: 把已知的弹道族解在 "偏航加 180 度" 之后重新配平, 看这一族能否延续.

用法: python scripts/flip_start.py <数据包目录> <起点 json> <输出 json> <tb1 值列表> [滑行时长初值列表]
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402


def main():
    pack, start, out = sys.argv[1], sys.argv[2], sys.argv[3]
    tb1s = [float(v) for v in sys.argv[4].split(",")]
    tcs = [float(v) for v in sys.argv[5].split(",")] if len(sys.argv) > 5 else [0.0]
    x, _ = evaluate.load_design(start)
    ev = evaluate.Evaluator(pack, layout=design.LAYOUT["name"])
    try:
        for tb1 in tb1s:
            for tc in tcs:
                xx = design.flip_yaw(x)
                xx[design.INDEX["tb1"]] = tb1
                if tc:
                    xx[design.INDEX["tcoast"]] = tc
                xt, res, _ = optimize.trim(ev, xx, names=("mpl", "az", "tcoast", "p_end1"), max_iter=15)
                d = ev.run([xt])[0]
                ok, dev, viol = evaluate.check(d)
                print("tb1=%.2f 滑行初值=%.0f -> 载荷 %.3f 残差 %.1e %s 滑行'=%.2f y_r=%.2f" % (
                    tb1, tc, xt[0], res, "可行" if ok else "不可行:" + ",".join(viol), xt[design.INDEX["tcoast"]], xt[design.INDEX["y_r"]]),
                    flush=True)
                if ok:
                    evaluate.save_design(out, xt, dict(note="偏航翻转后的起点", tb1=tb1))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
