"""多起点配平: 在给定范围内随机撒一批时序 / 程序角组合, 整批做牛顿配平, 找出收敛且载荷最大的点.

用于在延续扫描到不了的区域 (折返点之后、另一支弹道族) 里找可行解. 随机种子固定.
用法: python scripts/multistart.py <数据包目录> <起点 json> <布局> <样本数> <输出前缀> [种子]
"""
import pathlib
import sys
import time

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402

# 扰动范围: 绝对区间 {分量: (下界, 上界)}; REL 里的分量按相对起点的区间, 其余按绝对区间
RANGES = dict(tb1=(195.5, 198.9), tcoast=(1300.0, 2750.0), p4=(12.0, 20.0), p_ign=(2.0, 15.0), p_end1=(-12.0, 8.0),
              p_r=(-4.0, 4.0), p_f=(-2.0, 2.0))
REL = ("p_r", "p_f")
SETS = (("mpl", "az", "tb1", "tcoast"), ("mpl", "az", "tcoast", "p_end1"), ("mpl", "az", "tb1", "p_end1"))


def main():
    pack, start, layout = sys.argv[1], sys.argv[2], sys.argv[3]
    n, prefix = int(sys.argv[4]), sys.argv[5]
    rng = np.random.default_rng(int(sys.argv[6]) if len(sys.argv) > 6 else 42)
    x0, _ = evaluate.load_design(start)
    Xs = np.tile(x0, (n, 1))
    for k, (lo, hi) in RANGES.items():
        i = design.INDEX[k]
        off = x0[i] if k in REL else 0.0                            # 程序角末段按相对量扰动
        Xs[:, i] = rng.uniform(lo + off, hi + off, n)
    ev = evaluate.Evaluator(pack, layout=layout)
    best = []
    try:
        for names in SETS:                          # 每组配平分量都从同一批原始样本出发
            t0 = time.perf_counter()
            X, res = optimize.batch_trim(ev, Xs, names, max_iter=20)
            out = ev.run([x for x in X])
            got = sorted([(d["payload"], r, x, d) for x, r, d in zip(X, res, out) if d.get("ok") and r < 1e-3],
                         key=lambda z: -z[0])
            print("配平分量 %s: %d 个样本中 %d 个收敛 (%.0fs)" % ("+".join(names), n, len(got), time.perf_counter() - t0), flush=True)
            for pay, r, x, d in got[:8]:
                s1 = next(e for e in d["events"] if e[0] == "二级一次关机")
                ok, dev, viol = evaluate.check(d)
                print("   载荷 %9.3f %s tb1=%.3f 滑行=%.2f t_f=%.1f 一次关机 %.1f km / %.1f m/s 活跃=%s" % (
                    pay, "可行" if ok else "不可行:" + ",".join(viol), x[design.INDEX["tb1"]], x[design.INDEX["tcoast"]],
                    d["tl"]["tf"], s1[2] / 1e3, s1[3], "+".join(evaluate.active_set(d))), flush=True)
            best += got[:3]
    finally:
        ev.close()
    best.sort(key=lambda z: -z[0])
    for k, (pay, r, x, d) in enumerate(best[:5]):
        evaluate.save_design("%s_%d.json" % (prefix, k), x, dict(payload=pay, trim_res=r, fine=d))


if __name__ == "__main__":
    main()
