"""差分进化交叉验证的命令行入口. 算法见 src/optimize.py 的 differential_evolution.

用法: python scripts/de_search.py <数据包目录> <起点 json> <tb1 数值|free> <输出 json> [种群] [代数]
"""
import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pack")
    ap.add_argument("start")
    ap.add_argument("tb1")
    ap.add_argument("out")
    ap.add_argument("pop", nargs="?", type=int, default=30)
    ap.add_argument("gens", nargs="?", type=int, default=40)
    args = ap.parse_args()
    x_seed, _ = evaluate.load_design(args.start)
    fixed = () if args.tb1 == "free" else ("tb1",)
    x_seed = x_seed.copy()
    if fixed:
        x_seed[design.INDEX["tb1"]] = float(args.tb1)
    ev = evaluate.Evaluator(args.pack, layout=design.LAYOUT["name"])
    try:
        out = optimize.differential_evolution(ev, x_seed, fixed=fixed, pop=args.pop, gens=args.gens)
    finally:
        ev.close()
    print("差分进化%s: 起点载荷 %.3f (适应度 %.4f) -> 最优适应度 %.4f, 种群 %d, %d 代, %.0fs" % (
        "" if args.tb1 == "free" else " (tb1=%s)" % args.tb1, out["seed_payload"], out["seed_fitness"], out["best_fitness"],
        out["pop"], out["gens"], out["seconds"]), flush=True)
    for gen, fmin, fmed in out["hist"]:
        if gen % 5 == 0 or gen == out["gens"]:
            print("  第 %2d 代: 最优适应度 %.4f, 种群适应度中位数 %.4f" % (gen, fmin, fmed))
    ok = out["feasible"]
    print("最优个体 (细步长): 载荷 %.3f %s 滑行=%.2f t_f=%.2f" % (
        out["payload_fine"], "可行" if ok else "不可行:" + ",".join(out["violations"]), out["vector"]["tcoast"], out["tl"]["tf"]))
    if ok:
        mm = out["met"]
        print("   峰值 q=%.3f alp=%.3f alp_tr=%.3f nx1=%.4f nx2=%.3f" % (mm["qmax"] / 1e3, mm["alp_max"], mm["alp_tr"], mm["nx1"], mm["nx2"]))
    evaluate.save_design(args.out, np.array([out["vector"][n] for n in design.NAMES]), dict(de=out))


if __name__ == "__main__":
    main()
