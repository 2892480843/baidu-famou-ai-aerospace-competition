"""差分进化的耗时测量: python scripts/de_time.py <数据包目录> <起点 json> [种群] [代数]"""
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, optimize  # noqa: E402


def main():
    x, _ = evaluate.load_design(sys.argv[2])
    pop, gens = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (10, 3)
    ev = evaluate.Evaluator(sys.argv[1], layout=design.LAYOUT["name"])
    try:
        t0 = time.perf_counter()
        out = optimize.differential_evolution(ev, x, pop=pop, gens=gens, verbose=True)
        print("弹道数 %d, 用时 %.0fs, 最优载荷 %.3f 可行 %s" % (ev.n_eval, time.perf_counter() - t0, out["payload_fine"], out["feasible"]))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
