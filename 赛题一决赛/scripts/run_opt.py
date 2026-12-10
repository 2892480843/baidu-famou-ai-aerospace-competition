"""单独运行优化阶段 (调试与计时). 用法: python scripts/run_opt.py <数据包目录> <输出目录> [--no-de]
"""
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import evaluate, pipeline  # noqa: E402


def main():
    pack, out = sys.argv[1], pathlib.Path(sys.argv[2])
    de = "--no-de" not in sys.argv
    log = pipeline.Log(out / "run_log.json")
    ev = evaluate.Evaluator(pack, layout=pipeline.LAYOUT)
    t0 = time.perf_counter()
    try:
        x, cands, best, extra = pipeline.optimize_stage(ev, pack, out, log, de_pop=30 if de else 4, de_gens=40 if de else 1)
    finally:
        ev.close()
    print("优化阶段共 %.0fs, 评估 %d 条弹道; 最优候选 %s 载荷 %.3f" % (time.perf_counter() - t0, ev.n_eval, best, cands[best]["payload_fine"]))


if __name__ == "__main__":
    main()
