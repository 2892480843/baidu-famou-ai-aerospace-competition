"""为一次优化运行目录里的可行候选补画概览图并写 optimize_summary.json (流程末尾的出图步骤中断后可单独重跑).

用法: python scripts/make_figures.py <数据包目录> <运行目录>
"""
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import evaluate, pipeline  # noqa: E402


def main():
    pack, run = sys.argv[1], pathlib.Path(sys.argv[2])
    cands = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted((run / "candidates").glob("*.json"))}
    ev = evaluate.Evaluator(pack, layout=pipeline.LAYOUT, workers=1)
    try:
        figs = pipeline.candidate_figures(ev, cands, run / "figs" / "candidates")
    finally:
        ev.close()
    good = {k: c for k, c in cands.items() if pipeline.admissible(c)}
    best = max(good, key=lambda k: good[k]["payload_fine"])
    pipeline.dump(dict(best=best, payload=cands[best]["payload_fine"], figures=figs), run / "optimize_summary.json")
    print("已画 %d 张概览图; 最优候选 %s 载荷 %.3f kg" % (len(figs), best, cands[best]["payload_fine"]))


if __name__ == "__main__":
    main()
