"""把一个设计 json 导出成四份 CSV (调试导出与校验流程用).
用法: python scripts/export_one.py <数据包目录> <设计 json> <输出目录> <队号>"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, export  # noqa: E402


def main():
    x, _ = evaluate.load_design(sys.argv[2])
    sim = evaluate.get_simulator(sys.argv[1], design.LAYOUT["name"])
    res = export.export_all(sim, x, sys.argv[3], sys.argv[4], dt=0.1)
    print("导出完成: 载荷 %.3f kg, %d 行, t_f = %.4f s" % (res.payload(), len(res.t), res.tl["tf"]))


if __name__ == "__main__":
    main()
