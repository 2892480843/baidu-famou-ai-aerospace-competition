"""给一个设计 json 画九宫格概览图. 用法: python scripts/plot_one.py <数据包目录> <设计 json> <输出 png>"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, plots  # noqa: E402


def main():
    x, _ = evaluate.load_design(sys.argv[2])
    sim = evaluate.get_simulator(sys.argv[1], design.LAYOUT["name"])
    res = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.1, dt_coast=0.5, record=0.5)
    plots.overview(sim, res, float(x[1]), sys.argv[3], "方案概览: 载荷 %.1f kg, 滑行 %.1f s, t_f %.1f s (%s)" % (
        res.payload(), x[design.INDEX["tcoast"]], res.tl["tf"], design.LAYOUT["name"]))
    print("已写出", sys.argv[3])


if __name__ == "__main__":
    main()
