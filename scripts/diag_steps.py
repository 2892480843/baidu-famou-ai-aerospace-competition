"""诊断: 同一设计在不同积分步长下的峰值与终端量 (检查峰值估计是否与步长无关).

用法: python scripts/diag_steps.py <数据包目录> <设计 json>
"""
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate  # noqa: E402


def main():
    pack, path = sys.argv[1], sys.argv[2]
    x, _ = evaluate.load_design(path)
    sim = evaluate.get_simulator(pack, design.LAYOUT["name"])
    print("设计 %s: 载荷 %.3f" % (path.split("/")[-1], x[0]))
    print("步长(动力/滑行)  耗时     载荷       q[kPa]    alp     alp_tr    nx1     nx2     rate     dh[m]    dv[m/s]")
    for dt, dc in ((0.5, 5.0), (0.5, 2.5), (0.25, 2.5), (0.25, 0.25), (0.1, 0.1), (0.05, 0.05)):
        t0 = time.perf_counter()
        d = evaluate.digest(sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=dt, dt_coast=dc), sim.R.re)
        m = d["met"]
        print("%.2f / %-5.2f  %4.0f ms  %.3f  %8.4f  %7.4f  %7.4f  %7.4f  %7.4f  %6.4f  %+7.1f  %+.4f" % (
            dt, dc, 1e3 * (time.perf_counter() - t0), d["payload"], m["qmax"] / 1e3, m["alp_max"], m["alp_tr"], m["nx1"],
            m["nx2"], m["alp_rate"], d["endpoint"][0] - 5e5, d["endpoint"][1] - 7612.6))


if __name__ == "__main__":
    main()
