"""鲁棒性诊断: 模型参数或积分步长有微小差异时, 设计不变 (不重新配平) 的终端状态偏移多少.

用来回答 "二次点火离程序角参考系的 90 度航程奇异点多近才算稳". 每个设计依次做下面几种扰动后重新积分:
  积分步长 0.1 s / 0.25 s (基准 0.5 s); 气动面积 +0.01%; 气动系数整体 +0.01%; 推进剂多 1 kg; 方位角 +0.001 度.
用法: python scripts/diag_robust.py <数据包目录> <设计 json> [<设计 json> ...]
"""
import dataclasses
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import aero, design, evaluate, optimize, params, simulate  # noqa: E402


def main():
    pack = sys.argv[1]
    dp = params.DataPack(pack)
    R0, _ = dp.load()
    tab = aero.AeroTable.load(dp.aero_table)
    for path in sys.argv[2:]:
        x, _ = evaluate.load_design(path)
        base_sim = simulate.Simulator(R0, tab)
        ref = base_sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.5, dt_coast=5.0)
        e0 = np.array(ref.endpoint())
        print("%s: 载荷 %.3f kg, t_f %.2f s" % (pathlib.Path(path).name, x[0], ref.tl["tf"]))
        cases = [("步长 0.1 s", None, x, dict(dt=0.1, dt_coast=0.1)), ("步长 0.25 s", None, x, dict(dt=0.25, dt_coast=0.25)),
                 ("步长 1.0 s", None, x, dict(dt=1.0, dt_coast=1.0))]
        tab_p = aero.AeroTable(tab.ma, tab.al, np.asarray(tab.cx) * 1.0001, np.asarray(tab.cy) * 1.0001)
        cases += [("气动面积 +0.01%", simulate.Simulator(dataclasses.replace(R0, sref=R0.sref * 1.0001), tab), x, {}),
                  ("气动系数 +0.01%", simulate.Simulator(R0, tab_p), x, {}),
                  ("起飞质量 +1 kg", None, x + np.eye(1, design.N, design.INDEX["mpl"])[0] * 1.0, {}),
                  ("方位角 +0.001 度", None, x + np.eye(1, design.N, design.INDEX["az"])[0] * 0.001, {})]
        for name, sim_p, xx, kw in cases:
            res = (sim_p or base_sim).fly(design.to_program(np.asarray(xx, float)), float(xx[0]), float(xx[1]), **kw)
            e = np.array(res.endpoint()) - e0
            alp = res.met["alp_max"]
            print("    %-16s 终端偏移 dh=%+8.2f m  dV=%+8.5f m/s  dgam=%+8.5f 度  dinc=%+8.6f 度   (全程最大攻角 %.3f 度)" % (
                name, e[0], e[1], e[2], e[3], alp))


if __name__ == "__main__":
    main()
