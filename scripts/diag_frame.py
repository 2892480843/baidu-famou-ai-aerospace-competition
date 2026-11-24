"""诊断: 打印各飞行特征点处的航程角, 以及 "瞄准方向在当地水平面的投影 q" 与速度方向的夹角 (程序角参考系的退化情况).

用法: python scripts/diag_frame.py <数据包目录> <设计 json>
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import design, evaluate, geometry  # noqa: E402


def main():
    pack, path = sys.argv[1], sys.argv[2]
    x, _ = evaluate.load_design(path)
    sim = evaluate.get_simulator(pack, design.LAYOUT["name"])
    R = sim.R
    res = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.5, dt_coast=5.0)
    r0, _ = geometry.initial_state(R.lat0, R.lon0, R.re, R.omega)
    e_a0 = geometry.aim_vector(float(x[1]), R.lat0, R.lon0)
    print("载荷 %.3f  A0=%.4f" % (x[0], x[1]))
    for e in res.events:
        y = e["y"]
        r, v = np.asarray(y[:3]), np.asarray(y[3:6])
        f = r / np.linalg.norm(r)
        rng = np.degrees(np.arccos(np.clip(np.dot(r0, f) / np.linalg.norm(r0), -1, 1)))
        q = e_a0 - np.dot(e_a0, f) * f
        qn = np.linalg.norm(q)
        if qn > 1e-9:
            q = q / qn
            ang_qv = np.degrees(np.arccos(np.clip(np.dot(q, v / np.linalg.norm(v)), -1, 1)))      # q 与速度的夹角
            s = np.cross(f, q)
            # 把速度方向表示成程序角 (反解 4-11): 需要的俯仰 / 偏航
            up = np.degrees(np.arcsin(np.clip(np.dot(f, v / np.linalg.norm(v)), -1, 1)))
            vh = (v / np.linalg.norm(v)) - np.dot(v / np.linalg.norm(v), f) * f
            psi = np.degrees(np.arctan2(np.dot(vh, s), np.dot(vh, q)))
        else:
            ang_qv, up, psi = float("nan"), float("nan"), float("nan")
        print("  %-12s t=%8.2f h=%7.2f km  航程角=%6.2f 度  |q|=%.4f  q 与速度夹角=%6.2f 度  速度对应的程序角: 俯仰 %+7.2f 偏航 %+8.2f" % (
            e["name"], e["t"], np.linalg.norm(r) - R.re, rng, qn, ang_qv, up, psi), flush=True)
    print("  程序节点: phi=%s" % ([(round(t, 1), round(p, 2)) for t, p in zip(res.tabs["phi"].t, res.tabs["phi"].v)],))
    print("           psi=%s" % ([(round(t, 1), round(p, 2)) for t, p in zip(res.tabs["psi"].t, res.tabs["psi"].v)] if res.tabs["psi"] else None,))


if __name__ == "__main__":
    main()
