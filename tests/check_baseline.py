"""基准弹道回放核验 (验收门 G1): 用正式模型回放数据包基准弹道, 与参考事件 / 根数 / 时间序列对数.

条件 (与摸底对数基准一致): 载荷 8214.70 kg, A0 = 42.94 度, 基准 PHI 程序表, 一级限过载闭环节流 4.0 g,
二级一次点火 166.19 s, 滑行 352.13 s, RK4 步长 0.25 s.

用法: python tests/check_baseline.py <数据包目录> <输出 json>
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src import aero, columns, params, simulate  # noqa: E402

# G1 通过线 (括号内为参考值)
G1 = dict(event_dt=0.05, dh=200.0, dv=0.2, dgamma=0.01, dinc=0.005,
          q=(35.50, 35.60), alp=(2.95, 3.01), nx2=(6.831, 6.841))
EVENTS = ["一级关机", "级间分离", "抛整流罩", "二级一次点火", "二级一次关机", "二级二次点火", "入轨(二级燃尽)"]
COLS = ["Altitude[m]", "VI[m/s]", "THEfg[deg]", "INC[deg]", "PHI[deg]", "ALP[deg]", "BET[deg]", "Ma", "Q[kPa]", "P[kN]",
        "Drag[kN]", "M[kg]", "NX[g]", "NY[g]", "L[deg]", "B[deg]", "Downrange[km]"]


def read_csv(path):
    return list(csv.DictReader(open(path, encoding="utf-8")))


def table_peaks(t, alp, ma, q_kpa, nx, ny, t_meco, t_ign, t_tf):
    """由一份 0.5 s 采样的时间序列统计过程峰值 (重复时刻只取一行)."""
    uniq = np.concatenate([[True], np.diff(t) > 0])
    tr = (ma >= 0.8) & (ma <= 1.4)
    s2 = (t >= t_ign) & (t <= t_tf)
    return dict(qmax=float(q_kpa.max()), alp_max=float(alp.max()), alp_tr=float(alp[tr].max()) if tr.any() else 0.0,
                nx1=float(nx[t <= t_meco].max()), nx2=float(nx[s2].max()), nymax=float(np.abs(ny).max()),
                alp_rate=float(np.max(np.abs(np.diff(alp[uniq])) / np.diff(t[uniq]))))


def main(pkg, out_json):
    dp = params.DataPack(Path(pkg))
    rocket, _ = dp.load()
    sim = simulate.Simulator(rocket, aero.AeroTable.load(dp.aero_table))
    nodes = tuple(("ABS", float(r["T[s]"]), float(r["PHI[deg]"])) for r in read_csv(dp.baseline_program))
    prog = simulate.Program(phi=nodes, tb1=166.19, tcoast=352.13)
    res = sim.fly(prog, 8214.70, 42.94, dt=0.25, s1_glimit=4.0)                     # G1 条件: dt = 0.25 s
    full = sim.fly(prog, 8214.70, 42.94, dt=0.1, dt_coast=0.1, record=0.5, s1_glimit=4.0)   # 记录行用于逐列对数
    assert res.ok and full.ok, res.reason

    # ---- 事件时刻 ----
    ref_ev = {r["Event"]: float(r["T[s]"]) for r in read_csv(dp.ref_events)}
    mine_ev = {e["name"]: e["t"] for e in res.events}
    events = [dict(name=n, ref=ref_ev[n], sim=mine_ev[n], dev=mine_ev[n] - ref_ev[n]) for n in EVENTS]

    # ---- 终端 ----
    last = read_csv(dp.ref_trajectory)[-1]
    ref_final = dict(alt=float(last["Altitude[m]"]), vi=float(last["VI[m/s]"]), gamma=float(last["THEfg[deg]"]),
                     inc=float(last["INC[deg]"]))
    sim_final = dict(zip(("alt", "vi", "gamma", "inc"), res.endpoint()))
    terminal = [dict(name=k, label=lab, unit=u, ref=ref_final[k], sim=sim_final[k], dev=sim_final[k] - ref_final[k], tol=tol)
                for k, lab, u, tol in (("alt", "终端高度", "m", G1["dh"]), ("vi", "终端惯性速度", "m/s", G1["dv"]),
                                       ("gamma", "终端弹道倾角", "deg", G1["dgamma"]), ("inc", "终端轨道倾角", "deg", G1["dinc"]))]

    # ---- 过程峰值 (与参考表同口径: 0.5 s 采样; 另给逐步口径 dt=0.25 的值) ----
    ref_tr = read_csv(dp.ref_trajectory)
    g = lambda k: np.array([float(r[k]) for r in ref_tr])                          # noqa: E731
    ref_pk = table_peaks(g("T[s]"), g("ALP[deg]"), g("Ma"), g("Q[kPa]"), g("NX[g]"), g("NY[g]"),
                         ref_ev["一级关机"], ref_ev["二级一次点火"], ref_ev["入轨(二级燃尽)"])
    a = full.aux
    sim_pk = table_peaks(full.t, a[:, simulate.A_ALP], a[:, simulate.A_MA], a[:, simulate.A_Q] / 1e3, a[:, simulate.A_NX],
                         a[:, simulate.A_NY], mine_ev[simulate.EV_MECO], mine_ev[simulate.EV_IGN], mine_ev[simulate.EV_TF])
    m = res.met
    fine_pk = dict(qmax=m["qmax"] / 1e3, alp_max=m["alp_max"], alp_tr=m["alp_tr"], nx1=m["nx1"], nx2=m["nx2"],
                   nymax=m["nymax"], alp_rate=m["alp_rate"])
    process = [dict(name=k, label=lab, unit=u, ref=ref_pk[k], sim=sim_pk[k], fine=fine_pk[k], dev=sim_pk[k] - ref_pk[k])
               for k, lab, u in (("qmax", "动压峰值", "kPa"), ("alp_max", "全程攻角峰值", "deg"),
                                 ("alp_tr", "跨声速段攻角峰值", "deg"), ("nx1", "一级轴向过载峰值", "g"),
                                 ("nx2", "二级轴向过载峰值", "g"), ("nymax", "法向过载峰值", "g"),
                                 ("alp_rate", "攻角变化率峰值", "deg/s"))]

    # ---- 逐行对数: 0.5 s 网格与事件行 (不含终端行, 终端行见上) ----
    rt = np.array([float(r["T[s]"]) for r in ref_tr])[:-1]
    tab = columns.trajectory_columns(sim, 42.94, full.t, full.y[:, :3], full.y[:, 3:6], full.y[:, 6], full.eng,
                                     a[:, simulate.A_ETA], a[:, simulate.A_PHI], a[:, simulate.A_PSI])
    # 两张表都按时刻排序, 分离/抛罩处各有同一时刻的两行 (抛离前、后), 按顺序逐一配对
    idx, ptr = [], 0
    for tt in rt:                                     # 参考事件时刻只给到 0.01 s
        j = ptr + int(np.argmin(np.abs(full.t[ptr:] - tt)))
        assert abs(full.t[j] - tt) < 6e-3, "记录行没有覆盖参考表的全部时刻"
        idx.append(j)
        ptr = j + 1
    idx = np.array(idx)
    rref = np.array([[float(r[k]) for k in ("XI[m]", "YI[m]", "ZI[m]")] for r in ref_tr[:-1]])
    vref = np.array([[float(r[k]) for k in ("VXI[m/s]", "VYI[m/s]", "VZI[m/s]")] for r in ref_tr[:-1]])
    rows = dict(max_pos_dev_m=float(np.max(np.linalg.norm(full.y[idx, :3] - rref, axis=1))),
                max_vel_dev_m_s=float(np.max(np.linalg.norm(full.y[idx, 3:6] - vref, axis=1))),
                col_max_abs_dev={c: float(np.max(np.abs(tab[c][idx] - g(c)[:-1]))) for c in COLS})

    passed = (all(abs(e["dev"]) <= G1["event_dt"] for e in events)
              and all(abs(t["dev"]) <= t["tol"] for t in terminal)
              and G1["q"][0] <= sim_pk["qmax"] <= G1["q"][1]
              and G1["alp"][0] <= sim_pk["alp_max"] <= G1["alp"][1]
              and G1["nx2"][0] <= sim_pk["nx2"] <= G1["nx2"][1])
    out = dict(condition="载荷 8214.70 kg, A0=42.94 deg, 基准 PHI 程序, 一级闭环限过载 4.0 g, "
                         "二级一次点火 166.19 s, 滑行 352.13 s, RK4 dt=0.25 s",
               events=events, terminal=terminal, process=process, rows=rows, g1=dict(G1), passed=passed)
    Path(out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")

    print("事件时刻对数 (s)")
    for e in events:
        print("  %-14s 参考 %8.2f  回放 %9.3f  偏差 %+.3f" % (e["name"], e["ref"], e["sim"], e["dev"]))
    print("终端对数")
    for t in terminal:
        print("  %-8s 参考 %12.4f  回放 %12.4f  偏差 %+.4f  (限 %.3f)" % (t["label"], t["ref"], t["sim"], t["dev"], t["tol"]))
    print("过程峰值对数")
    for p in process:
        print("  %-12s 参考 %9.4f  回放(0.5 s 采样) %9.4f  逐步(dt=0.25) %9.4f  单位 %s" % (p["label"], p["ref"], p["sim"], p["fine"], p["unit"]))
    print("逐行: 最大位置偏差 %.1f m, 最大速度偏差 %.4f m/s" % (rows["max_pos_dev_m"], rows["max_vel_dev_m_s"]))
    print("  各列最大绝对偏差: " + ", ".join("%s %.1e" % (c, rows["col_max_abs_dev"][c]) for c in COLS))
    print("G1:", "通过" if passed else "未通过")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "../千亿航天/数据包",
                  sys.argv[2] if len(sys.argv) > 2 else "results/baseline_replay.json"))
