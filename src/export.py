"""交付数据导出: 表 3-3 ~ 3-6 的四份 CSV (UTF-8、英文逗号、首行为含单位的列名).

格式口径 (与数据包参考表一致, 差异处在决策记录中申报):
  * traj: 0.5 s 网格 + 全部事件时刻; 分离与抛罩处同一时刻两行 (抛离前、后); 事件行的发动机状态沿用
          参考表记法 (关机行记关机后, 点火与入轨行记点火后). 表尾追加一列 A0[deg]: 发射方位角不在四张表的
          标准列里, 而复算推力方向需要它 (表 3-3 说明 6 允许增列并申报).
  * 时刻给 6 位小数 (参考表为 2 位): 按事件表重放时, 2 位小数的舍入误差 (5 ms) 在入轨点相当于约 38 m.
"""
import csv
from pathlib import Path

import numpy as np

from . import columns, design

EXTRA_HEADER = ["A0[deg]"]            # traj 表尾追加列


def _fmt(spec):
    return lambda v: spec % v


def trajectory_table(sim, res, az):
    """由记录模式的仿真结果生成 traj 表 -> (列名, 行). 程序角与节流列取程序表在该时刻的值."""
    t = res.t
    phi, psi = res.tabs["phi"], res.tabs["psi"]
    phi_col = phi.array(t) if phi is not None else np.zeros(len(t))
    psi_col = psi.array(t) if psi is not None else np.zeros(len(t))
    eta = design.throttle_column(res).array(t)      # 节流列以交付的程序表为准
    tab = columns.trajectory_columns(sim, az, t, res.y[:, :3], res.y[:, 3:6], res.y[:, 6], np.array(res.eng), eta, phi_col, psi_col)
    fmt = columns.row_number_format()            # str.format 风格的位数表 (沿用参考表的位数)
    fmt["T[s]"] = "{:.6f}"
    rows = [[fmt[k].format(float(tab[k][j])) for k in columns.TRAJ_HEADER] + ["%.8f" % az] for j in range(len(t))]
    return columns.TRAJ_HEADER + EXTRA_HEADER, rows


def orbit_table(sim, res):
    el = columns.orbit_row(sim, res.tl["tf"], res.final)
    return columns.ORBIT_HEADER, [["%.6f" % el[0], "%.3f" % el[1], "%.6f" % el[2], "%.4f" % el[3], "%.4f" % el[4], "%.4f" % el[5],
                                   "%.4f" % el[6], "%.3f" % el[7], "%.3f" % el[8], "%.2f" % el[9]]]


def events_table(res, sim):
    return columns.EVENT_HEADER, [["%d" % r[0], r[1], "%.6f" % r[2], "%.2f" % r[3], "%.4f" % r[4], "%.4f" % r[5], "%.2f" % r[6], "%.2f" % r[7]]
                                  for r in columns.event_table(res, sim)]


def program_table_rows(res):
    """程序表 (表 3-6): 各通道节点时刻的并集, 值为各通道在该时刻的分段线性取值."""
    return columns.PROGRAM_HEADER, [["%.6f" % r[0], "%.6f" % r[1], "%.6f" % r[2], "%.6f" % r[3]] for r in design.program_table(res)]


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def export_all(sim, x, out_dir, team, dt=0.1):
    """把一个设计向量导出成四份 CSV. 定稿仿真用细步长 dt (全程含滑行段), 记录间隔 0.5 s. 返回仿真结果."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    res = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=dt, dt_coast=dt, record=0.5)
    if not res.ok:
        raise RuntimeError("弹道不完整: %s" % res.reason)
    for name, table in (("traj", trajectory_table(sim, res, float(x[1]))), ("orbit", orbit_table(sim, res)),
                        ("events", events_table(res, sim)), ("program", program_table_rows(res))):
        write_csv(out_dir / ("%s_%s.csv" % (name, team)), table[0], table[1])
    return res
