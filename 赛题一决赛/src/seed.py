"""初值生成: 把一条已知的程序角时间曲线投影到给定的节点布局, 作为优化的起点.

两类来源:
  基准飞行程序 (数据包 baseline_pitch_program.csv)  -> from_baseline
  任意一个已知设计 (在其自身布局下仿真得到的程序角) -> from_design

角度值用推力加权最小二乘投影 (design.fit_values). 一级自由节点的时刻: 来自基准时取缺省时刻;
来自已知设计时沿用它的节点时刻 (节点数不同则按下标均匀取舍, 或在最宽的两节点之间插入中点).
"""
import csv

import numpy as np

from . import design, params
from .program import Piecewise

# 一级自由节点的缺省时刻 (秒), 按节点数
S1_TIMES = {1: [30.0], 2: [20.0, 70.0], 3: [12.0, 35.0, 75.0], 4: [12.0, 32.0, 65.0, 110.0], 5: [10.0, 28.0, 50.0, 80.0, 115.0]}
BASE_TL = dict(meco=158.737, sep=162.737, ign=168.737)          # 基准弹道的事件时刻 (s)
BASE_ETA = 0.691                                              # 基准弹道一级关机前的节流比 (闭环节流的末端值)
DEFAULTS = dict(tq=60.0, eq=0.9)                              # 节流斗的缺省中心时刻 (s) 与深度


def pick_times(times_ref, n):
    """由参考设计的节点时刻得到 n 个节点时刻: 少了按下标均匀取舍, 多了在最宽的节点间隔里插中点."""
    t = sorted(float(v) for v in times_ref)
    if n <= len(t):
        idx = np.linspace(0, len(t) - 1, n).round().astype(int)
        return [t[i] for i in idx]
    while len(t) < n:
        k = int(np.argmax(np.diff(t))) + 1
        t.insert(k, 0.5 * (t[k - 1] + t[k]))
    return t


def s1_times_of(x):
    """设计向量 x (当前布局) 的一级自由节点绝对时刻."""
    return [design.node_time(a, 0.0, None, x) for key, a, u in design.node_list()[0] if a[0] == "T"]


def project(layout, tl, target_phi, target_psi=None, base=None, s1_times=None):
    """在布局 layout 下生成设计向量: 标量取 base (字典), 角度由投影得到.

    tl: 时序时刻 (meco, ign, seco1, restart, tf); target_phi / target_psi: 时刻 (s) -> 角度 (deg);
    s1_times: 一级自由节点时刻, 缺省时若 base 带有参考设计的节点时刻则沿用, 否则用缺省时刻.
    """
    design.use_layout(layout)
    x = np.zeros(design.N)
    for k, v in (base or {}).items():
        if k in design.INDEX:
            x[design.INDEX[k]] = v
    for k, v in DEFAULTS.items():                       # 布局有、base 没给的分量取缺省值 (如节流斗)
        if k in design.INDEX and k not in (base or {}):
            x[design.INDEX[k]] = v
    n = design.LAYOUT["s1"]
    if s1_times is None:
        if base is not None and design._S1_TKEYS[0] in base:
            t_ref = [base[k] for k in design._S1_TKEYS[:6] if k in base]
            abs_ref = np.cumsum(t_ref).tolist() if len(t_ref) else S1_TIMES[n]
            s1_times = pick_times(abs_ref, n)
        else:
            s1_times = S1_TIMES[n]
    for k, key in enumerate(design._S1_TKEYS[:n]):
        x[design.INDEX[key]] = s1_times[0] if k == 0 else s1_times[k] - s1_times[k - 1]
    x = design.fit_values(x, tl, target_phi, target_psi)
    for key, anchor, u in design.node_list()[0]:              # 滑行中段等无推力处的节点: 投影没有权重, 直接取值
        if key == "p_c":
            x[design.INDEX[key]] = float(target_phi(design.node_time(anchor, u, tl, x)))
    return x


def from_baseline(pack, layout, tb1=params.BASELINE["tb1"], tcoast=params.BASELINE["tcoast"], mpl=params.BASELINE["mpl"],
                 az=params.BASELINE["az"], s1_times=None):
    """把基准飞行程序投影到布局 layout. 返回 (设计向量, 时序)."""
    rows = list(csv.DictReader(open(pack.baseline_program, encoding="utf-8")))
    tn = [float(r["T[s]"]) for r in rows]
    phi = Piecewise(tn, [float(r["PHI[deg]"]) for r in rows])
    psi = Piecewise(tn, [float(r["PSI[deg]"]) for r in rows])
    burn2_total = pack.load()[0].s2_burn_time
    t1_ign = BASE_TL["ign"]
    tl = dict(BASE_TL, seco1=t1_ign + tb1, restart=t1_ign + tb1 + tcoast, tf=t1_ign + burn2_total + tcoast)
    base = dict(mpl=mpl, az=az, tb1=tb1, tcoast=tcoast, ta=128.0, eb=BASE_ETA)
    return project(layout, tl, phi, psi, base, s1_times), tl


def from_design(x_ref, layout_ref, layout, res_ref, tb1=None):
    """把布局 layout_ref 下的已知设计 x_ref (res_ref 为它的仿真结果, 含已解析的程序角) 投影到布局 layout."""
    design.use_layout(layout_ref)
    base = {n: float(np.asarray(x_ref, float)[i]) for n, i in design.INDEX.items()}
    x = project(layout, res_ref.tl, res_ref.tabs["phi"], res_ref.tabs["psi"], base)
    if tb1 is not None:
        x[design.INDEX["tb1"]] = tb1
    return x
