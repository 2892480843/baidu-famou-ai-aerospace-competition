"""报告用图 (中文标注). 每张图由仿真结果或 results/ 下的文件直接生成, 图上的数字不手填.

所有函数都返回图片路径; 图片宽度统一 (FULL 约 A4 正文宽, HALF 为其一半), 便于排版.
飞行特征点用序号标注, 序号与飞行特征点表 (表 3-5) 的 No 一致.
"""
import csv
import math
from pathlib import Path

import numpy as np

from . import analysis, columns, design, geometry, plots, robust
from .impact import MODE_CN
from .simulate import EV_LIFTOFF, EV_MECO, EV_RESTART, EV_SECO1, EV_TF

FULL, HALF = 6.3, 3.1            # 图宽 (英寸)
DPI = 200


def _style(plt):
    plt.rcParams.update({"font.size": 9.0, "axes.titlesize": 9.5, "axes.labelsize": 9.0, "legend.fontsize": 7.5, "xtick.labelsize": 8.0,
                         "ytick.labelsize": 8.0, "lines.linewidth": 1.1, "lines.markersize": 4.0, "grid.alpha": 0.3,
                         "legend.framealpha": 0.95, "legend.edgecolor": "0.65"})


def legend(ax, **kw):
    kw.setdefault("framealpha", 0.95)
    kw.setdefault("edgecolor", "0.65")
    return ax.legend(**kw)


def tab(sim, res, az):
    """表 3-3 各列 (字典)."""
    t = res.t
    phi, psi = res.tabs["phi"], res.tabs["psi"]
    return columns.trajectory_columns(sim, az, t, res.y[:, :3], res.y[:, 3:6], res.y[:, 6], np.array(res.eng),
                                      design.throttle_column(res).array(t), phi.array(t) if phi is not None else np.zeros(len(t)),
                                      psi.array(t) if psi is not None else np.zeros(len(t)))


def mark_events(ax, res, t_max=None, numbers=True):
    """飞行特征点: 竖直点线, 序号在图顶交错排三行 (与特征点表的 No 一致)."""
    k = 0
    for no, e in enumerate(res.events, start=1):
        if e["name"] == EV_LIFTOFF or (t_max is not None and e["t"] > t_max):
            continue
        ax.axvline(e["t"], color="0.55", lw=0.5, ls=":")
        if numbers:
            ax.text(e["t"], 0.995 - 0.07 * (k % 3), str(no), transform=ax.get_xaxis_transform(), fontsize=6.8, color="0.1",
                    ha="center", va="top")
        k += 1


def _save(fig, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=DPI, bbox_inches="tight")      # 报告用图紧裁 (显式写出, 不靠全局设置)
    import matplotlib.pyplot as plt
    plt.close(fig)
    return str(path)


def _uniq(t, *arrs):
    keep = np.concatenate([[True], np.diff(t) > 0])
    return (t[keep],) + tuple(a[keep] for a in arrs)


def _norm(y):
    return float(np.linalg.norm(np.asarray(y, float)))


# ---------------------------------------------------------------- 弹道
def fig_profile(sim, res, az, path, t_pow=400.0):
    """图: 高度-速度、高度与速度时间历程、动力段的程序俯仰角与弹道倾角."""
    plt = plots.setup()
    _style(plt)
    T = tab(sim, res, az)
    t, h, v = T["T[s]"], T["Altitude[m]"] / 1e3, T["VI[m/s]"]
    fig, axs = plt.subplots(2, 2, figsize=(FULL, 4.4))
    a = axs[0, 0]
    a.plot(v, h, lw=1.2)
    off = {2: (5, -9), 5: (6, -3), 6: (6, -3), 7: (-26, -3), 8: (6, -3)}
    lab = {2: "2~4", 5: "5", 6: "6", 7: "7", 8: "8"}
    for no, e in enumerate(res.events, start=1):
        if no in off:
            a.plot(_norm(e["y"][3:6]), (_norm(e["y"][:3]) - sim.R.re) / 1e3, "o", ms=4, color="C3")
            a.annotate(lab[no], (_norm(e["y"][3:6]), (_norm(e["y"][:3]) - sim.R.re) / 1e3), fontsize=7, color="C3",
                       textcoords="offset points", xytext=off[no])
    a.set_xlabel("惯性速度 V (m/s)")
    a.set_ylabel("高度 h (km)")
    a.set_title("(a) 高度 - 速度 (数字为特征点序号)")
    a.grid(alpha=0.3)
    a = axs[0, 1]
    a.plot(t, h, lw=1.2, color="C3", label="全程")
    w = t <= t_pow
    a.plot(t[w], h[w], lw=1.4, color="C0", label="动力段 (前 %d s)" % t_pow)
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("高度 h (km)")
    a.set_title("(b) 高度时间历程")
    legend(a, loc="center right")
    a.grid(alpha=0.3)
    a = axs[1, 0]
    a.plot(t, v, lw=1.2)
    a.axhline(float(sim.R.v_circ), color="C3", lw=0.8, ls="--", label="500 km 圆轨道速度 %.1f m/s" % sim.R.v_circ)
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("惯性速度 V (m/s)")
    a.set_title("(c) 惯性速度时间历程")
    legend(a, loc="center right")
    a.grid(alpha=0.3)
    a = axs[1, 1]
    tu, gu = _uniq(t, T["THEfg[deg]"])
    wp = tu <= t_pow
    a.plot(tu[wp], gu[wp], lw=1.0, color="0.35", ls="--", label="弹道倾角 γ")
    a.plot(t[w], T["PHI[deg]"][w], lw=1.2, label="程序俯仰角 PHI")
    a.set_xlim(0.0, t_pow)
    a.set_ylim(-5.0, 100.0)
    mark_events(a, res, t_pow)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("角度 (°)")
    a.set_title("(d) 动力段的程序俯仰角与弹道倾角")
    legend(a, loc="center right")
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


def fig_loads(sim, res, az, path, rule, t_pow=400.0):
    """图: 动压-马赫数、攻角、过载、攻角变化率 (动力段), 含规则限值与跨声速窗口."""
    plt = plots.setup()
    _style(plt)
    T = tab(sim, res, az)
    t = T["T[s]"]
    w = t <= t_pow
    lo, hi = rule["ma_tr"]
    tr = (T["Ma"] >= lo) & (T["Ma"] <= hi)
    fig, axs = plt.subplots(2, 2, figsize=(FULL, 4.9))
    a = axs[0, 0]
    a.plot(T["Ma"][w], T["Q[kPa]"][w], lw=1.2)
    a.axhline(rule["qmax"] / 1e3, color="C3", lw=0.8, ls="--", label="限值 %g kPa" % (rule["qmax"] / 1e3))
    a.axvspan(lo, hi, color="0.85", alpha=0.6, label="跨声速窗口 Ma %g~%g" % (lo, hi))
    a.set_xlabel("马赫数 Ma")
    a.set_ylabel("动压 q (kPa)")
    a.set_title("(a) 动压 - 马赫数")
    legend(a, loc="upper right")                     # 峰在左边: 图例放右上角的空白处
    a.grid(alpha=0.3)
    a = axs[0, 1]
    a.plot(t[w], T["ALP[deg]"][w], lw=1.0, label="总攻角 α")
    a.axhline(rule["alp_max"], color="C3", lw=0.8, ls="--", label="其他段限值 %g°" % rule["alp_max"])
    if (tr & w).any():
        a.plot(t[tr & w], T["ALP[deg]"][tr & w], ".", ms=3.5, color="C1", label="跨声速段 (限值 %g°)" % rule["alp_tr"])
    a.set_ylim(-0.5, 9.6)
    mark_events(a, res, t_pow)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("总攻角 α (°)")
    a.set_title("(b) 攻角时间历程")
    legend(a, loc="upper center", ncol=3, bbox_to_anchor=(0.5, -0.27), fontsize=6.8)     # 图例放在横轴标签之下 (下面的 h_pad 给它留出位置)
    a.grid(alpha=0.3)
    a = axs[1, 0]
    a.plot(t[w], T["NX[g]"][w], lw=1.0, label="轴向过载 $n_x$")
    a.plot(t[w], np.abs(T["NY[g]"][w]), lw=1.0, label="法向过载 $|n_y|$")
    a.axhline(rule["nx1"], color="C3", lw=0.8, ls="--", label="一级限值 %g g" % rule["nx1"])
    a.axhline(rule["nx2"], color="C3", lw=0.8, ls=":", label="二级限值 %g g" % rule["nx2"])
    a.set_ylim(-0.5, 17.5)
    mark_events(a, res, t_pow)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("过载 (g)")
    a.set_title("(c) 过载时间历程")
    legend(a, loc="upper right", bbox_to_anchor=(1.0, 0.66), ncol=2, fontsize=6.6, columnspacing=0.8, handlelength=1.4)   # 两列, 夹在二级限值线与一级限值线之间
    a.grid(alpha=0.3)
    a = axs[1, 1]
    tu, au = _uniq(t, T["ALP[deg]"])
    rate = np.diff(au) / np.diff(tu)
    tt = 0.5 * (tu[1:] + tu[:-1])
    a.plot(tt[tt <= t_pow], rate[tt <= t_pow], lw=1.0, color="C2", label="攻角变化率 dα/dt (逐差)")
    a.axhline(rule["alp_rate"], color="C3", lw=0.8, ls="--", label="限值 ±%g°/s" % rule["alp_rate"])
    a.axhline(-rule["alp_rate"], color="C3", lw=0.8, ls="--")
    a.set_ylim(-6.0, 9.5)
    mark_events(a, res, t_pow)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("dα/dt (°/s)")
    a.set_title("(d) 攻角变化率")
    legend(a, loc="upper right", bbox_to_anchor=(1.0, 0.67), fontsize=6.8)                # 夹在限值线与曲线之间的空白处
    a.grid(alpha=0.3)
    fig.tight_layout(h_pad=3.4)
    return _save(fig, path)


def fig_mass_program(sim, res, az, path, t_pow=400.0):
    """图: (a) 质量时间历程 (全程); (b) 推力与秒流量 (动力段); (c) 程序角与节点 (动力段); (d) 滑行段的偏航程序 (参考方向随航程旋转, 越靠近 90 度航程转得越快).

    原先是上下两张图 (质量与推力、程序角), 分属相邻的两个小节; 并成一张 2×2 的图, 省出近半页.
    """
    plt = plots.setup()
    _style(plt)
    T = tab(sim, res, az)
    t = T["T[s]"]
    w = t <= t_pow
    fig, axs = plt.subplots(2, 2, figsize=(FULL, 4.0))
    a = axs[0, 0]
    a.plot(t, T["M[kg]"] / 1e3, lw=1.2)
    for no, e in enumerate(res.events, start=1):
        if e["dm"] > 0.0:
            a.annotate("%d: 抛离 %.0f t" % (no, e["dm"] / 1e3), (e["t"], e["y"][6] / 1e3), fontsize=6.5, color="0.25",
                       textcoords="offset points", xytext=(5, 3))
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("全箭质量 M (t)")
    a.set_title("(a) 质量时间历程 (载荷 %.1f kg)" % res.payload())
    a.grid(alpha=0.3)
    a = axs[0, 1]
    a.plot(t[w], T["P[kN]"][w] / 1e3, lw=1.2, color="C1", label="推力 P")
    a.set_ylabel("推力 P (MN)", color="C1")
    a2 = a.twinx()
    a2.plot(t[w], T["DM[kg/s]"][w] / 1e3, lw=1.0, color="C0", ls="--", label="秒流量")
    a2.set_ylabel("秒流量 (t/s)", color="C0")
    a.set_title("(b) 推力与秒流量 (动力段)")
    h1, l1 = a.get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, loc="center right", framealpha=0.95, edgecolor="0.65")
    mark_events(a, res, t_pow)
    a.set_xlabel("时间 t (s)")
    a.set_ylim(0.0, 8.2)
    a2.set_ylim(0.0, 2.6)
    a.grid(alpha=0.3)
    a = axs[1, 0]
    tu, gu = _uniq(t, T["THEfg[deg]"])
    wp = tu <= t_pow
    a.plot(tu[wp], gu[wp], lw=0.9, color="0.35", ls="--", label="弹道倾角 γ")
    a.plot(t[w], T["PHI[deg]"][w], lw=1.2, label="程序俯仰角 PHI")
    a.plot(t[w], T["PSI[deg]"][w], lw=1.2, label="程序偏航角 PSI")
    for row in design.program_table(res):
        if row[0] <= t_pow:
            a.plot(row[0], row[1], "o", ms=4.5, color="C0", mfc="white", mew=1.0)
            a.plot(row[0], row[2], "o", ms=4.5, color="C1", mfc="white", mew=1.0)
    a.set_ylim(-12.0, 112.0)
    a.set_xlim(0.0, t_pow)
    mark_events(a, res, t_pow)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("角度 (°)")
    a.set_title("(c) 程序角与节点 (空心圆)")
    legend(a, loc="center right")
    a.grid(alpha=0.3)
    a = axs[1, 1]
    psi_req, qn = frame_angles(res, az, sim.R.lat0, sim.R.lon0)
    wc = (t >= res.tl["seco1"]) & (t <= res.tl["tf"])
    a.plot(t[wc] - res.tl["seco1"], T["PSI[deg]"][wc], lw=1.2, label="程序偏航角 PSI")
    a.plot(t[wc] - res.tl["seco1"], psi_req[wc], lw=1.0, color="C2", ls="--", label="推力对准速度所需的偏航角")
    a.axvline(res.tl["restart"] - res.tl["seco1"], color="0.55", lw=0.5, ls=":")
    a.set_xlabel("自二级一次关机起的时间 (s)")
    a.set_ylabel("偏航角 (°)")
    a.set_title("(d) 滑行段: 参考方向随航程的旋转")
    legend(a, loc="lower left")
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


def frame_angles(res, az, lat, lon):
    """各记录行上, 推力要对准速度时偏航程序应取的值, 以及参考方向 (瞄准方向在当地水平面的投影) 的模."""
    r, v = res.y[:, :3], res.y[:, 3:6]
    f = r / np.linalg.norm(r, axis=1)[:, None]
    ea = np.array(geometry.aim_vector(az, lat, lon))
    q = ea - np.dot(f, ea)[:, None] * f
    qn = np.linalg.norm(q, axis=1)
    q = q / np.where(qn > 0, qn, 1.0)[:, None]
    s = np.cross(f, q)
    vh = v / np.linalg.norm(v, axis=1)[:, None]
    psi_req = np.degrees(np.arctan2(np.sum(vh * s, axis=1), np.sum(vh * q, axis=1)))
    return psi_req, qn


def fig_ground(sim, res, res_base, path):
    """图: 星下点轨迹 (优化方案与基准弹道), 地球固连系."""
    plt = plots.setup()
    _style(plt)
    fig, a = plt.subplots(figsize=(HALF, 2.6))
    lon, lat = geometry.subpoint(res_base.y[:, :3], res_base.t, sim.R.omega)
    a.plot(lon, lat, lw=1.1, color="0.5", ls="--", label="基准弹道")
    lon, lat = geometry.subpoint(res.y[:, :3], res.t, sim.R.omega)
    a.plot(lon, lat, lw=1.3, color="C0", label="优化方案")
    a.plot(sim.R.lon0, sim.R.lat0, "*", ms=10, color="C3", label="发射点")
    for no, e in enumerate(res.events, start=1):
        if e["name"] in (EV_MECO, EV_SECO1, EV_RESTART, EV_TF):
            p = geometry.subpoint(np.asarray(e["y"][:3], float)[None, :], np.array([e["t"]]), sim.R.omega)
            a.plot(float(p[0][0]), float(p[1][0]), "o", ms=4, color="C3")
            a.annotate(str(no), (float(p[0][0]), float(p[1][0])), fontsize=7, color="C3", textcoords="offset points", xytext=(5, -3))
    a.set_xlabel("地理经度 L (°E)")
    a.set_ylabel("地理纬度 B (°N)")
    a.set_title("星下点轨迹 (数字为特征点序号)")
    legend(a, loc="lower left", fontsize=6.8)
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


# ---------------------------------------------------------------- 对比、Pareto、弹道族
def fig_compare(sim, res, az, res_base, az_base, path):
    """图: 基准弹道与优化方案的对比 (高度-速度、高度、速度时间历程)."""
    plt = plots.setup()
    _style(plt)
    To, Tb = tab(sim, res, az), tab(sim, res_base, az_base)
    fig, axs = plt.subplots(1, 3, figsize=(FULL, 2.5))
    a = axs[0]
    a.plot(Tb["VI[m/s]"], Tb["Altitude[m]"] / 1e3, lw=1.1, color="0.45", ls="--", label="基准 (%.0f kg)" % res_base.payload())
    a.plot(To["VI[m/s]"], To["Altitude[m]"] / 1e3, lw=1.3, color="C3", label="优化 (%.0f kg)" % res.payload())
    a.set_xlabel("惯性速度 V (m/s)")
    a.set_ylabel("高度 h (km)")
    a.set_title("(a) 高度 - 速度")
    legend(a, loc="lower right", fontsize=6.8)
    a.grid(alpha=0.3)
    a = axs[1]
    a.plot(Tb["T[s]"], Tb["Altitude[m]"] / 1e3, lw=1.1, color="0.45", ls="--")
    a.plot(To["T[s]"], To["Altitude[m]"] / 1e3, lw=1.3, color="C3")
    mark_events(a, res, numbers=False)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("高度 h (km)")
    a.set_title("(b) 高度时间历程")
    a.grid(alpha=0.3)
    a = axs[2]
    a.plot(Tb["T[s]"], Tb["VI[m/s]"], lw=1.1, color="0.45", ls="--")
    a.plot(To["T[s]"], To["VI[m/s]"], lw=1.3, color="C3")
    mark_events(a, res, numbers=False)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("惯性速度 V (m/s)")
    a.set_title("(c) 惯性速度时间历程")
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


def load_candidates(cand_dir, feasible_only=False):
    """存档候选: 摘要列表 (摘要里带 tag, 即文件名)."""
    import json
    out = []
    for p in sorted(Path(cand_dir).glob("*.json")):
        c = json.loads(p.read_text(encoding="utf-8"))
        if feasible_only and not c.get("feasible"):
            continue
        c["tag"] = p.stem
        out.append(c)
    return out


def _family(cands):
    """延续路径上 (固定 tb1) 的可行候选, 按 tb1 排序."""
    good = [c for c in cands if c.get("feasible") and c.get("tl") and c.get("range")
            and (c["tag"].startswith("tb1_") or c["tag"] == "peak_free")]
    return sorted(good, key=lambda c: c["vector"]["tb1"])


def fig_pareto(cands, base, path, alt=None):
    """图: 载荷随入轨时刻 (Pareto 前沿): 延续路径与滑行时长网格上的全部可行候选.

    alt: 与基准弹道同时长的备选方案 dict(tf, payload); 给出时把它也标出来, 并在两个点旁注明入轨时刻
    (飞行时间口径的两个代表点: 选定方案与同时长备选, 决策记录 #12).
    """
    plt = plots.setup()
    _style(plt)
    good = [c for c in cands if c.get("feasible") and c.get("tl")]
    fam = sorted(_family(cands), key=lambda c: c["tl"]["tf"])
    grid = sorted((c for c in good if c["tag"].startswith("tcoast_")), key=lambda c: c["tl"]["tf"])
    fig, a = plt.subplots(figsize=(HALF, 2.6))
    a.plot([c["tl"]["tf"] for c in grid], [c["payload_fine"] for c in grid], "s", ms=3.5, color="0.55", label="滑行时长网格")
    a.plot([c["tl"]["tf"] for c in fam], [c["payload_fine"] for c in fam], "o-", ms=4, lw=1.0, label="点火时长延续路径")
    peak = max(good, key=lambda c: c["payload_fine"])
    a.plot(peak["tl"]["tf"], peak["payload_fine"], "*", ms=12, color="C3", label="选定方案 %.1f kg" % peak["payload_fine"])
    a.plot(base["tf"], base["payload"], "D", ms=5, color="0.2", label="基准弹道 %.1f kg" % base["payload"])
    if alt:
        a.plot(alt["tf"], alt["payload"], "p", ms=8, color="C2", label="同时长备选方案 %.1f kg" % alt["payload"])
        a.annotate("入轨 %.1f s" % alt["tf"], (alt["tf"], alt["payload"]), fontsize=6.5, color="C2", ha="right",
                   textcoords="offset points", xytext=(-9, 10))
        a.annotate("入轨 %.1f s" % peak["tl"]["tf"], (peak["tl"]["tf"], peak["payload_fine"]), fontsize=6.5, color="C3", ha="right",
                   textcoords="offset points", xytext=(-10, -17))
    a.set_xlim(380.0, 1720.0)
    a.set_ylim(4800.0, 10600.0)
    a.set_xlabel("入轨时刻 $t_f$ (s)")
    a.set_ylabel("有效载荷 (kg)")
    a.set_title("载荷 - 入轨时刻 (可行候选)")
    legend(a, loc="lower right", fontsize=6.8)
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


def fig_family(cands, path, limit_deg=89.5):
    """图: 沿二级一次点火时长延续时的载荷, 与二次点火处的航程角 (参考系奇异点在 90 度)."""
    plt = plots.setup()
    _style(plt)
    good = _family(cands)
    tb = [c["vector"]["tb1"] for c in good]
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.5))
    a = axs[0]
    a.plot(tb, [c["payload_fine"] for c in good], "o-", ms=4, lw=1.0)
    a.set_xlabel("二级一次点火时长 $t_{b1}$ (s)")
    a.set_ylabel("有效载荷 (kg)")
    a.set_title("(a) 载荷随一次点火时长 (固定 $t_{b1}$ 的最优解)")
    a.grid(alpha=0.3)
    a = axs[1]
    a.plot(tb, [c["range"]["restart"] for c in good], "o-", ms=4, lw=1.0, label="二次点火处")
    a.plot(tb, [c["range"]["tf"] for c in good], "s--", ms=3.5, lw=0.9, color="C1", label="入轨点")
    a.axhline(90.0, color="C3", lw=1.0, label="参考系奇异点 (90°)")
    a.axhline(limit_deg, color="C3", lw=0.8, ls=":", label="取值上限 %.1f°" % limit_deg)
    a.set_ylim(20.0, 96.0)
    a.set_xlabel("二级一次点火时长 $t_{b1}$ (s)")
    a.set_ylabel("航程角 (°)")
    a.set_title("(b) 二次点火离发射点的航程角")
    legend(a, loc="center left", bbox_to_anchor=(0.0, 0.70), fontsize=6.8)     # 放在曲线上方、90 度线下方的空当里
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


# ---------------------------------------------------------------- 损失分解、灵敏度、拓展模块
LOSS_TICK = ["理想\n增量", "重力\n损失", "转向\n损失", "气动\n损失"]              # 损失分解图的横轴标签 (两行)
PHASE_TICK = ["一级\n动力段", "级间\n滑行段", "一次\n点火段", "二级\n滑行段", "二次\n点火段"]


def _bars(a, x, groups, fmt="%.0f", fs=6.5):
    """分组柱状图, 柱顶标数值 (负值标在下方), 并给顶部留出标注的空间."""
    wd = 0.8 / len(groups)
    for i, (vals, lab, col) in enumerate(groups):
        bars = a.bar(x + (i - 0.5 * (len(groups) - 1)) * wd, vals, wd, color=col, label=lab)
        for b, val in zip(bars, vals):
            a.text(b.get_x() + b.get_width() / 2, val, fmt % val, ha="center", va="bottom" if val >= 0 else "top", fontsize=fs)
    lo, hi = min([0.0] + [v for vals, _, _ in groups for v in vals]), max([0.0] + [v for vals, _, _ in groups for v in vals])
    a.set_ylim(lo - (0.12 * (hi - lo) if lo < 0.0 else 0.0), hi * 1.14)      # 负值很小也要给下方留出标注的位置


def fig_loss(loss, path):
    """图: 损失分解对比 (基准弹道 / 优化方案): 合计与各飞行段的重力损失."""
    plt = plots.setup()
    _style(plt)
    keys = ("ideal", "gravity", "steer", "aero")
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.5))
    a = axs[0]
    _bars(a, np.arange(len(keys)), [([loss["baseline"]["total"][k] for k in keys], "基准弹道", "0.6"),
                                    ([loss["optimized"]["total"][k] for k in keys], "优化方案", "C3")])
    a.set_xticks(np.arange(len(keys)))
    a.set_xticklabels(LOSS_TICK, fontsize=7.5)
    a.set_ylabel("速度增量 / 损失 (m/s)")
    a.set_title("(a) 惯性速度口径的分解 (合计)")
    legend(a, loc="upper right")
    a.grid(alpha=0.3, axis="y")
    a = axs[1]
    wins = analysis.WINDOWS
    _bars(a, np.arange(len(wins)), [([loss["baseline"]["phases"][w]["gravity"] for w in wins], "基准弹道", "0.6"),
                                    ([loss["optimized"]["phases"][w]["gravity"] for w in wins], "优化方案", "C3")])
    a.axhline(0.0, color="k", lw=0.6)
    a.set_xticks(np.arange(len(wins)))
    a.set_xticklabels(PHASE_TICK, fontsize=7.2)
    a.set_ylabel("重力损失 (m/s)")
    a.set_title("(b) 各飞行段的重力损失")
    legend(a, loc="upper left", fontsize=6.8)
    a.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    return _save(fig, path)


def fig_sensitivity(sens, path):
    """图: 重新优化口径的灵敏度 (相对名义情形的载荷变化), 一阶口径的估计叠画成空心圆.

    名义情形与 "限值同时收紧" 的三个情形 (robust.COST_PREFIX, 报告 8.5 节单独列表) 不画."""
    plt = plots.setup()
    _style(plt)
    rows = [r for r in sens["resolved"] if not r["case"].startswith(("名义", robust.COST_PREFIX))]
    first = {r["case"]: r for r in sens["first_order"]}
    ref = next(r["payload_fine"] for r in sens["resolved"] if r["case"].startswith("名义"))
    labels = [r["case"] for r in rows][::-1]
    vals = [r["payload_fine"] - ref for r in rows][::-1]
    flags = ["，".join(p for p in (("不可行" if not r["feasible"] else ""), ("超出规则限值" if r.get("over_rule") else "")) if p)
             for r in rows][::-1]
    cols = ["C3" if (r["feasible"] and not r.get("over_rule")) else "0.65" for r in rows][::-1]
    fig, a = plt.subplots(figsize=(FULL, 0.215 * len(rows) + 1.05))
    y = np.arange(len(rows))
    a.barh(y, vals, color=cols, height=0.62)
    lo, hi = min(vals + [0.0]), max(vals + [0.0])
    span = hi - lo
    for k, (r, val, fl) in enumerate(zip(rows[::-1], vals, flags)):
        fo_v = None
        if r["case"] in first and first[r["case"]]["trim_res"] < 1e-2:
            fo_v = first[r["case"]]["payload_fine"] - sens["payload_start"]
            a.plot(fo_v, k, "o", mfc="none", mec="C0", ms=4.5, mew=1.1)
        edge = max(val, fo_v if fo_v is not None else val) if val >= 0 else min(val, fo_v if fo_v is not None else val)
        num = "%+.1f" % val
        if float(num) == 0.0:
            num = num[1:]                                                  # 不写负零
        a.text(edge + (0.03 * span if val >= 0 else -0.03 * span), k, num + (("  (" + fl + ")") if fl else ""),
               va="center", ha="left" if val >= 0 else "right", fontsize=6.8)
    a.axvline(0.0, color="k", lw=0.6)
    a.set_yticks(y)
    a.set_yticklabels(labels, fontsize=7.5)
    a.set_ylim(-0.7, len(rows) - 0.3)
    a.set_xlim(lo - 0.62 * span, hi + 0.52 * span)
    a.set_xlabel("相对名义情形的载荷变化 (kg)")
    a.set_title("灵敏度 (固定 $t_{b1}$ 重新优化; 空心圆为一阶估计; 灰色为不可行或超出规则限值)")
    a.grid(alpha=0.3, axis="x")
    fig.tight_layout()
    return _save(fig, path)


def fig_layouts(path, path_csv, main="P8Y2"):
    """图: 节点数敏感性 (同一 $t_{b1}$ 下各布局的最大载荷)."""
    plt = plots.setup()
    _style(plt)
    rows = [r for r in csv.DictReader(open(path_csv, encoding="utf-8")) if r["feasible"] == "True"]
    fig, a = plt.subplots(figsize=(HALF, 2.6))
    for with_yaw, lab, col, mk in ((False, "不用偏航", "0.5", "s"), (True, "用偏航", "C0", "o")):
        pts = sorted((int(r["n_phi"]), float(r["payload"]), r["layout"]) for r in rows if (int(r["n_psi"]) > 0) == with_yaw)
        a.plot([p[0] for p in pts], [p[1] for p in pts], mk + "-", ms=4.5, lw=0.9, color=col, label=lab)
        for j, (n, pay, name) in enumerate(pts):
            dx, dy = ((5, 5) if j % 2 == 0 else (5, -11)) if with_yaw else (-6, -11)   # 带偏航的各点标签上下错开
            a.annotate(name, (n, pay), fontsize=6.3, color=col, textcoords="offset points", xytext=(dx, dy))
    main_row = next((r for r in rows if r["layout"] == main), None)
    if main_row:
        a.plot(int(main_row["n_phi"]), float(main_row["payload"]), "*", ms=13, color="C3", label="选定布局 %s" % main)
    a.set_xlabel("俯仰通道折点数 (个)")
    a.set_ylabel("有效载荷 (kg)")
    a.set_title("节点数敏感性 (同一一次点火时长)")
    legend(a, loc="lower right", fontsize=6.8)
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


def fig_j2_recovery(j2, rec, path, tol):
    """图: J2 精化 (设计不变时的终端偏差占规则容差的比例) 与 回收预留 (载荷损失)."""
    plt = plots.setup()
    _style(plt)
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.5))
    a = axs[0]
    keys = ("dh", "dv", "dgamma", "dinc")
    names = ("高度", "速度", "弹道倾角", "轨道倾角")
    _bars(a, np.arange(len(keys)), [([abs(j2["baseline"]["deviation"][k]) / tol[k] * 100.0 for k in keys], "基准弹道", "0.6"),
                                    ([abs(j2["final"]["deviation"][k]) / tol[k] * 100.0 for k in keys], "优化方案", "C3")], fmt="%.2f")
    a.axhline(100.0, color="C3", lw=0.8, ls="--", label="规则容差 (100%)")
    a.set_xticks(np.arange(len(keys)))
    a.set_xticklabels(names)
    a.set_ylabel("终端偏差 / 规则容差 (%)")
    a.set_title("(a) 计入 J2、设计不变时的入轨偏差")
    legend(a, loc="upper left", fontsize=6.5)
    a.grid(alpha=0.3, axis="y")
    a = axs[1]
    dv = [0.0] + [r["dv"] for r in rec["rows"]]
    pay = [rec["start"]] + [r["payload_fine"] for r in rec["rows"]]
    a.plot(dv, pay, "o-", ms=4.5, lw=1.1)
    for x_, y_ in zip(dv[1:], pay[1:]):
        last = x_ == max(dv)                                               # 末点的标注放到左上, 免得伸出坐标框
        a.annotate("%.1f kg" % y_, (x_, y_), fontsize=6.8, textcoords="offset points", xytext=(-4 if last else 4, 4), ha="right" if last else "left")
        a.set_xlabel("一级回收预留 Δv (m/s)")
        a.set_ylabel("有效载荷 (kg)")
        a.set_title("(b) 一级留出回收推进剂后的载荷")
        a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


# ---------------------------------------------------------------- 风扰动 (拓展模块 2)
WIND_TICK = ["动压", "跨声速\n攻角", "攻角\n大气段", "攻角\n真空段", "一级\n轴向\n过载", "二级\n轴向\n过载", "法向\n过载", "攻角\n变化率"]
WIND_KEYS = ("qmax", "alp_tr", "alp_atm", "alp_vac", "nx1", "nx2", "nymax", "alp_rate")
CASE_CN = dict(full="全额风", random="只含随机部分")
CASE_COL = dict(full="0.45", random="C0")


def fig_wind_profile(mc, path, h_max=50.0):
    """图: 风场示例. (a) 水平风速随高度: 平均风廓线、样本均值 ± 1σ 与几个样本; (b) 名义弹道沿程所见的顺航向与侧向风."""
    plt = plots.setup()
    _style(plt)
    W = mc["wind"]
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.8))
    a = axs[0]
    hk = np.array(W["profile_grid_km"])
    keep = hk <= h_max
    mean, std = np.array(W["speed_mean"]), np.array(W["speed_std"])
    for ex in W["examples"]:
        a.plot(np.hypot(np.array(ex[0]), np.array(ex[1]))[keep], hk[keep], lw=0.6, color="0.72")
    a.fill_betweenx(hk[keep], (mean - std)[keep], (mean + std)[keep], color="C0", alpha=0.18)
    a.plot(mean[keep], hk[keep], lw=1.4, color="C0", label="样本风速的均值 ± 1σ")
    tab = np.array(mc["model"]["mean_profile"])
    keep_t = tab[:, 0] <= h_max
    a.plot(tab[keep_t, 1], tab[keep_t, 0], lw=0.9, ls=":", color="k", label="申报的平均风廓线")
    a.plot([], [], lw=0.6, color="0.72", label="%d 个样本" % len(W["examples"]))
    a.set_xlabel("水平风速 (m/s)")
    a.set_ylabel("高度 h (km)")
    a.set_title("(a) 水平风随高度 (86 km 以上为 0)")
    legend(a, loc="lower right", fontsize=6.3)
    a.grid(alpha=0.3)
    a = axs[1]
    t = np.array(W["track_t"])
    for key, col in (("along", "C0"), ("cross", "C1")):
        m, s = np.array(W[key + "_mean"]), np.array(W[key + "_std"])
        a.fill_between(t, m - s, m + s, color=col, alpha=0.2)
        a.plot(t, W[key + "_mean_only"], color=col, ls="--", lw=0.9)
    a.fill_between([], [], [], color="C0", alpha=0.2, label="顺航向 (顺风为正): 均值 ± 1σ")
    a.fill_between([], [], [], color="C1", alpha=0.2, label="侧向 (航向左侧为正): 均值 ± 1σ")
    a.plot([], [], color="0.3", ls="--", lw=0.9, label="只有平均风")
    a.axhline(0.0, color="k", lw=0.5)
    for kk in W["key_times"].values():
        a.axvline(kk["t"], color="0.5", lw=0.6, ls=":")
    a.set_ylim(min(np.array(W["cross_mean"]) - np.array(W["cross_std"])) - 3.0, max(np.array(W["along_mean"]) + np.array(W["along_std"])) + 12.0)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("风速分量 (m/s)")
    a.set_title("(b) 名义弹道沿程所见的风 (点线: 特征时刻)")
    legend(a, loc="upper right", fontsize=6.3)
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


def fig_wind_dispersion(mc, path):
    """图: 终端散布. (a) 高度-速度平面; (b) 弹道倾角-轨道倾角平面; (c) 入轨高度偏差的分布."""
    plt = plots.setup()
    _style(plt)
    F, Rd, mo, tol = mc["cases"]["full"], mc["cases"]["random"], mc["mean_only"], mc["tolerance"]

    def col(case, i):
        return np.array([s[i] for s in case["samples"]])

    fig, axs = plt.subplots(1, 3, figsize=(FULL, 2.5))
    a = axs[0]
    a.plot(col(Rd, 0) / 1e3, col(Rd, 1), ".", ms=2.2, color=CASE_COL["random"], alpha=0.55, label=CASE_CN["random"])
    a.plot(col(F, 0) / 1e3, col(F, 1), ".", ms=2.2, color=CASE_COL["full"], alpha=0.55, label=CASE_CN["full"])
    a.plot(mo["dev"]["dh"] / 1e3, mo["dev"]["dv"], "*", ms=9, color="C3", label="只有平均风")
    for x in (-tol["dh"], tol["dh"]):
        a.axvline(x / 1e3, color="C3", lw=0.7, ls="--")
    a.set_xlabel("入轨高度偏差 Δh (km)")
    a.set_ylabel("入轨速度偏差 ΔV (m/s)")
    a.set_title("(a) 高度 - 速度")
    legend(a, loc="upper left", fontsize=6.3)
    a.grid(alpha=0.3)
    a = axs[1]
    a.plot(col(Rd, 3), col(Rd, 2), ".", ms=2.2, color=CASE_COL["random"], alpha=0.55)
    a.plot(col(F, 3), col(F, 2), ".", ms=2.2, color=CASE_COL["full"], alpha=0.55)
    a.plot(mo["dev"]["dinc"], mo["dev"]["dgamma"], "*", ms=9, color="C3")
    a.add_patch(plt.Rectangle((-tol["dinc"], -tol["dgamma"]), 2 * tol["dinc"], 2 * tol["dgamma"], fill=False, ec="C3", lw=0.7, ls="--"))
    a.set_xlim(-tol["dinc"] * 1.12, tol["dinc"] * 1.12)
    a.set_ylim(-tol["dgamma"] * 1.12, tol["dgamma"] * 1.12)
    a.set_xlabel("轨道倾角偏差 Δi (°)")
    a.set_ylabel("弹道倾角偏差 Δγ (°)")
    a.set_title("(b) 弹道倾角 - 轨道倾角")
    a.grid(alpha=0.3)
    a = axs[2]
    lo, hi = min(col(Rd, 0).min(), -tol["dh"]), max(col(F, 0).max(), col(Rd, 0).max(), tol["dh"])
    bins = np.linspace(lo, hi, 41)
    a.hist(col(F, 0) / 1e3, bins=bins / 1e3, color=CASE_COL["full"], alpha=0.9, label=CASE_CN["full"])
    a.hist(col(Rd, 0) / 1e3, bins=bins / 1e3, color=CASE_COL["random"], alpha=0.55, label=CASE_CN["random"])
    for x in (-tol["dh"], tol["dh"]):
        a.axvline(x / 1e3, color="C3", lw=0.7, ls="--")
    a.set_xlabel("入轨高度偏差 Δh (km)")
    a.set_ylabel("样本数")
    a.set_title("(c) 高度偏差的分布")
    legend(a, loc="upper left", fontsize=6.3)
    a.grid(alpha=0.3, axis="y")
    fig.tight_layout()
    return _save(fig, path)


def fig_wind_violation(mc, path):
    """图: 约束越界. (a) 各约束的越界概率; (b) 各约束的峰值相对限值的偏差 (越界为正): 1% 与 99% 分位、最大值、名义值."""
    plt = plots.setup()
    _style(plt)
    p0, x = mc["nominal"]["peaks"], np.arange(len(WIND_KEYS))
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.8), gridspec_kw=dict(width_ratios=(1.2, 1.1)))
    a = axs[0]
    wd = 0.38
    for i, case in enumerate(("full", "random")):
        p = np.array([100.0 * mc["cases"][case]["constraints"][k]["p_violation"] for k in WIND_KEYS])
        bars = a.bar(x + (i - 0.5) * 0.8, p, wd, color=CASE_COL[case], label=CASE_CN[case])
        for b, v in zip(bars, p):
            if v >= 0.5:
                a.text(b.get_x() + 0.5 * b.get_width(), v + 1.5, "%.0f" % v if v >= 9.95 else "%.1f" % v, ha="center", va="bottom", fontsize=6.0)
            elif v > 0.0:
                a.text(b.get_x() + 0.5 * b.get_width(), v + 1.5, "<0.5", ha="center", va="bottom", fontsize=6.0)
    a.set_xticks(x)
    a.set_xticklabels(WIND_TICK, fontsize=6.6)
    a.set_ylim(0.0, 108.0)
    a.set_ylabel("越界概率 (%)")
    a.set_title("(a) 各约束的越界概率 (%d 个样本)" % mc["model"]["n"])
    legend(a, loc="upper right", fontsize=6.5)
    a.grid(alpha=0.3, axis="y")
    a = axs[1]
    y = np.arange(len(WIND_KEYS))[::-1]
    for case in ("full", "random"):
        c = mc["cases"][case]["constraints"]
        lo = np.array([100.0 * (c[k]["p01"] / c[k]["limit"] - 1.0) for k in WIND_KEYS])
        hi = np.array([100.0 * (c[k]["max"] / c[k]["limit"] - 1.0) for k in WIND_KEYS])
        p99 = np.array([100.0 * (c[k]["p99"] / c[k]["limit"] - 1.0) for k in WIND_KEYS])
        off = 0.17 if case == "full" else -0.17
        a.hlines(y + off, lo, hi, color=CASE_COL[case], lw=1.6, label=CASE_CN[case] + ": 1% 分位 ~ 最大")
        a.plot(lo, y + off, "o", ms=3.4, mfc="white", color=CASE_COL[case])
        a.plot(p99, y + off, "o", ms=3.6, color=CASE_COL[case], label=CASE_CN[case] + ": 99% 分位")
    nom = np.array([100.0 * (p0[k] / mc["tolerance"][k] - 1.0) for k in WIND_KEYS])
    a.plot(nom, y, "D", ms=4.2, color="k", label="无风的名义弹道")
    a.axvline(0.0, color="C3", lw=0.8, ls="--")
    a.set_yticks(y)
    a.set_yticklabels([t.replace("\n", "") for t in WIND_TICK], fontsize=7.2)
    a.set_xlabel("峰值相对限值的偏差 (%), 越界为正")
    a.set_title("(b) 峰值相对限值的偏差")
    legend(a, loc="lower left", fontsize=6.3)
    a.grid(alpha=0.3, axis="x")
    fig.tight_layout()
    return _save(fig, path)


# ---------------------------------------------------------------- 鲁棒设计权衡 (报告 8.5 节)
def fig_robust_trade(margin, mc, mcr, path, mcr1=None):
    """图: 风致越界概率随名义裕度的变化 (只含随机部分; 加性假设), 选定方案与风鲁棒备选方案两个点.

    横轴是名义峰值相对规则限值的裕度, 纵轴是把越界概率压到那么低的概率 (results/analysis/robust_margin.json 的 curve).
    两种峰值口径各一条线; 两个设计点的横坐标是该口径下的名义裕度, 纵坐标是该口径下打靶得到的越界概率 (实心: 表列口径, 空心: 积分器口径).
    mcr 是风鲁棒备选方案的打靶结果, mcr1 是第一次迭代设计的打靶 (空心菱形; 加性假设不成立时才有); 没有时只画选定方案.
    """
    plt = plots.setup()
    _style(plt)
    req = margin["chosen"]["0.95"]
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.7))
    for a, key, title in zip(axs, ("qmax", "alp_tr"), ("(a) 动压", "(b) 跨声速攻角")):
        for pk, col, ls in (("peaks", "C0", "-"), ("peaks_integrator", "C1", "--")):
            c = margin["curve"][pk][key]
            a.plot(c["margin"], c["p"], color=col, ls=ls, lw=1.2, label=("traj 表列口径" if pk == "peaks" else "积分器口径") + " (逐样本分位数)")
        x_max = 100.0 * req[key]["frac"]
        for name, m, mk, col in (("选定方案", mc, "*", "C3"), ("第一次迭代的设计", mcr1, "D", "0.35"), ("风鲁棒备选方案", mcr, "D", "C2")):
            if m is None:
                continue
            for pk, sk, fill in (("peaks", "constraints", col), ("peaks_integrator", "constraints_integrator", "white")):
                if key not in m["cases"]["random"][pk]:
                    continue
                c = m["cases"]["random"][sk][key]
                x_pt = 100.0 * (1.0 - c["nominal"] / c["limit"])          # 该口径下这个设计的名义裕度
                x_max = max(x_max, x_pt)
                a.plot(x_pt, 100.0 * c["p_violation"], mk, ms=9.5 if mk == "*" else 5.5, ls="none",
                       color=col, mfc=fill, mew=1.1, label=name if pk == "peaks" else None, zorder=5)
        a.axvline(100.0 * req[key]["frac"], color="0.45", lw=0.7, ls=":", label="所需裕度 (95% 不越界)")
        a.axhline(5.0, color="C3", lw=0.7, ls="--", label="目标: 越界概率 5%")
        a.set_xlim(0.0, 1.12 * max(x_max, max(margin["curve"]["peaks"][key]["margin"]) * 0.4))     # 横轴盖住全部设计点
        a.set_ylim(0.0, 72.0)
        a.set_title(title)
        a.set_xlabel("名义裕度 (规则限值的 %)")
        a.set_ylabel("越界概率 (%)")
        a.grid(alpha=0.3)
    h, l = axs[1].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=6.6, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=(0.0, 0.10, 1.0, 1.0))
    return _save(fig, path)


# ---------------------------------------------------------------- 分离体落点 (拓展模块 4)
IMP_MARK = dict(vacuum=("o", "C3"), alpha0=("s", "C0"), alpha12=("^", "C1"), tumbling=("D", "C2"))


def _great_circle(lat0, lon0, lat1, lon1, n=120):
    """两点之间的大圆 (球面线性插值) -> 经度、纬度数组."""
    a, b = (math.radians(lat0), math.radians(lon0)), (math.radians(lat1), math.radians(lon1))
    v0 = np.array([math.cos(a[0]) * math.cos(a[1]), math.cos(a[0]) * math.sin(a[1]), math.sin(a[0])])
    v1 = np.array([math.cos(b[0]) * math.cos(b[1]), math.cos(b[0]) * math.sin(b[1]), math.sin(b[0])])
    om = math.acos(max(-1.0, min(1.0, float(np.dot(v0, v1)))))
    t = np.linspace(0.0, 1.0, n)[:, None]
    v = (np.sin((1.0 - t) * om) * v0 + np.sin(t * om) * v1) / math.sin(om)
    return np.degrees(np.arctan2(v[:, 1], v[:, 0])), np.degrees(np.arcsin(v[:, 2]))


def fig_impact(im, rings, path):
    """图: 一子级落点. (a) 区域图: 海岸线、发射点、四种气动口径的落点与两者之间的大圆; (b) 标称落点处的散布 (样本与 1σ、3σ 椭圆)."""
    from matplotlib.path import Path as MPath
    from matplotlib.patches import Ellipse, PathPatch
    plt = plots.setup()
    _style(plt)
    src, nom, disp = im["source"], im["nominal"], im["dispersion"]
    W_IN, H_IN = FULL, 3.2
    fig = plt.figure(figsize=(W_IN, H_IN))
    lons = [nom[m]["lon"] for m in nom] + [src["lon0"]]
    lats = [nom[m]["lat"] for m in nom] + [src["lat0"]]
    x0, x1 = math.floor(min(lons)) - 1.0, math.ceil(max(lons)) + 2.0
    y0, y1 = math.floor(min(lats)) - 1.0, math.ceil(max(lats)) + 0.5
    h_a = 2.45 / H_IN                                      # (a) 的坐标框: 高 2.45 英寸, 宽按同样的经纬度间隔画成同样的距离来定
    w_a = h_a * H_IN * (x1 - x0) * math.cos(math.radians(0.5 * (y0 + y1))) / (y1 - y0) / W_IN
    a = fig.add_axes([0.085, 0.17, w_a, h_a])
    if rings:                                              # 陆地: 全部闭合环合成一条复合路径, 外轮廓与湖泊 (走向相反) 按非零环绕规则填充
        verts, codes = [], []
        for r in rings:
            verts.extend(map(tuple, r))
            codes.extend([MPath.MOVETO] + [MPath.LINETO] * (len(r) - 1))
        a.add_patch(PathPatch(MPath(np.array(verts), codes), facecolor="#eee6d8", edgecolor="0.4", lw=0.5, zorder=1))
    glon, glat = _great_circle(src["lat0"], src["lon0"], nom["vacuum"]["lat"], nom["vacuum"]["lon"])
    a.plot(glon, glat, lw=0.8, ls="--", color="0.45", zorder=2)
    a.annotate("发射点到落点的大圆", (float(glon[len(glon) // 3]), float(glat[len(glat) // 3])), fontsize=6.3, color="0.3", rotation=33, ha="center", va="bottom")
    a.plot(src["lon0"], src["lat0"], "*", ms=11, color="C3", mec="k", mew=0.4, ls="none", zorder=5)
    a.annotate("发射点 (海阳)", (src["lon0"], src["lat0"]), fontsize=6.8, xytext=(5, -9), textcoords="offset points")
    for i, m in enumerate(nom):
        mk, col = IMP_MARK[m]
        a.plot(nom[m]["lon"], nom[m]["lat"], mk, ms=5.5, color=col, ls="none", zorder=6)
        a.annotate("%s %.1f km" % (MODE_CN[m], nom[m]["ground_km"]), (nom[m]["lon"], nom[m]["lat"]), fontsize=6.3, color=col,
                   xytext=(9, 13 - 11 * i), textcoords="offset points")
    a.set_xlim(x0, x1)
    a.set_ylim(y0, y1)
    a.set_aspect(1.0 / math.cos(math.radians(0.5 * (y0 + y1))))
    a.set_xlabel("地理经度 (°E)")
    a.set_ylabel("地理纬度 (°N)")
    a.set_title("(a) 一子级落点: 东经 %g~%g°、北纬 %g~%g°" % (x0, x1, y0, y1))
    a.grid(alpha=0.3, lw=0.4)
    a = fig.add_axes([0.085 + w_a + 0.125, 0.17, 2.2 / W_IN, 2.2 / H_IN])
    for m in nom:
        S = np.array(disp[m]["samples"])
        a.plot(S[:, 1], S[:, 0], ".", ms=2.0, color=IMP_MARK[m][1], alpha=0.5, label="%s (σ %.2f km)" % (MODE_CN[m], disp[m]["sigma_km"][0]))
    e = disp["tumbling"]["ellipse"]
    for k, lw in ((1.0, 1.0), (3.0, 0.8)):
        a.add_patch(Ellipse((0.0, 0.0), 2.0 * k * e["b_km"], 2.0 * k * e["a_km"], angle=-e["angle_deg"], fill=False, ec="C2", lw=lw,
                            ls="-" if k == 1.0 else "--", label="翻滚等效口径的 %dσ 椭圆" % int(k)))
    a.plot(0.0, 0.0, "+", ms=7, color="k", mew=1.0)
    lim = 1.15 * max(3.0 * e["a_km"], disp["tumbling"]["max_km"])
    a.set_xlim(-lim, lim)
    a.set_ylim(-lim, 2.4 * lim)                      # 上方留出一块放图例
    a.set_aspect("equal")
    a.set_xlabel("横向偏差 (km)")
    a.set_ylabel("纵向偏差 (km)")
    a.set_title("(b) 落点散布 (%d 个样本)" % disp["tumbling"]["n"])
    legend(a, loc="upper left", fontsize=6.0)
    a.grid(alpha=0.3)
    return _save(fig, path)
