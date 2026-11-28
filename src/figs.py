"""报告用图 (中文标注). 每张图由仿真结果或 results/ 下的文件直接生成, 图上的数字不手填.

所有函数都返回图片路径; 图片宽度统一 (FULL 约 A4 正文宽, HALF 为其一半), 便于排版.
飞行特征点用序号标注, 序号与飞行特征点表 (表 3-5) 的 No 一致.
"""
import csv
from pathlib import Path

import numpy as np

from . import analysis, columns, design, geometry, plots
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
    fig, axs = plt.subplots(2, 2, figsize=(FULL, 4.9))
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
    fig, axs = plt.subplots(2, 2, figsize=(FULL, 5.3))
    a = axs[0, 0]
    a.plot(T["Ma"][w], T["Q[kPa]"][w], lw=1.2)
    a.axhline(rule["qmax"] / 1e3, color="C3", lw=0.8, ls="--", label="限值 %g kPa" % (rule["qmax"] / 1e3))
    a.axvspan(lo, hi, color="0.85", alpha=0.6, label="跨声速窗口 Ma %g~%g" % (lo, hi))
    a.set_xlabel("马赫数 Ma")
    a.set_ylabel("动压 q (kPa)")
    a.set_title("(a) 动压 - 马赫数")
    legend(a, loc="upper center")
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
    legend(a, loc="upper center", ncol=3, bbox_to_anchor=(0.5, -0.2))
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
    legend(a, loc="center right", ncol=1, fontsize=7.0)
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
    legend(a, loc="upper right")
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


def fig_mass_thrust(sim, res, az, path, t_pow=400.0):
    """图: 质量时间历程 (全程) 与 推力、秒流量 (动力段)."""
    plt = plots.setup()
    _style(plt)
    T = tab(sim, res, az)
    t = T["T[s]"]
    w = t <= t_pow
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.5))
    a = axs[0]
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
    a = axs[1]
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


def fig_program(sim, res, az, path, t_pow=400.0):
    """图: 程序角节点 (动力段) 与 滑行段的偏航程序 (参考方向随航程旋转, 越靠近 90 度航程转得越快)."""
    plt = plots.setup()
    _style(plt)
    T = tab(sim, res, az)
    t = T["T[s]"]
    w = t <= t_pow
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.7))
    a = axs[0]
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
    a.set_title("(a) 程序角与节点 (空心圆)")
    legend(a, loc="center right")
    a.grid(alpha=0.3)
    a = axs[1]
    psi_req, qn = frame_angles(res, az, sim.R.lat0, sim.R.lon0)
    wc = (t >= res.tl["seco1"]) & (t <= res.tl["tf"])
    a.plot(t[wc] - res.tl["seco1"], T["PSI[deg]"][wc], lw=1.2, label="程序偏航角 PSI")
    a.plot(t[wc] - res.tl["seco1"], psi_req[wc], lw=1.0, color="C2", ls="--", label="推力对准速度所需的偏航角")
    a.axvline(res.tl["restart"] - res.tl["seco1"], color="0.55", lw=0.5, ls=":")
    a.set_xlabel("自二级一次关机起的时间 (s)")
    a.set_ylabel("偏航角 (°)")
    a.set_title("(b) 滑行段: 参考方向随航程的旋转")
    legend(a, loc="lower left")
    a.grid(alpha=0.3)
    fig.tight_layout()
    return _save(fig, path)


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
        a.plot(alt["tf"], alt["payload"], "p", ms=8, color="C2", label="与基准同时长 %.1f kg" % alt["payload"])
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
    """图: 重新优化口径的灵敏度 (相对名义情形的载荷变化), 一阶口径的估计叠画成空心圆."""
    plt = plots.setup()
    _style(plt)
    rows = [r for r in sens["resolved"] if not r["case"].startswith("名义")]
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
