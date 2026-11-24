"""结果图表 (中文标注). 所有图都由仿真结果直接生成, 不手填数字.

字体: 优先用系统里的 PingFang SC, 退到 Heiti SC / Source Han Sans SC; 关掉 axes.unicode_minus 以免负号显示成方框.
"""
import math

import numpy as np

from . import columns
from .simulate import EV_IGN, EV_MECO, EV_RESTART, EV_SECO1, EV_TF

EVENT_MARK = {"一级关机": "MECO", "级间分离": "级间分离", "二级一次点火": "二级点火", "抛整流罩": "抛罩",
              "二级一次关机": "SECO-1", "二级二次点火": "二次点火", "入轨(二级燃尽)": "入轨"}
G0 = 9.80665


def setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    have = {f.name for f in font_manager.fontManager.ttflist}
    prefer = ["PingFang SC", "Heiti SC", "Source Han Sans SC", "Songti SC", "Arial Unicode MS", "DejaVu Sans"]
    plt.rcParams["font.sans-serif"] = [f for f in prefer if f in have] or ["DejaVu Sans"]
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 130
    plt.rcParams["savefig.bbox"] = "tight"
    return plt


def table(sim, res, az):
    """由记录模式的仿真结果得到表 3-3 各列 (字典)."""
    from . import design
    t = res.t
    phi, psi = res.tabs["phi"], res.tabs["psi"]
    eta = design.throttle_column(res).array(t)
    return columns.trajectory_columns(sim, az, t, res.y[:, :3], res.y[:, 3:6], res.y[:, 6], np.array(res.eng), eta,
                                      phi.array(t) if phi is not None else np.zeros(len(t)),
                                      psi.array(t) if psi is not None else np.zeros(len(t)))


def mark_events(ax, res, text=True, axis="y"):
    """在图上标出飞行特征点."""
    for e in res.events:
        t = e["t"]
        if e["name"] in (EV_MECO, EV_IGN, EV_SECO1, EV_RESTART, EV_TF) or e["name"] == "抛整流罩":
            ax.axvline(t, color="0.6", lw=0.6, ls=":")
            if text:
                ax.text(t, ax.get_ylim()[1], " " + EVENT_MARK.get(e["name"], e["name"]), fontsize=7, color="0.35", va="top")


def overview(sim, res, az, path, title=""):
    """一页九宫格: 高度-速度、高度时间、速度时间、动压-马赫数、攻角时间、过载时间、质量与推力、程序角与弹道倾角、轨道倾角."""
    plt = setup()
    tab = table(sim, res, az)
    t = tab["T[s]"]
    fig, axs = plt.subplots(3, 3, figsize=(15, 11))
    fig.suptitle(title, fontsize=13)
    a = axs[0, 0]
    a.plot(tab["VI[m/s]"], tab["Altitude[m]"] / 1e3, lw=1.2)
    for e in res.events:
        if e["name"] in EVENT_MARK:
            a.plot(math.sqrt(sum(c * c for c in e["y"][3:6])), (math.sqrt(sum(c * c for c in e["y"][:3])) - sim.R.re) / 1e3, "o", ms=4, color="C3")
            a.annotate(EVENT_MARK[e["name"]], (math.sqrt(sum(c * c for c in e["y"][3:6])), (math.sqrt(sum(c * c for c in e["y"][:3])) - sim.R.re) / 1e3),
                       fontsize=7, textcoords="offset points", xytext=(4, -2))
    a.set_xlabel("惯性速度 V (m/s)")
    a.set_ylabel("高度 h (km)")
    a.set_title("高度 - 速度 (飞行特征点)")
    a.grid(alpha=0.3)
    a = axs[0, 1]
    a.plot(t, tab["Altitude[m]"] / 1e3, lw=1.2)
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("高度 h (km)")
    a.set_title("高度时间历程")
    a.grid(alpha=0.3)
    a = axs[0, 2]
    a.plot(t, tab["VI[m/s]"], lw=1.2, label="惯性速度")
    a.axhline(7612.6, color="C3", lw=0.8, ls="--", label="500 km 圆轨道速度 7612.6 m/s")
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("惯性速度 V (m/s)")
    a.set_title("速度时间历程")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    a = axs[1, 0]
    sc = a.scatter(tab["Ma"], tab["Q[kPa]"], c=t, s=4, cmap="viridis")
    a.axhline(40.0, color="C3", lw=0.8, ls="--", label="动压限值 40 kPa")
    a.axvspan(0.8, 1.4, color="0.85", alpha=0.6, label="跨声速窗口 Ma 0.8~1.4")
    a.set_xlabel("马赫数 Ma")
    a.set_ylabel("动压 q (kPa)")
    a.set_title("动压 - 马赫数")
    a.legend(fontsize=7, loc="upper left")
    a.grid(alpha=0.3)
    a = axs[1, 1]
    a.plot(t, tab["ALP[deg]"], lw=1.0, label="总攻角")
    a.axhline(8.0, color="C3", lw=0.8, ls="--", label="限值 8°")
    ma = tab["Ma"]
    tr = (ma >= 0.8) & (ma <= 1.4)
    if tr.any():
        a.plot(t[tr], tab["ALP[deg]"][tr], ".", ms=3, color="C1", label="跨声速段 (限值 3°)")
        a.axhline(3.0, color="C1", lw=0.8, ls=":", label="跨声速限值 3°")
    a.set_ylim(-0.5, 9.5)
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("总攻角 α (°)")
    a.set_title("攻角时间历程")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    a = axs[1, 2]
    a.plot(t, tab["NX[g]"], lw=1.0, label="轴向过载 $n_x$")
    a.plot(t, np.abs(tab["NY[g]"]), lw=1.0, label="法向过载 $|n_y|$")
    a.axhline(4.0, color="C3", lw=0.8, ls="--", label="一级限值 4 g")
    a.axhline(12.0, color="C3", lw=0.8, ls=":", label="二级限值 12 g")
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("过载 (g)")
    a.set_title("过载时间历程")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    a = axs[2, 0]
    a.plot(t, tab["M[kg]"] / 1e3, color="C0", lw=1.2, label="质量")
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("全箭质量 M (t)", color="C0")
    a2 = a.twinx()
    a2.plot(t, tab["P[kN]"], color="C1", lw=0.8, label="推力")
    a2.set_ylabel("推力 P (kN)", color="C1")
    a.set_title("质量与推力时间历程 (载荷 %.1f kg)" % res.payload())
    a.grid(alpha=0.3)
    a = axs[2, 1]
    a.plot(t, tab["PHI[deg]"], lw=1.0, label="程序俯仰角 PHI")
    a.plot(t, tab["THEfg[deg]"], lw=1.0, label="弹道倾角 γ")
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("角度 (°)")
    a.set_title("程序角与弹道倾角")
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    a = axs[2, 2]
    a.plot(t, tab["INC[deg]"], lw=1.0)
    a.axhline(55.0, color="C3", lw=0.8, ls="--", label="目标倾角 55°")
    mark_events(a, res)
    a.set_xlabel("时间 t (s)")
    a.set_ylabel("瞬时轨道倾角 i (°)")
    a.set_title("轨道倾角收敛 (终端 %.4f°)" % tab["INC[deg]"][-1])
    a.legend(fontsize=7)
    a.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def compare(sim, ref, opt, az_ref, az_opt, path, labels=("基准", "优化")):
    """基准与优化方案的对比图 (高度-速度、高度时间、动压、攻角、过载、质量)."""
    plt = setup()
    tr, to = table(sim, ref, az_ref), table(sim, opt, az_opt)
    fig, axs = plt.subplots(2, 3, figsize=(15, 8))
    pairs = [("VI[m/s]", "Altitude[m]", "高度 - 速度", "惯性速度 V (m/s)", "高度 h (km)", 1e-3),
             ("T[s]", "Altitude[m]", "高度时间历程", "时间 t (s)", "高度 h (km)", 1e-3),
             ("Ma", "Q[kPa]", "动压 - 马赫数", "马赫数 Ma", "动压 q (kPa)", 1.0),
             ("T[s]", "ALP[deg]", "攻角时间历程", "时间 t (s)", "总攻角 α (°)", 1.0),
             ("T[s]", "NX[g]", "轴向过载时间历程", "时间 t (s)", "轴向过载 $n_x$ (g)", 1.0),
             ("T[s]", "M[kg]", "质量时间历程", "时间 t (s)", "质量 M (t)", 1e-3)]
    for a, (xk, yk, ttl, xl, yl, ys) in zip(axs.ravel(), pairs):
        a.plot(tr[xk], tr[yk] * ys, lw=1.0, label=labels[0], color="0.4", ls="--")
        a.plot(to[xk], to[yk] * ys, lw=1.2, label=labels[1], color="C3")
        a.set_title(ttl)
        a.set_xlabel(xl)
        a.set_ylabel(yl)
        a.grid(alpha=0.3)
        a.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path
