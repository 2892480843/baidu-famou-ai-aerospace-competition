"""报告生成: 只读 results/ 下的结果文件与数据包, 用 Matplotlib 排成 A4 的 PDF.

正文里的每个计算结果都来自 results/ 下的 JSON / CSV 或数据包参数, 由本脚本填入, 没有手写的计算结果.
表题里标明了出处文件; 图由 src/figs.py 直接从同一批文件画出, 存在 results/figs/report/ 下.

用法 (命令行): python -m src.report_build <results 目录> <输出 pdf> <队号> <数据包目录> [设计存档目录]
"""
import csv
import json
import math
from pathlib import Path

from . import columns, design, optimize, params, report, robust
from .atmosphere import H_CUT
from .impact import MODE_CN, MODES as IMP_MODES

DARK = report.DARK
ROBUST_CN, SAME_CN = "风鲁棒备选方案", "同时长备选方案"     # 两个备选方案的固定叫法 (全文统一): 前者见 8.5 节, 后者见第 1、6 节
PHASE_CN = dict(stage1="一级动力段", coast1="级间滑行段", burn1="二级一次点火段", coast2="二级滑行段", burn2="二级二次点火段")
MET_CN = dict(qmax="动压", alp_tr="跨声速攻角", alp_max="攻角 (其他段)", nx1="一级轴向过载", nx2="二级轴向过载", nymax="法向过载",
              alp_rate="攻角变化率")
VN = dict(mpl="有效载荷 $m_{pl}$ (kg)", az="发射方位角 $A_0$ (°)", tb1="二级一次点火时长 $t_{b1}$ (s)", tcoast="滑行时长 $t_{coast}$ (s)",
          t1="一级第 1 个自由节点的时刻 (s)", dt2="一级第 1 至第 2 个节点的间隔 (s)", dt3="一级第 2 至第 3 个节点的间隔 (s)",
          dt4="一级第 3 至第 4 个节点的间隔 (s)", dt5="一级第 4 至第 5 个节点的间隔 (s)",
          p1="一级第 1 个节点的俯仰角 (°)", p2="一级第 2 个节点的俯仰角 (°)", p3="一级第 3 个节点的俯仰角 (°)", p3b="一级第 4 个节点的俯仰角 (°)",
          p3c="一级第 5 个节点的俯仰角 (°)", p4="一级关机时的俯仰角 (°)", p_ign="二级点火时的俯仰角 (°)", p_end1="二级一次关机时的俯仰角 (°)",
          p_c="滑行中点的俯仰角 (°)", p_r="二次点火时的俯仰角 (°)", p_b2="二次点火中点的俯仰角 (°)", p_f="入轨时的俯仰角 (°)",
          y_e1="二级一次关机时的偏航角 (°)", y_r="二次点火时的偏航角 (°)", y_f="入轨时的偏航角 (°)",
          ta="一级节流斜坡的起点 (s)", eb="一级节流斜坡末端的节流比", tq="节流降推的中心时刻 (s)", eq="节流降推的深度")
# 图号与表号按出现顺序登记, 正文里的引用从这里取 (putfig / puttab 会核对实际顺序)
FIGS = ("profile", "loads", "mass_program", "ground", "compare", "loss", "family", "pareto", "sensitivity", "layouts", "j2",
        "wind_profile", "wind_dispersion", "wind_violation", "impact", "robust_trade")
FIG_FILE = {"j2": "fig_j2_recovery.png"}       # 登记名 -> 图片文件名 (缺省 fig_<名>.png)
TABS = ("key", "symbols", "g1", "replay", "vars", "events", "met", "mass", "program", "orbit", "ev2", "loss", "pareto", "sens", "layouts", "rob",
        "j2", "rec", "wind_model", "wind_disp", "wind_viol", "closure", "impact_modes", "impact_disp", "margin_target", "margin_cost",
        "robust_check", "verify", "selfcheck", "columns")


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def rows_csv(path):
    return list(csv.DictReader(open(path, encoding="utf-8")))


def nz(s):
    """不写负零 ("-0.0000" 写成 "0.0000")."""
    return s[1:] if s.startswith("-") and float(s) == 0.0 else s


def f(x, d=1):
    return nz("%.*f" % (d, x))


def pm(x, d=1):
    return nz("%+.*f" % (d, x))


def fmt_met(k, v):
    return {"qmax": f(v / 1e3, 3), "alp_max": f(v, 3), "alp_tr": f(v, 4), "nx1": f(v, 4), "nx2": f(v, 3), "nymax": f(v, 4),
            "alp_rate": f(v, 3)}[k]


def fmt_rule(k, v):
    return f(v / 1e3 if k == "qmax" else v, 1)


def sci(x, d=6, name="", unit=""):
    """科学计数法写成公式, 可带符号名与单位, 如 $\\mu = 3.986004418\\times10^{14}\\ \\mathrm{m^3/s^2}$."""
    m, e = ("%.*e" % (d, x)).split("e")
    return "$" + ((name + " = ") if name else "") + m + "\\times10^{%d}" % int(e) + ("\\ \\mathrm{%s}" % unit if unit else "") + "$"


TRIM_CN = dict(mpl="载荷", az="方位角", tb1="一次点火时长", tcoast="滑行时长", p_end1="一次关机俯仰角", p_r="二次点火俯仰角", p_f="入轨俯仰角")


_SKIP = frozenset()            # 这次运行里没有结果、不排的图表 (可选的几项, 由 build 设定); 其余图表按出现顺序顺延编号


def _no(seq, name):
    """图表在报告里的编号 (按实际排出的顺序); 这次运行里被跳过的 (在 _SKIP 里) 返回 None."""
    return None if name in _SKIP else [n for n in seq if n not in _SKIP].index(name) + 1


def fig_no(name):
    return _no(FIGS, name)


def tab_no(name):
    return _no(TABS, name)


def putfig(d, C, name, caption, **kw):
    """插图, 并核对编号与登记顺序一致."""
    assert d.n_fig == fig_no(name) - 1, (name, d.n_fig)
    return d.figure(C["G"] / FIG_FILE.get(name, "fig_%s.png" % name), caption, **kw)


def puttab(d, C, name, caption, header, rows, widths, align, size=8.0, note=None):
    """插表, 并核对编号与登记顺序一致."""
    assert d.n_tab == tab_no(name) - 1, (name, d.n_tab)
    d.table(caption, header, rows, widths=widths, size=size, align=align, note=note)


def perigee(endpoint, R):
    """由终端高度与速度算密切轨道的近地点高度 (km)."""
    r = R.re + endpoint[0]                           # 终端弹道倾角为 0、速度低于当地圆轨道速度: 这一点是远地点
    a = 1.0 / (2.0 / r - endpoint[1] ** 2 / R.mu)
    return (2.0 * a - r - R.re) / 1e3


def alt_info(C):
    """飞行时间口径的备选: 与基准弹道滑行时长相同的可行候选. 一键流程把它的四份数据也导出并过独立校验器
    (results/analysis/backup_same_duration.json), 这里的数都取自那次导出与核验."""
    B = C["backup"]
    if not B["available"]:
        return dict(ok=False, reason=B["reason"])
    base = C["loss"]["payload"]["baseline"]
    m = B["met"]
    return dict(ok=True, tag=B["tag"], tcoast=f(B["vector"]["tcoast"], 2), tf=f(B["tl"]["tf"], 1), payload=f(B["payload_fine"], 1),
                gain=f(100.0 * (B["payload_fine"] / base - 1.0), 1), checks=B["checks"], failed=len(B["failed"]),
                met="动压 %s kPa、跨声速攻角 %s°、攻角 %s°、一级轴向过载 %s g" % (f(m["qmax"] / 1e3, 3), f(m["alp_tr"], 3), f(m["alp_max"], 3), f(m["nx1"], 3)))


# 规则对飞行时间的依据 (赛题说明原文, 不是计算结果): 4.7 节的约束清单里没有飞行时间, 4.8 节把一次点火时长与滑行时长列为设计自由度,
# 2.2 节拓展模块第 5 项是载荷与入轨时间的 Pareto 前沿. 摘要、第 1 节、第 6 节与结论引用同一段依据 (决策记录 #12).
RULE_TIME = ("赛题说明没有限制飞行时间：4.7 节的约束只有终端、过程、控制三类，涉及时序的只有抛罩高度与“关机—分离—点火”的固定时延；"
             "4.8 节第 3 条写明“关机与点火时序（一级关机方式、一次点火时长、滑行时长）除上述固定时延外均为设计自由度”；"
             "2.2 节拓展模块第 5 项要求“在最大入轨载荷与最短入轨时间之间给出 Pareto 前沿”。")


def collect(res_dir, team, pack, design_dir=None):
    """读入报告要用的全部结果 -> 上下文字典. 缺哪个文件就直接报错, 不用默认值顶替."""
    R = Path(res_dir)
    A = R / "analysis"
    design_dir = Path(design_dir) if design_dir else Path(__file__).resolve().parents[1] / "design"
    C = dict(team=team, R=R, A=A, G=R / "figs" / "report")
    want = dict(F=A / "final.json", V=R / ("verify_%s.json" % team), G1=R / "baseline_replay.json", loss=A / "loss.json",
                sens=A / "sensitivity.json", j2=A / "j2.json", rec=A / "recovery.json", rob=A / "robustness.json",
                sing=A / "singularity.json", repro=A / "reproducibility.json", de=R / "de_check.json", timing=A / "optimize_timing.json",
                env=R / "environment.json", backup=A / "backup_same_duration.json", mc=A / "wind_mc.json", im=A / "impact.json")
    missing = [str(p) for p in want.values() if not p.exists()]
    if missing:
        raise FileNotFoundError("报告需要的结果文件缺失: " + "; ".join(missing))
    for k, p in want.items():
        C[k] = load(p)
    # 以下几项可以缺: 自适应积分器对拍可能没法执行 (只提示), 风鲁棒备选方案与制导闭合的存档不在代码包里时也没有. 缺了报告里如实说明
    for k, p in dict(adaptive=A / "adaptive_replay.json", closure=A / "wind_closure.json", margin=A / "robust_margin.json",
                     backup_robust=A / "backup_robust.json", mc_robust=A / "robust_wind_mc.json", step_defect=A / "step_defect.json").items():
        C[k] = load(p) if p.exists() else None
    C["layouts"] = rows_csv(A / "layout_sensitivity.csv")
    C["pareto"] = rows_csv(R / "pareto_payload_vs_time.csv")
    C["cands"] = [dict(load(p), tag=p.stem) for p in sorted((design_dir / "candidates").glob("*.json"))]
    design.use_layout(C["F"]["layout"])
    C["rocket"], C["lim"] = params.DataPack(pack).load()
    return C


# ====================================================================== 1 结论摘要
def cover(d, C):
    """封面与摘要. 评委最先读、可能只读第一页: 半页之内说清五件事 —— 载荷与提升、有效性的证据、飞行时间的口径与备选、约束裕度是算过的设计选择、
    五个拓展模块各一句结论. 数字都读自结果文件; 可选的几项 (对拍、鲁棒方案、制导闭合) 不在时句子相应缩短."""
    F, L, V, tl, mc = C["F"], C["loss"], C["V"], C["F"]["tl"], C["mc"]
    base = L["payload"]["baseline"]
    alt = alt_info(C)
    J, I, rec, CL, M, AD = C["j2"], C["im"], C["rec"], C["closure"], C["margin"], C["adaptive"]
    B = (M or {}).get("backup")
    d.spacer(0.50)
    d.para("考虑多约束条件的火箭弹道优化与载荷能力评估", size=17, indent=False, align="center", bold=True, lead=1.5, after=0.06, color=DARK)
    d.para("技术报告（赛题一 · 决赛）", size=12.5, indent=False, align="center", after=0.05)
    d.para("队号：%s" % C["team"], size=10.5, indent=False, align="center", after=0.05)
    d.para("命题单位：千亿航天　　数据来源：赛题数据包 V2.2（全部输入取自数据包，未作任何修改）", size=9, indent=False, align="center",
           color="0.3", after=0.16)
    d.rule()
    d.spacer(0.12)
    d.para("**摘要**　本报告按赛题说明第四章的官方模型，把飞行程序参数化为节点表，在全部终端、过程与控制约束下求 500 km、55° 圆轨道入轨载荷的最大值。"
           "选定方案的入轨有效载荷为 **%s kg**，比基准弹道的 %s kg 提高 %s%%，入轨时刻 %s s。" % (
               f(F["payload_fine"]), f(base), f(100.0 * (F["payload_fine"] / base - 1.0)), f(tl["tf"], 1)), after=0.06)
    d.para("**有效性**　四项终端条件都配平在规则容差的万分之一以内；独立校验器只读四份 CSV 与数据包，%d 项核验全部通过；正式模型回放数据包的基准弹道，"
           "与参考值逐项对数（2.5 节）；%s报告里的关键数字由脚本从交付文件独立取值后，到报告里逐页对照。" % (
               len(V["checks"]), ("用 8 阶自适应积分器重放交付弹道，与交付表的最大位置差只有 %s m；" % f(AD["adaptive"]["pos"]["max"], 3)) if AD else ""),
           after=0.06)
    d.para("**飞行时间**　入轨时刻晚于基准弹道，是设计上的选择：赛题说明不限制飞行时间（规则依据见第 1 节）。%s" % (
        ("与基准弹道同时长的可行方案（%s kg）作为%s一并给出。" % (alt["payload"], SAME_CN)) if alt["ok"]
        else "与基准弹道同时长的方案这次不可用：%s。" % alt["reason"]), after=0.06)
    mar = [100.0 * (1.0 - F["met"][k] / F["rule"][k]) for k in ("qmax", "alp_tr", "nx1")]
    rnd = mc["cases"]["random"]["constraints"]
    pc = lambda v: "%.1f%%" % (100.0 * v)      # noqa: E731
    d.para("**约束裕度**　到限的三项约束（动压、跨声速攻角、一级轴向过载）裕度为 %s%% 到 %s%%，这是算过的取舍：按申报的风场打靶（扣掉可在发射前修正的平均风之后，下同），动压与跨声速攻角的"
           "开环越界概率为 %s%% 与 %s%%；%s" % (
               f(min(mar), 2), f(max(mar), 2), f(100.0 * rnd["qmax"]["p_violation"], 1), f(100.0 * rnd["alp_tr"]["p_violation"], 1),
               ("要求 95%% 的风样本不越界，需要留 %s%% 与 %s%% 的裕度，载荷少 %s kg（%s%%）；这样求出的设计通过独立校验器，打靶得到的越界概率降到 %s 与 %s"
                "（动压达到了目标，跨声速攻角仍高于目标），作为%s给出（8.5 节）。" % (
                    f(100.0 * B["chosen"]["qmax"]["frac"], 1), f(100.0 * B["chosen"]["alp_tr"]["frac"], 1), f(-B["d_payload"], 1),
                    f(-100.0 * B["d_payload"] / F["payload_fine"], 2), pc(M["backup_mc"]["cases"]["random"]["table"]["qmax"]),
                    pc(M["backup_mc"]["cases"]["random"]["table"]["alp_tr"]), ROBUST_CN)) if (B and B.get("available") and M.get("backup_mc"))
               else "把越界概率压到目标值所需的裕度与载荷代价见 8.5 节。"),
           after=0.06)
    good = sorted((r for r in C["pareto"] if r["feasible"] == "True"), key=lambda r: float(r["tf"]))
    rng = [I["nominal"][m]["ground_km"] for m in IMP_MODES]
    d.para("**拓展模块**　（1）J2 引力场精化：设计不变时轨道倾角偏 %s°，只重新配平载荷少 %s kg。（2）载荷—入轨时间 Pareto 前沿：可行的入轨时刻从 %s s 到 %s s。"
           "（3）一级回收预留 %s m/s：载荷少 %s kg。（4）风扰动打靶（%d 个样本）：开环入轨高度散布的标准差 %s km，%s。（5）一子级落点：在%s，离发射点 %s~%s km。" % (
               f(abs(J["final"]["deviation"]["dinc"]), 4), f(abs(J["retrimmed"]["d_payload"]), 1), f(float(good[0]["tf"]), 0), f(float(good[-1]["tf"]), 0),
               "、".join(f(r["dv"], 0) for r in rec["rows"]), "、".join(f(-r["d_payload"], 1) for r in rec["rows"]), mc["model"]["n"],
               f(mc["cases"]["random"]["dispersion"]["dh"]["std"] / 1e3, 2),
               ("终端偏差经制导闭合后，载荷代价的标准差约 %s kg" % f(CL["final"]["first_order"]["cases"]["random"]["loss"]["std"], 1)) if CL else "制导闭合的代价见 8.3 节末尾",
               "陆地上" if I["nominal"]["tumbling"]["land"] else ("海里" if I["nominal"]["tumbling"]["land"] is False else "海岸线数据范围之外"), f(min(rng)), f(max(rng))),
           after=0.08)


def summary(d, C):
    F, tl, L = C["F"], C["F"]["tl"], C["loss"]
    base = L["payload"]["baseline"]
    eo = {e[0]: e for e in L["events"]["optimized"]}
    eb = {e[0]: e for e in L["events"]["baseline"]}
    tf_b = eb["入轨(二级燃尽)"][1]
    gain = 100.0 * (F["payload_fine"] / base - 1.0)
    d.h1("1  结论摘要")
    d.para("求解采用两层结构：内层用 4 个设计分量做牛顿迭代把四项终端条件配平，外层用 SLSQP 在其余形状变量上做不等式约束优化；"
           "沿二级一次点火时长做延续求解找到载荷最大的一族弹道，再用差分进化做交叉验证。终端条件取在名义入轨点，不利用规则容差。")
    puttab(d, C, "key", "关键结果（数据：results/analysis/final.json、verify_%s.json）" % C["team"], ["项目", "结果"], [
        ["入轨有效载荷 $m_{pl}$", "%s kg（按特征点表末行质量复算：%s kg）" % (f(F["payload_fine"]), f(F["mass"]["payload_recomputed"]))],
        ["相对基准弹道", "%s kg → %s kg，%s%%" % (f(base), f(F["payload_fine"]), pm(gain))],
        ["发射方位角 $A_0$", "%s°" % f(F["az"], 4)],
        ["二级一次点火 / 滑行 / 二次点火", "%s s / %s s / %s s" % (f(F["vector"]["tb1"], 3), f(F["vector"]["tcoast"], 3), f(tl["tf"] - tl["restart"], 3))],
        ["入轨时刻 $t_f$", "%s s" % f(tl["tf"], 2)],
        ["终端高度 / 速度 / 弹道倾角 / 轨道倾角", "%s km / %s m/s / %s° / %s°" % (
            f(F["endpoint"][0] / 1e3, 4), f(F["endpoint"][1], 4), f(F["endpoint"][2], 5), f(F["endpoint"][3], 5))],
        ["程序角节点数（两通道折点合计 / 程序表行数）", "%d / %d（上限 %d）" % (F["nodes"]["phi"] + F["nodes"]["psi"], F["nodes"]["rows"], F["nodes"]["limit"])],
        ["独立校验器（只读四份 CSV 与数据包）", "%d 项核验，%d 项未通过" % (len(C["V"]["checks"]), sum(not c["passed"] for c in C["V"]["checks"]))]],
        [0.40, 0.60], "ll")
    d.para("三点认识：")
    g_b, g_o = L["baseline"]["total"]["gravity"], L["optimized"]["total"]["gravity"]
    d.items([
        "最优弹道属于“长滑行、短二次点火”的一族。二级一次点火把飞行器送上一条远地点 500 km 的转移弹道，惯性滑行 %s s 后在远地点附近只用 %s s 完成圆化；"
        "基准弹道滑行 %s s，二次点火要工作 %s s。" % (
            f(F["vector"]["tcoast"], 1), f(tl["tf"] - tl["restart"], 2), f(eb["二级二次点火"][1] - eb["二级一次关机"][1], 1),
            f(tf_b - eb["二级二次点火"][1], 1)),
        "载荷提升主要来自重力损失下降。惯性速度口径下，全程重力损失由基准弹道的 %s m/s 降到 %s m/s，其中一级动力段与二级一次点火段贡献了绝大部分；"
        "代价是入轨时刻推迟了 %s s。" % (f(g_b), f(g_o), f(tl["tf"] - tf_b, 0)),
        "这一族弹道的尽头是赛题公式里的一个几何奇异点：式 (4-11) 的推力参考方向在飞过 90° 航程后反向。选定方案二次点火时离发射点的航程角为 %s°，"
        "求解流程把这个航程角的上限设为 %s°。" % (f(F["range"]["restart"], 2), f(F["range_limit"], 1))])
    del eo
    # 飞行时间的口径 (决策记录 #12): 主方案入轨晚于基准, 把规则依据与同时长的备选方案写在这里
    alt, tf_b = alt_info(C), eb["入轨(二级燃尽)"][1]
    if alt["ok"]:
        d.para("**飞行时间的口径**　选定方案入轨时刻 %s s，比基准弹道的 %s s 晚 %s s，多出的载荷里有滑行更长的贡献，所以把依据写在这里。%s"
               "按这个口径，主方案取规则内载荷最大者。如果评审按“与基准弹道同时长”认定，第 6 节 Pareto 表里滑行 %s s、入轨 %s s 的方案载荷 %s kg（下称“%s”），"
               "比基准高 %s%%；它出自同一求解流程，满足同样的全部约束（%s），四份数据由一键流程一并导出，独立校验器 %d 项%s。"
               "两种读法下都有满足全部约束的解。" % (
                   f(tl["tf"], 1), f(tf_b, 1), f(tl["tf"] - tf_b, 0), RULE_TIME, alt["tcoast"], alt["tf"], alt["payload"], SAME_CN, alt["gain"], alt["met"],
                   alt["checks"], "核验全部通过" if not alt["failed"] else "核验中有 %d 项未通过" % alt["failed"]))
    else:
        d.para("**飞行时间的口径**　选定方案入轨时刻 %s s，比基准弹道的 %s s 晚 %s s，多出的载荷里有滑行更长的贡献，所以把依据写在这里。%s"
               "按这个口径，主方案取规则内载荷最大者。本报告对应的运行里没有可用的与基准同时长的方案（%s）。" % (
                   f(tl["tf"], 1), f(tf_b, 1), f(tl["tf"] - tf_b, 0), RULE_TIME, alt["reason"]))


# ====================================================================== 2 模型与实现
def model(d, C):
    R, G1, v0 = C["rocket"], C["G1"], C["F"]["events"][0]["v"]
    eq = {}                                                  # 各公式在报告里的编号 (符号表里引用)
    d.h1("2  模型与实现")
    d.h2("2.1  坐标系、状态量与假设")
    d.para("运动方程在地心惯性系中积分：原点在地心，Z 轴沿地球自转轴，X 轴指向发射时刻的本初子午线。提交的四份数据同在此系中，所以方程里没有科氏力与离心惯性力项。"
           "状态量为")
    d.equation(r"$\boldsymbol{x}=[\,\boldsymbol{r},\ \boldsymbol{v},\ m\,]^{\mathrm{T}}$")
    eq["x"] = d.n_eq
    d.para("其中 $\\boldsymbol{r}$、$\\boldsymbol{v}$ 为位置与速度矢量，$m$ 为瞬时质量。已忽略的效应与赛题说明一致：非球形引力的高阶项（J2 只在拓展模块里计入）、"
           "姿态动力学与滚转、风与大气扰动（风在 8.3 节单独评估）、86 km 以上的稀薄区气动、热流与结构变形。地球取圆球（$R_E$ = %s m，%s），"
           "大气取 US Standard Atmosphere 1976 并按几何高度取值，86 km 以上密度取零、气动关闭。" % ("%.0f" % R.re, sci(R.mu, 9, "\\mu", "m^3/s^2")))

    d.h2("2.2  动力学方程、初始条件与事件时序")
    d.equation(r"$\dfrac{\mathrm{d}\boldsymbol{v}}{\mathrm{d}t}=\dfrac{P\,\boldsymbol{b}+\boldsymbol{A}}{m}+\boldsymbol{g},\qquad \dfrac{\mathrm{d}\boldsymbol{r}}{\mathrm{d}t}=\boldsymbol{v},\qquad \dfrac{\mathrm{d}m}{\mathrm{d}t}=-\dot m_e(t)$")
    eq["dyn"] = d.n_eq
    d.para("式 (2) 对应赛题说明式 (4-2)：$P$ 为推力大小，$\\boldsymbol{b}$ 为推力方向单位矢，$\\boldsymbol{A}$ 为气动力，$\\dot m_e(t)$ 为按飞行阶段给定的推进剂秒流量。"
           "引力为中心引力（式 4-4）：")
    d.equation(r"$\boldsymbol{g}=-\mu\,\boldsymbol{r}/r^{3}$")
    eq["g"] = d.n_eq
    d.para("发射瞬间的初始条件为（式 4-3）")
    d.equation(r"$\boldsymbol{r}_0=R_E\,[\,\cos B_0\cos L_0,\ \cos B_0\sin L_0,\ \sin B_0\,]^{\mathrm{T}},\qquad \boldsymbol{v}_0=\boldsymbol{\omega}_E\times\boldsymbol{r}_0$")
    eq["r0"] = d.n_eq
    d.para("发射点为海阳（北纬 %s°、东经 %s°），%s；初始速度是地球自转带来的牵连速度（%s m/s，向东）。"
           "质量事件时序按赛题说明 4.8 节：一级可用推进剂耗尽后自动关机，%s s 后抛离一级（%s t），再 %s s 后二级一次点火；"
           "高度达到 %s km 时抛整流罩（%s t）；二级推进剂在两次点火之间自由分配，耗尽即入轨。本方案一级采用耗尽关机，二级也没有提前关机。" % (
               f(R.lat0, 3), f(R.lon0, 3), sci(R.omega, 6, "\\omega_E", "rad/s"), f(v0, 1), f(R.sep_delay, 0), f(R.s1_jettison / 1e3, 0), f(R.ign_delay, 0),
               f(R.fairing_h / 1e3, 0), f(R.fairing_mass / 1e3, 1)))
    el, ad = C["F"].get("event_location"), C["adaptive"]
    loc = "定位精度远高于赛题要求的 0.1 s"
    if el:
        loc = "交付弹道的导出步长不超过 %g s，二分 %d 次，时刻的分辨率为 %s" % (
            el["step_s"], el["bisection_iterations"], sci(el["resolution_s"], 1, unit="s"))
        if ad is not None:
            loc += "；与自适应高阶积分器求根得到的抛罩时刻相差 %s（2.5 节）" % sci(abs(ad["adaptive"]["events"]["fair_dt"]), 1, unit="s")
        loc += "，远高于赛题要求的 0.1 s"
    d.para("一级关机时刻与入轨时刻不由积分给出，而是由闭式质量关系反解：节流剖面对时间的积分等于可用推进剂除以秒流量。其余事件（抛罩）的时刻在积分步内用二分法定位，"
           "%s。" % loc)

    d.h2("2.3  大气、气动与推力")
    d.para("推力带高度修正与节流（式 4-7、4-8）：")
    d.equation(r"$P=\eta_T\,[\,P_{vac}-(P_{vac}-P_{sl})\,p/p_0\,]$（一级），$P=\eta_T\,P_{vac}$（二级），$\dot m=\eta_T\,\dot m_{full}$，$\eta_T\in[\,%s,\ %s\,]$" % (
        f(R.s1_eta[0], 2), f(R.s1_eta[1], 1)))
    eq["P"] = d.n_eq
    d.para("其中 $p$ 为环境压强。一级海平面推力 %s kN、真空推力 %s kN、秒流量 %s kg/s；二级真空推力 %s kN、秒流量 %s kg/s。" % (
        f(R.s1_psl / 1e3, 0), f(R.s1_pvac / 1e3, 0), f(R.s1_mdot, 1), f(R.s2_pvac / 1e3, 0), f(R.s2_mdot, 1)))
    d.para("气动力的来流取相对大气速度（式 4-9）：")
    d.equation(r"$\boldsymbol{v}_{rel}=\boldsymbol{v}-\boldsymbol{\omega}_E\times\boldsymbol{r},\qquad q=\dfrac{1}{2}\,\rho\,V_{rel}^{2},\qquad V_{rel}=|\boldsymbol{v}_{rel}|,\qquad \mathrm{Ma}=V_{rel}/a$")
    eq["vrel"] = d.n_eq
    d.para("气动系数按马赫数与攻角绝对值做二维线性插值，马赫数超界时钳位到 [0.3, 10]，攻角超过 12° 时钳位到 12°。气动力写成矢量（式 4-10）：")
    d.equation(r"$\boldsymbol{A}=q\,S\,(\,-c_x\,\hat{\boldsymbol{v}}_{rel}+c_y\,\hat{\boldsymbol{n}}\,),\qquad S=%s\ \mathrm{m^2}$" % f(R.sref, 2))
    eq["A"] = d.n_eq
    d.para("总攻角是推力方向与相对大气速度方向的夹角（式 4-12），全程都有定义；过载取视加速度在箭体系上的分量除以 $g_0$，不含引力。")
    d.equation(r"$\alpha=\arccos(\,\boldsymbol{b}\cdot\hat{\boldsymbol{v}}_{rel}\,)$")
    eq["alpha"] = d.n_eq

    d.h2("2.4  程序角与推力方向")
    d.para("程序角在火箭当前位置的当地框架里给出。记 $\\hat{\\boldsymbol{r}}=\\boldsymbol{r}/r$，瞄准方向 $\\boldsymbol{e}_{A0}$ 由发射点位置与发射方位角 $A_0$ 确定，是发射点处的固定惯性矢量。"
           "参考方向及其法向为")
    d.equation(r"$\hat{\boldsymbol{q}}=\mathrm{normalize}\,[\,\boldsymbol{e}_{A0}-(\boldsymbol{e}_{A0}\cdot\hat{\boldsymbol{r}})\,\hat{\boldsymbol{r}}\,],\qquad \hat{\boldsymbol{s}}=\hat{\boldsymbol{r}}\times\hat{\boldsymbol{q}}$")
    eq["q"] = d.n_eq
    d.para("推力方向为（式 4-11）")
    d.equation(r"$\boldsymbol{b}=\sin\upsilon\;\hat{\boldsymbol{r}}+\cos\upsilon\;[\,\cos\psi\;\hat{\boldsymbol{q}}+\sin\psi\;\hat{\boldsymbol{s}}\,]$")
    eq["b"] = d.n_eq
    d.para("其中 $\\upsilon$ 为当地程序俯仰角（输出列 PHI），$\\psi$ 为当地程序偏航角（输出列 PSI），两者都按节点表线性插值。弹道倾角与轨道倾角由状态量直接计算：")
    d.equation(r"$\gamma=\arcsin(\,\hat{\boldsymbol{r}}\cdot\hat{\boldsymbol{v}}\,),\qquad \cos i=\dfrac{(\boldsymbol{r}\times\boldsymbol{v})_z}{|\boldsymbol{r}\times\boldsymbol{v}|}$")
    eq["gamma"] = d.n_eq
    puttab(d, C, "symbols", "本报告用到的符号、含义、单位与首次出现的位置", ["符号", "含义", "单位", "首次出现"], [
        ["$\\boldsymbol{r}$, $\\boldsymbol{v}$, $m$", "位置矢量、速度矢量、瞬时质量", "m, m/s, kg", "式 (%d)" % eq["x"]],
        ["$t$", "时间", "s", "式 (%d)" % eq["dyn"]],
        ["$P$, $\\dot m_e$", "推力、推进剂秒流量", "N, kg/s", "式 (%d)" % eq["dyn"]],
        ["$\\boldsymbol{b}$, $\\boldsymbol{A}$, $\\boldsymbol{g}$", "推力方向单位矢、气动力、引力加速度", "—, N, m/s²", "式 (%d)" % eq["dyn"]],
        ["$\\mu$, $R_E$", "地球引力常数、地球平均半径", "m³/s², m", "式 (%d)、(%d)" % (eq["g"], eq["r0"])],
        ["$B_0$, $L_0$, $\\omega_E$", "发射点纬度、经度，地球自转角速度", "°, °, rad/s", "式 (%d)" % eq["r0"]],
        ["$P_{vac}$, $P_{sl}$, $p$, $p_0$, $\\eta_T$", "真空推力、海平面推力、环境压强、海平面压强、节流比", "N, N, Pa, Pa, —", "式 (%d)" % eq["P"]],
        ["$\\rho$, $a$, $q$, $V_{rel}$, Ma", "大气密度、声速、动压、相对大气速度、马赫数", "kg/m³, m/s, Pa, m/s, —", "式 (%d)" % eq["vrel"]],
        ["$S$, $c_x$, $c_y$", "参考面积、阻力系数、升力系数", "m², —, —", "式 (%d)" % eq["A"]],
        ["$\\alpha$", "总攻角（输出列 ALP）", "°", "式 (%d)" % eq["alpha"]],
        ["$\\boldsymbol{e}_{A0}$, $A_0$", "瞄准方向单位矢、发射方位角", "—, °", "式 (%d)" % eq["q"]],
        ["$\\hat{\\boldsymbol{q}}$, $\\hat{\\boldsymbol{s}}$", "程序角参考方向及其法向", "—", "式 (%d)" % eq["q"]],
        ["$\\upsilon$, $\\psi$", "程序俯仰角、程序偏航角（输出列 PHI、PSI）", "°", "式 (%d)" % eq["b"]],
        ["$\\gamma$, $i$", "弹道倾角、轨道倾角（输出列 THEfg、INC）", "°", "式 (%d)" % eq["gamma"]],
        ["$n_x$, $n_y$, $n_z$", "轴向过载、法向过载的两个分量（输出列 NX、NY、NZ）", "g", "式 4-16；2.3 节"]],
        [0.25, 0.42, 0.20, 0.13], "llcl", size=7.5,
        note="交付表里动压、推力、过载的单位是 kPa、kN、g，方程与上表按 SI 单位写。四份交付表各列的单位与复算公式见附录 B。")

    d.h2("2.5  数值积分与对数")
    d.para("四阶 Runge–Kutta 定步长积分：优化阶段步长 0.5 s（120 km 以上的滑行段 5 s），交付导出 0.1 s。步长在程序节点、节流节点、事件时刻与输出网格处切分，"
           "所以每个积分段内程序是线性的，质量被 RK4 精确积分。动压、攻角、过载的峰值在步中点采样，并在大气层界面处直接取界面上的值，"
           "动压峰与跨声速攻角峰的估计值在 0.05~0.5 s 的步长范围内保持一致（单元测试）。")
    od = C["rob"]["order"]
    ct = od["coast"]["triplets"]
    ph = [t["p_h"] for t in od["triplets"] if t["p_h"] is not None]       # 全程弹道上估得出的"观测阶" (估不出的是 None)
    ph_txt = "%s 到 %s" % (f(min(ph), 1), f(max(ph), 1)) if ph else "各个方向"
    d.para("步长的收敛性分两块核对（数据：results/analysis/robustness.json 的 order）。全程弹道设计不变，步长（滑行段同）取 %s s，终端高度相对 0.1 s 步长的偏离依次是 %s m："
           "%g~%g s 之间相差不到 %s m，只有最粗的 %g s 才偏出 %s m。这个量级的误差已经不随步长单调下降，相邻三档按 Richardson 估计（设误差与步长的 p 次方成正比）出的“观测阶”在 %s 之间乱跳："
           "亚米级的误差由积分步跨过大气层界面（密度梯度不连续处）的方式决定，不是光滑的截断误差。所以对全程弹道不报收敛阶，只报步长敏感性的上限。"
           "作为对照，在只有中心引力的二级滑行段（光滑问题）上，从一次关机时的状态出发、用不同的步长积分 %s s 的滑行，末端地心距的相邻两差之比给出观测阶 %s，"
           "随步长减小趋于四阶 Runge–Kutta 的理论值 4；由最细的三档外推到步长为零得到的极限，与 %g s 步长的结果只差 %s。" % (
               "、".join("%g" % r["dt"] for r in od["steps"]), "、".join(pm(v) for v in od["dev_h"]), od["span_steps"][0], od["span_steps"][1], f(od["span_h"], 2),
               od["steps"][0]["dt"], pm(od["dev_h"][0], 1), ph_txt,
               f(od["coast"]["duration"], 0), "、".join(f(t["p"], 2) for t in ct), od["coast"]["steps"][-1]["dt"], sci(od["coast"]["fine_err"], 2, unit="m")))
    ev_max = max(abs(e["dev"]) for e in G1["events"])
    tm = {t["name"]: t for t in G1["terminal"]}
    pr = {p["name"]: p for p in G1["process"]}
    puttab(d, C, "g1", "正式模型回放数据包基准弹道与参考值的对数（数据：results/baseline_replay.json）", ["对数项", "参考值", "回放值"], [
        ["事件时刻（%d 个事件）" % len(G1["events"]), "—", "最大偏差 %s s" % f(ev_max, 4)],
        ["终端高度 (m)", f(tm["alt"]["ref"], 2), f(tm["alt"]["sim"], 2)],
        ["终端惯性速度 (m/s)", f(tm["vi"]["ref"], 4), f(tm["vi"]["sim"], 4)],
        ["终端弹道倾角 (°)", f(tm["gamma"]["ref"], 4), f(tm["gamma"]["sim"], 4)],
        ["终端轨道倾角 (°)", f(tm["inc"]["ref"], 4), f(tm["inc"]["sim"], 4)],
        ["动压峰值 (kPa)", f(pr["qmax"]["ref"], 3), f(pr["qmax"]["sim"], 3)],
        ["全程攻角峰值 (°)", f(pr["alp_max"]["ref"], 3), f(pr["alp_max"]["sim"], 3)],
        ["一级轴向过载峰值 (g)", f(pr["nx1"]["ref"], 3), f(pr["nx1"]["sim"], 3)],
        ["二级轴向过载峰值 (g)", f(pr["nx2"]["ref"], 3), f(pr["nx2"]["sim"], 3)],
        ["时间序列逐行对比 (0.5 s 网格)", "—", "最大位置差 %s m，速度差 %s m/s" % (f(G1["rows"]["max_pos_dev_m"], 1), f(G1["rows"]["max_vel_dev_m_s"], 4))]],
        [0.34, 0.24, 0.42], "llr")
    d.para("回放条件与数据包 README 一致：基准程序表、载荷 %s kg、方位角 %s°、一级限过载闭环节流 4 g。参考弹道是命题单位用它自己的程序算出来的，"
           "上表的差异来自积分器与事件定位的实现细节。" % (f(params.BASELINE["mpl"], 2), f(params.BASELINE["az"], 2)))
    ad = C["adaptive"]
    if ad is None:
        d.para("**自适应高阶积分器的对拍**　本次运行没能完成（scripts/adaptive_replay.py 没有产生结果），这一条证据缺失，其余各项不受影响。")
        return
    a, k1, ck, ev = ad["adaptive"], next((z for z in ad["rk4"] if abs(z["dt"] - 0.1) < 1e-9), ad["rk4"][-1]), ad["adaptive"]["check"], ad["adaptive"]["events"]
    d.para("独立于两种定步长积分器的第三条证据：用 SciPy 的 8 阶自适应积分器 DOP853（相对容差 %g、绝对容差 %g）在校验器的独立物理实现上按程序表重放交付弹道，"
           "在程序节点、事件时刻与输出时刻之间分段积分，一级关机、抛罩与入轨用求根定位（scripts/adaptive_replay.py）。把绝对容差再收紧 1000 倍重算一遍，"
           "逐行位置最多只变 %s m，所以它的结果可以当作精确解。交付弹道与它逐行相比（表 %d），最大位置差 %s m（在入轨点，入轨高度低 %s m），最大速度差 %s；"
           "一级关机、抛罩、入轨的时刻差分别只有 %s、%s、%s。这就是交付弹道（四阶 Runge–Kutta，步长 0.1 s）数值误差的量级：亚米级，远小于独立校验器重放时用的 10 m 门槛，"
           "也远小于终端容差。校验器自己的重放（同为 RK4，步长 0.1 s）离精确解只有 %s m，它离交付表的 %s m 是两者截断误差的叠加；重放的步长放大到 0.2 s 与 0.4 s，"
           "离精确解反而是 %s m 与 %s m，与上一段“亚米级误差不随步长单调下降”是同一个现象。" % (
               ad["tolerance"]["rtol"], ad["tolerance"]["atol"], f(ck["pos"]["max"], 4), tab_no("replay"),
               f(a["pos"]["max"], 3), f(abs(a["terminal"]["dh"]), 3), sci(a["vel"]["max"], 1, unit="m/s"),
               sci(abs(ev["meco_dt"]), 1, unit="s"), sci(abs(ev["fair_dt"]), 1, unit="s"), sci(abs(ev["tf_dt"]), 1, unit="s"),
               f(k1["vs_adaptive"]["pos"]["max"], 3), f(k1["vs_traj"]["pos"]["max"], 3),
               f(next(z for z in ad["rk4"] if abs(z["dt"] - 0.2) < 1e-9)["vs_adaptive"]["pos"]["max"], 3),
               f(next(z for z in ad["rk4"] if abs(z["dt"] - 0.4) < 1e-9)["vs_adaptive"]["pos"]["max"], 3)))
    puttab(d, C, "replay", "三套积分结果与交付弹道的逐行比较（数据：results/analysis/adaptive_replay.json）", ["重放方式", "步长", "相对交付表的位置差", "相对精确解的位置差", "入轨高度差"],
           [["独立校验器的 RK4 重放", "%g s" % z["dt"], "%s m" % f(z["vs_traj"]["pos"]["max"], 3), "%s m" % f(z["vs_adaptive"]["pos"]["max"], 3), "—"] for z in ad["rk4"]]
           + [["DOP853（精确解）", "自适应", "%s m" % f(a["pos"]["max"], 3), "—（容差自检 %s m）" % f(ck["pos"]["max"], 4), "%s m" % f(a["terminal"]["dh"], 3)]],
           [0.26, 0.12, 0.22, 0.22, 0.18], "lcrrr", size=7.5,
           note="位置差是全部 %d 行里的最大值。校验器核验交付文件时用的是 0.1 s 那一行。“容差自检”是把绝对容差再收紧 1000 倍重算后与原结果的差。" % ad["source"]["rows"])


# ====================================================================== 3 优化问题与求解方法
def method(d, C):
    F, R = C["F"], C["rocket"]
    T = C["F"]["tight"] if "tight" in C["F"] else None
    d.h1("3  优化问题与求解方法")
    d.h2("3.1  数学列式")
    d.para("设计变量 $\\boldsymbol{u}$ 包括程序俯仰角与偏航角的节点值、发射方位角 $A_0$、二级一次点火时长 $t_{b1}$、滑行时长 $t_{coast}$ 与一级节流剖面。问题写成")
    d.equation(r"$\max_{\boldsymbol{u}}\ m_{pl}$　s.t. 式 (2)~(4)，$h_f=h^{*},\ V_f=V_{circ},\ \gamma_f=0,\ i_f=i^{*}$，过程约束，控制约束，时序约束")
    d.para("终端条件取在名义入轨点（$h^{*}$ = %s km，$V_{circ}$ = %s m/s，$i^{*}$ = %s°），不利用规则容差；终端时刻 $t_f$ 为二级可用推进剂耗尽时刻。" % (
        f(R.target_h / 1e3, 0), f(R.v_circ, 1), f(R.target_inc, 0)))

    d.h2("3.2  设计参数化")
    d.para("程序角用分段线性节点表参数化。选定布局（%s）有 %d 个俯仰节点和 %d 个偏航节点：俯仰通道依次是 t = 0（固定 90°）、一级 %d 个自由节点、一级关机、二级点火、"
           "二级一次关机、二次点火、入轨；偏航通道在一次关机之前保持常值，之后线性过渡到二次点火时的值，再保持到入轨。按“两通道折点合计”读是 %d + %d = %d 个，"
           "按“程序表行数”读是 %d 行，两种读法都不超过 %d。" % (
               F["layout"], F["nodes"]["phi"], len(design.node_list()[1]), design.LAYOUT["s1"], F["nodes"]["phi"], F["nodes"]["psi"],
               F["nodes"]["phi"] + F["nodes"]["psi"], F["nodes"]["rows"], F["nodes"]["limit"]))
    d.para("节点的时刻挂在事件上（一级关机、二级点火等），只有一级的自由节点取绝对时刻，所以时序一变，程序角曲线跟着伸缩。一级节流是一段线性斜坡："
           "从 %s s 的 1.0 降到 %s s 的 %s，之后保持到一级关机，用来把燃尽端的轴向过载压到 4 g 以内；二级两次点火都不节流。" % (
               f(F["vector"]["ta"], 2), f(design.TB, 1), f(F["vector"]["eb"], 4)))
    cells = [[VN.get(n, n), "%s ~ %s" % (f(lo, 2), f(hi, 2)), f(F["vector"][n], 4)] for n, (lo, hi) in zip(design.NAMES, design.bounds())]
    half = -(-len(cells) // 2)                                   # 左右两栏排 (右栏接着左栏往下数), 行数减半
    rows = [cells[i] + (cells[i + half] if i + half < len(cells) else ["", "", ""]) for i in range(half)]
    puttab(d, C, "vars", "设计变量与选定值（数据：results/analysis/final.json 的 vector；取值范围是程序里设定的变量界）", ["设计变量", "取值范围", "选定值"] * 2,
           rows, [0.265, 0.14, 0.095] * 2, "llr" * 2, size=7.0)

    d.h2("3.3  两层求解")
    d.para("外层优化、内层配平。内层取 4 个设计分量 $\\boldsymbol{w}$ 解")
    d.equation(r"$\boldsymbol{R}(\,\boldsymbol{w};\boldsymbol{z}\,)=[\,h_f-h^{*},\ \ V_f-V_{circ},\ \ \gamma_f,\ \ i_f-i^{*}\,]^{\mathrm{T}}=\boldsymbol{0}$")
    d.para("载荷与方位角必选，另两个从候选池（一次点火时长、滑行时长、一次关机俯仰角、二次点火俯仰角、入轨俯仰角）里按终端残差雅可比的条件数自动选；"
           "本方案选出%s，条件数 %s。雅可比用中心差分、在同一批并行评估里算完，迭代带阻尼。4 个方程恰好 4 个未知量，解局部唯一，所以载荷是配平出来的结果，"
           "外层每个迭代点的终端条件都严格成立。" % ("、".join(TRIM_CN.get(n, n) for n in F["trim_names"]), f(F["trim_cond"], 0)))
    d.para("外层只对其余 n−4 个形状变量 $\\boldsymbol{z}$ 做不等式约束优化（SLSQP），目标与约束对 $\\boldsymbol{z}$ 的梯度由隐函数定理折算：")
    d.equation(r"$\dfrac{\mathrm{d}m_{pl}}{\mathrm{d}\boldsymbol{z}}=\dfrac{\partial m_{pl}}{\partial\boldsymbol{z}}-\dfrac{\partial m_{pl}}{\partial\boldsymbol{w}}\left(\dfrac{\partial\boldsymbol{R}}{\partial\boldsymbol{w}}\right)^{-1}\dfrac{\partial\boldsymbol{R}}{\partial\boldsymbol{z}}$")
    d.para("过程约束不是全程取一个最大值，而是每个节点区间各给一个分量：最优点处动压、跨声速攻角与一级轴向过载同时到限，全程取最大会把几个峰的梯度混在一起。"
           "过程约束按内缩限值处理，比规则限值再留一点裕度：动压 %s kPa、跨声速攻角 %s°、攻角 %s°、一级轴向过载 %s g、二级轴向过载 %s g、法向过载 %s g、攻角变化率 %s°/s。" % (
               f(T["q"] / 1e3, 1), f(T["alp_tr"], 1), f(T["alp"], 1), f(T["nx1"], 2), f(T["nx2"], 1), f(T["ny"], 1), f(T["rate"], 1)))
    d.para("为了让求解稳定，做了三件事：(1) 分轮调用 SLSQP，每轮的变量界是以最近一个配平收敛的迭代点为中心的信赖域，迭代点不会一步跨到配平失效的区域；"
           "(2) 限值收紧延续：起点越界较多时先把过程约束限值放宽到刚好可行，再分几级收到内缩限值；"
           "(3) 沿二级一次点火时长做延续求解，每一步从上一步的解出发，整步走不通或载荷大跌就把步长折半。")

    d.h2("3.4  收敛性、可复现性与交叉验证")
    rep, de, tm = C["repro"], C["de"], C["timing"]
    v = sorted(tm["points"].values())
    last = de["hist"][-1]
    d.items([
        "**停滞判据**：连续 %d 轮载荷极差小于 %s kg 且可行时结束。实测 SLSQP 在最优点附近只在很窄的范围内来回摆动，跑满迭代上限并不会更好。" % (optimize.STALL, f(optimize.STALL_TOL, 2)),
        "**可复现性**：%s，%d 项%s。评估顺序固定、不用时间戳做种子，所以并行评估不改变结果。" % (
            rep["method"], rep["items"], "逐位一致" if not rep["mismatch"] else "中有 %d 项不一致" % rep["mismatch"]),
        "**差分进化交叉验证**（种群 %d、%d 代，固定种子 %d，适应度为配平后的载荷加罚函数）：从选定方案出发%s；末代 %d 个个体里 %d 个可行且配平收敛。" % (
            de["pop"], de["gens"], de["seed"], "没有找到更好的可行解" if de["payload_fine"] <= de["seed_payload"] + 1e-6 else "找到了更好的可行解", de["pop"], last[3]),
        "**单点耗时**（%s，%s）：%d 个求解点的中位 %s s、最慢 %s s，差分进化 %s s。" % (
            tm["source"], rep["machine"], len(v), f(v[len(v) // 2]), f(v[-1]), f(tm["differential_evolution"])),
    ])


# ====================================================================== 4 最优方案
def solution(d, C):
    F, R, tl = C["F"], C["rocket"], C["F"]["tl"]
    d.h1("4  最优方案")
    d.h2("4.1  时序与飞行特征点")
    puttab(d, C, "events", "飞行特征点（数据：events_%s.csv）" % C["team"],
           ["No", "事件", "时刻 (s)", "高度 (km)", "惯性速度 (m/s)", "弹道倾角 (°)", "质量 (t)", "抛离 (t)"],
           [[str(k), e["name"], f(e["t"], 2), f(e["h"] / 1e3, 2), f(e["v"], 1), f(e["gamma"], 3), f(e["m"] / 1e3, 3), f(e["dm"] / 1e3, 1)]
            for k, e in enumerate(F["events"], start=1)], [0.05, 0.23, 0.12, 0.12, 0.14, 0.13, 0.11, 0.10], "clrrrrrr")
    ev, eb = {e["name"]: e for e in F["events"]}, {e[0]: e for e in C["loss"]["events"]["baseline"]}
    d.para("时序上，一级在 %s s 耗尽关机（高度 %s km、速度 %s m/s），%s s 后抛离一级，再 %s s 后二级一次点火；高度到 %s km 时（%s s）抛整流罩。"
           "二级一次点火工作 %s s，%s s 关机时高度 %s km、速度 %s m/s、弹道倾角 %s°，把飞行器送上远地点 500 km 的转移弹道；随后惯性滑行 %s s，"
           "%s s 二次点火只用 %s s 完成圆化，%s s 入轨。基准弹道的滑行只有 %s s，二次点火要工作 %s s（第 5 节）。" % (
               f(ev["一级关机"]["t"], 1), f(ev["一级关机"]["h"] / 1e3, 1), f(ev["一级关机"]["v"], 0), f(R.sep_delay, 0), f(R.ign_delay, 0),
               f(ev["抛整流罩"]["h"] / 1e3, 0), f(ev["抛整流罩"]["t"], 1), f(F["vector"]["tb1"], 1), f(ev["二级一次关机"]["t"], 1),
               f(ev["二级一次关机"]["h"] / 1e3, 1), f(ev["二级一次关机"]["v"], 0), f(ev["二级一次关机"]["gamma"], 1), f(F["vector"]["tcoast"], 1),
               f(ev["二级二次点火"]["t"], 1), f(tl["tf"] - tl["restart"], 1), f(tl["tf"], 1),
               f(eb["二级二次点火"][1] - eb["二级一次关机"][1], 1), f(eb["入轨(二级燃尽)"][1] - eb["二级二次点火"][1], 1)))

    d.h2("4.2  过程约束")
    rule, met, tab_ = F["rule"], F["met"], F["met_table"]
    KEYS = ("qmax", "alp_tr", "alp_max", "nx1", "nx2", "nymax", "alp_rate")
    puttab(d, C, "met", "过程约束的峰值、发生时刻与规则限值（数据：results/analysis/final.json 的 met、met_table、rule）",
           ["约束", "积分器峰值", "时刻 (s)", "traj 表列峰值", "时刻 (s)", "规则限值", "裕度（积分器）", "裕度（表列）"],
           [[MET_CN[k], fmt_met(k, met[k]), f(met["t_" + k], 2), f(tab_[k] / 1e3 if k == "qmax" else tab_[k], 4), f(tab_["t_" + k], 2), fmt_rule(k, rule[k]),
             "%s%%" % pm(100.0 * (1.0 - met[k] / rule[k]), 2), "%s%%" % pm(100.0 * (1.0 - tab_[k] / rule[k]), 2)] for k in KEYS],
           [0.19, 0.115, 0.10, 0.125, 0.10, 0.105, 0.13, 0.135], "lrrrrrrr",
           note="峰值有两种采样口径：积分器在步中点与步末采样（步长 0.1 s），抓得到峰的真实值；traj 表列峰值是交付的 traj 表（0.5 s 网格）里的最大值，"
                "即按表复算时看到的数，与独立校验器的结果逐项相同。动压单位 kPa，攻角与攻角变化率单位 ° 与 °/s，过载单位 g。")
    d.para("两种口径的差在两个窄峰上最明显：动压峰与跨声速攻角峰的真实值是 %s kPa 与 %s°，0.5 s 的网格恰好从峰旁经过，表列值是 %s kPa 与 %s°。"
           "按表复算时看到的是表列值，独立校验器按它判定；设计时用的是更保守的积分器峰值：动压的裕度是 %s%%，一级轴向过载 %s%%，跨声速攻角 %s%%。"
           "到限的是动压、跨声速攻角与一级轴向过载三项，其余四项的裕度都不小于 %s%%。" % (
               fmt_met("qmax", met["qmax"]), fmt_met("alp_tr", met["alp_tr"]), f(tab_["qmax"] / 1e3, 4), f(tab_["alp_tr"], 4),
               f(100.0 * (1.0 - met["qmax"] / rule["qmax"]), 2), f(100.0 * (1.0 - met["nx1"] / rule["nx1"]), 2), f(100.0 * (1.0 - met["alp_tr"] / rule["alp_tr"]), 2),
               f(min(100.0 * (1.0 - met[k] / rule[k]) for k in ("alp_max", "nx2", "nymax", "alp_rate")), 2)))
    # 两张高图 (弹道总览、动载) 排在这里、同占一页: 前面两张表与正文连着排, 免得图与「标题加表」的组合互相卡位、每页空出一大截
    putfig(d, C, "profile", "选定方案的弹道：高度-速度、高度与速度时间历程、程序俯仰角与弹道倾角（数字为特征点序号）")
    d.para("图 %d 是这条弹道的全貌：二级一次点火在 %s s 关机时高度 %s km、速度 %s m/s、弹道倾角 %s°，此后沿转移弹道惯性滑行，高度升到 %s km、速度降到 %s m/s，"
           "最后 %s s 的二次点火把速度补到 %s m/s；入轨点高度 %s km、弹道倾角 %s°。滑行占了全程 %s s 的 %s%%。" % (
               fig_no("profile"), f(ev["二级一次关机"]["t"], 1), f(ev["二级一次关机"]["h"] / 1e3, 1), f(ev["二级一次关机"]["v"], 0),
               f(ev["二级一次关机"]["gamma"], 1), f(ev["二级二次点火"]["h"] / 1e3, 1), f(ev["二级二次点火"]["v"], 0), f(tl["tf"] - tl["restart"], 1),
               f(ev["入轨(二级燃尽)"]["v"], 1), f(ev["入轨(二级燃尽)"]["h"] / 1e3, 2), f(ev["入轨(二级燃尽)"]["gamma"], 2), f(tl["tf"], 0),
               f(100.0 * F["vector"]["tcoast"] / tl["tf"], 0)))
    putfig(d, C, "loads", "动力段的动压-马赫数、攻角、过载与攻角变化率（数字为特征点序号，虚线为规则限值）")

    d.h2("4.3  质量收支与推力")
    M, used = F["mass"], F["mass"]["used"]
    puttab(d, C, "mass", "质量收支（数据：results/analysis/final.json 的 mass）", ["项目", "质量 (kg)"], [
        ["起飞质量 = 一级 %s + 二级 %s + 整流罩 %s + 载荷 %s" % (f(R.s1_mass, 0), f(R.s2_mass, 0), f(R.fairing_mass, 0), f(F["payload_fine"], 1)), f(M["liftoff"], 1)],
        ["一级可用推进剂（耗尽关机，全部用完）", f(used["stage1"], 1)],
        ["级间分离时抛离一级", f(M["s1_jettison"], 1)],
        ["二级一次点火耗量（其间抛离整流罩 %s t）" % f(R.fairing_mass / 1e3, 1), f(used["stage2_burn1"], 1)],
        ["二级二次点火耗量", f(used["stage2_burn2"], 1)],
        ["二级剩余推进剂（耗尽关机，为 0）", f(M["s2_remaining"], 4)],
        ["入轨质量 = 二级燃尽后质量 %s + 载荷" % f(R.s2_burnout_mass, 0), f(M["final"], 1)],
        ["载荷复算 = 入轨质量 − %s − 剩余推进剂" % f(R.s2_burnout_mass, 0), f(M["payload_recomputed"], 4)]],
        [0.66, 0.34], "lr")
    d.para("起飞质量 %s t，其中推进剂 %s t（一级 %s t、二级 %s t）。一级的推进剂全部用完，分离时抛掉 %s t；二级的推进剂分两次点火用完：一次点火 %s t"
           "（其间抛离整流罩 %s t），二次点火 %s t，燃尽时没有剩余。所以载荷就是入轨质量减去二级燃尽后的质量 %s kg，与按程序表的节流积分算出的质量收支一致（9.2 节）。" % (
               f(M["liftoff"] / 1e3, 1), f((R.s1_prop + R.s2_prop) / 1e3, 1), f(R.s1_prop / 1e3, 1), f(R.s2_prop / 1e3, 1), f(M["s1_jettison"] / 1e3, 1),
               f(used["stage2_burn1"] / 1e3, 1), f(R.fairing_mass / 1e3, 1), f(used["stage2_burn2"] / 1e3, 1), f(R.s2_burnout_mass, 0)))

    d.h2("4.4  程序表与节点数")
    d.para("飞行程序表（赛题说明表 3-6）共 %d 行，列在表 %d 里。俯仰通道 %d 个折点、偏航通道 %d 个折点（偏航“先平后斜”要 4 个折点），合计 %d 个；"
           "节流列在一级关机时刻取末端节流比，在二级点火时刻回到 1.0。" % (
               F["nodes"]["rows"], tab_no("program"), F["nodes"]["phi"], F["nodes"]["psi"], F["nodes"]["phi"] + F["nodes"]["psi"]))
    puttab(d, C, "program", "飞行程序表（数据：program_%s.csv）" % C["team"], ["T (s)", "PHI (°)", "PSI (°)", "Thr"],
           [[f(r[0], 6), f(r[1], 6), f(r[2], 6), f(r[3], 6)] for r in F["program"]], [0.25, 0.25, 0.25, 0.25], "rrrr")

    putfig(d, C, "mass_program", "质量、推力与秒流量，程序角节点与滑行段的偏航程序（参考方向随航程的旋转）")
    d.h2("4.5  入轨点轨道根数与星下点")
    o = F["orbit"]
    cells = [["时刻 $t_f$ (s)", f(o["t"], 6)], ["半长轴 a (km)", f(o["a_km"], 3)], ["偏心率 e", "%.6f" % o["e"]], ["轨道倾角 i (°)", f(o["inc"], 4)],
             ["升交点赤经 Ω (°)", f(o["raan"], 3)], ["近地点幅角 ω (°)", f(o["argp"], 3)], ["真近点角 θ (°)", f(o["ta"], 3)],
             ["近地点 / 远地点高度 (km)", "%s / %s" % (f(o["hp_km"], 3), f(o["ha_km"], 3))], ["周期 (s)", f(o["period"], 2)]]
    puttab(d, C, "orbit", "入轨点轨道根数（数据：orbit_%s.csv）" % C["team"], ["量", "数值"] * 2,      # 左右两栏排
           [cells[i] + (cells[i + 5] if i + 5 < len(cells) else ["", ""]) for i in range(5)], [0.235, 0.16, 0.235, 0.17], "lrlr", size=7.5)
    putfig(d, C, "ground", "星下点轨迹（地球固连系；数字为特征点序号）", width=report.HALF)


# ====================================================================== 5 载荷提升的来源
def origin(d, C):
    F, L, sg = C["F"], C["loss"], C["sing"]
    eo = {e[0]: e for e in L["events"]["optimized"]}
    eb = {e[0]: e for e in L["events"]["baseline"]}
    d.h1("5  载荷提升的来源")
    d.h2("5.1  与基准弹道的对比")
    putfig(d, C, "compare", "基准弹道与选定方案的对比（虚线为基准，实线为选定方案）")
    names = ("一级关机", "二级一次关机", "二级二次点火", "入轨(二级燃尽)")
    puttab(d, C, "ev2", "两条弹道在特征点处的状态（数据：results/analysis/loss.json 的 events）",
           ["事件", "基准：时刻 (s)", "高度 (km)", "速度 (m/s)", "选定方案：时刻 (s)", "高度 (km)", "速度 (m/s)"],
           [[n, f(eb[n][1], 2), f(eb[n][2] / 1e3, 1), f(eb[n][3], 1), f(eo[n][1], 2), f(eo[n][2] / 1e3, 1), f(eo[n][3], 1)] for n in names],
           [0.22, 0.14, 0.12, 0.13, 0.15, 0.12, 0.12], "lrrrrrr")

    d.h2("5.2  损失分解")
    d.para("把动力学方程点乘惯性速度方向的单位矢，各项就是恒等式里的真分量：")
    d.equation(r"$V_f-V_0=\Delta v_{ideal}-L_{steer}-L_{aero}-L_{grav}$")
    resid = max(abs(L["optimized"]["total"]["residual"]), abs(L["baseline"]["total"]["residual"]))
    d.para("其中 $\\Delta v_{ideal}=\\int(T/m)\\,\\mathrm{d}t$，$L_{steer}=\\int(T/m)(1-\\cos\\theta_T)\\,\\mathrm{d}t$（$\\theta_T$ 为推力方向与惯性速度的夹角），"
           "$L_{aero}=-\\int\\hat{\\boldsymbol{v}}\\cdot(\\boldsymbol{A}/m)\\,\\mathrm{d}t$，$L_{grav}=\\int g\\sin\\gamma\\,\\mathrm{d}t$。"
           "滑行段没有推力，$L_{grav}$ 只是爬升时惯性速度的减少，入轨点统一按式 (%d) 结算。两条弹道的恒等式残差都在 %s 以内。" % (d.n_eq, sci(resid, 1) + " m/s"))
    wins = ("stage1", "coast1", "burn1", "coast2", "burn2")
    keys = ("ideal", "gravity", "steer", "aero")
    rows = [[PHASE_CN[w]] + [f(L["baseline"]["phases"][w][k]) for k in keys] + [f(L["optimized"]["phases"][w][k]) for k in keys] for w in wins]
    rows.append(["合计"] + [f(L[s]["total"][k]) for s in ("baseline", "optimized") for k in keys])
    puttab(d, C, "loss", "损失分解（惯性速度口径，单位 m/s；数据：results/analysis/loss.json）",
           ["飞行段", "基准：理想增量", "重力损失", "转向损失", "气动损失", "选定方案：理想增量", "重力损失", "转向损失", "气动损失"], rows,
           [0.16] + [0.105] * 8, "lrrrrrrrr", size=7.5)
    bt, ot = L["baseline"]["total"], L["optimized"]["total"]
    bp, op = L["baseline"]["phases"], L["optimized"]["phases"]
    gam = next(e["gamma"] for e in F["events"] if e["name"] == "二级一次关机")
    d.para("载荷多了 %s kg，质量比变小，理想速度增量少了 %s m/s；重力损失少了 %s m/s，转向损失少了 %s m/s，气动损失多了 %s m/s。"
           "重力损失的减少几乎全部来自一级动力段（%s m/s）与二级一次点火段（%s m/s）：选定方案的一级更早转弯，攻角用到了 %s°，"
           "二级一次点火结束时的弹道倾角只有 %s°，大部分速度是在接近水平的方向上获得的。" % (
               f(F["payload_fine"] - L["payload"]["baseline"]), f(bt["ideal"] - ot["ideal"]), f(bt["gravity"] - ot["gravity"]),
               f(bt["steer"] - ot["steer"]), f(ot["aero"] - bt["aero"]), f(bp["stage1"]["gravity"] - op["stage1"]["gravity"]),
               f(bp["burn1"]["gravity"] - op["burn1"]["gravity"]), f(F["met"]["alp_max"], 2), f(gam, 2)))
    putfig(d, C, "loss", "损失分解：合计与各飞行段的重力损失")

    d.h2("5.3  弹道族与参考系奇异点")
    fam = sorted((c for c in C["cands"] if c.get("feasible") and c.get("range") and c["tag"].startswith("tb1_")), key=lambda c: c["vector"]["tb1"])
    above = sorted(float(r["tcoast"]) for r in C["pareto"] if r["feasible"] != "True" and float(r["tcoast"]) > F["vector"]["tcoast"])
    d.para("沿二级一次点火时长延续求解，载荷随点火时长单调上升（图 %d）。载荷越高，滑行越久，二次点火离发射点越远：一次点火时长 %s s 时二次点火处的航程角只有 %s°，"
           "到 %s s 时已是 %s°。式 (10) 的参考方向 $\\hat{\\boldsymbol{q}}$ 是瞄准方向在当地水平面的投影，沿瞄准方向飞过 90° 航程后它反向，"
           "推力方向在那里不再连续。所以滑行时长有上限：滑行 %s s 以上的各个网格点都求不到可行解。" % (
               fig_no("family"), f(fam[0]["vector"]["tb1"], 1), f(fam[0]["range"]["restart"], 1), f(fam[-1]["vector"]["tb1"], 1),
               f(fam[-1]["range"]["restart"], 1), f(above[0], 0) if above else "—"))
    d.para("越过奇异点也有解：把二次点火后的偏航程序角加上 180°，一次点火时长取 %s s，只重新配平就能得到载荷 %s kg 的弹道。但它不满足过程约束：滑行段推力方向与速度的夹角"
           "最大到 %s°，全程攻角变化率 %s°/s（限值 %s°/s），违反“攻角全程不超过 8°”和攻角变化率约束，所以不采用。规则内可采纳的最大载荷就是奇异点之前的这一段；"
           "求解流程把二次点火处航程角的上限设为 %s°，选定方案在上限之内。" % (
               f(sg["tb1"], 1), f(sg["payload_fine"]), f(sg["coast_alp_max"], 1), f(sg["alp_rate"], 2), f(F["rule"]["alp_rate"], 1), f(F["range_limit"], 1)))
    putfig(d, C, "family", "载荷与二次点火处航程角随一次点火时长（固定 $t_{b1}$ 的最优解）")


# ====================================================================== 6 Pareto
def pareto(d, C):
    base = C["loss"]["payload"]["baseline"]
    good = sorted((r for r in C["pareto"] if r["feasible"] == "True"), key=lambda r: float(r["tf"]))
    by = {r["tag"]: r for r in good}
    alt = alt_info(C)
    same = by[alt["tag"]]
    tf_b = next(e[1] for e in C["loss"]["events"]["baseline"] if e[0] == "入轨(二级燃尽)")
    shortest = min(float(r["tcoast"]) for r in good)
    d.h1("6  载荷—入轨时间 Pareto 前沿")
    d.para("把滑行时长固定在网格上、让一次点火时长自由，得到载荷随入轨时刻的 Pareto 前沿（图 %d）。可行的候选覆盖入轨时刻 %s s 到 %s s，载荷从 %s kg 升到 %s kg。"
           "滑行 %s s 时入轨时刻 %s s，与基准弹道的 %s s 基本相同，载荷 %s kg，比基准高 %s%%。入轨时刻更短的候选载荷明显偏低，"
           "属于另一族弹道（一次点火时长缩到 %s s 上下）；最短的可行滑行是 %s s，再短就求不到可行解。" % (
               fig_no("pareto"), f(float(good[0]["tf"]), 0), f(float(good[-1]["tf"]), 0), f(float(good[0]["payload"]), 1),
               f(float(good[-1]["payload"]), 1), f(float(same["tcoast"]), 1), f(float(same["tf"]), 1), f(tf_b, 1), f(float(same["payload"]), 1),
               f(100.0 * (float(same["payload"]) / base - 1.0), 1), f(float(good[0]["tb1"]), 0), f(shortest, 0)))
    if alt["ok"]:
        d.para("图 %d 上标出了两个代表点：选定方案（%s kg，入轨 %s s）与%s（%s kg，入轨 %s s）。后者是飞行时间口径的备选（第 1 节），"
               "它的四份数据由一键流程一并导出，独立校验器 %d 项%s。" % (
                   fig_no("pareto"), f(C["F"]["payload_fine"], 1), f(C["F"]["tl"]["tf"], 1), SAME_CN, alt["payload"], alt["tf"], alt["checks"],
                   "核验全部通过" if not alt["failed"] else "核验中有 %d 项未通过" % alt["failed"]))
    putfig(d, C, "pareto", "载荷随入轨时刻（可行候选）", width=report.HALF)
    pick = [t for t in ("tb1_195.20", "tb1_195.00", "tb1_194.50", "tcoast_1100.00", "tcoast_900.00", "tcoast_700.00", "tcoast_500.00", alt["tag"],
                        "tcoast_250.00", "tcoast_160.00") if t in by]
    note = {C["F"]["tag"]: "主方案"}
    if alt["ok"]:
        note[alt["tag"]] = SAME_CN
    puttab(d, C, "pareto", "载荷—入轨时刻的代表点（数据：results/pareto_payload_vs_time.csv）",
           ["候选", "一次点火 (s)", "滑行 (s)", "入轨时刻 (s)", "载荷 (kg)", "比基准", "备注"],
           [[by[t]["tag"], by[t]["tb1"], by[t]["tcoast"], by[t]["tf"], by[t]["payload"], "%s%%" % pm(100.0 * (float(by[t]["payload"]) / base - 1.0), 1),
             note.get(t, "")] for t in pick], [0.22, 0.12, 0.12, 0.14, 0.14, 0.11, 0.15], "lrrrrrl",
           note="候选名是求解时的标签：tb1_ 开头的点固定一次点火时长，tcoast_ 开头的点固定滑行时长。备注里的%s满足全部约束，数据可由代码包重新生成。" % SAME_CN)


# ====================================================================== 7 敏感性
def sensitivity(d, C):
    F, S = C["F"], C["sens"]
    res = {r["case"]: r for r in S["resolved"]}
    first = {r["case"]: r for r in S["first_order"]}
    ref = res["名义（不做改动，同一流程）"]["payload_fine"]
    half = lambda a, b: 0.5 * (res[a]["payload_fine"] - res[b]["payload_fine"])  # noqa: E731
    d.h1("7  敏感性分析")
    d.h2("7.1  模型参数、约束限值与入轨目标")
    d.para("灵敏度分两种口径。一阶口径：设计不变，只重新配平四项终端条件，最优点处一阶上等价于重新优化。重新优化口径：在改动后的模型、限值或目标下从同一个起点再优化一遍，"
           "是精确值。两种口径都在安全起点上做：安全起点是延续路径上二次点火处航程角不超过 %s° 的载荷最大的可行点（一次点火时长 %s s，载荷 %s kg）。"
           "重新优化时固定一次点火时长，各情形与不做改动的名义情形用同一流程，表里的载荷差是相对名义情形的。之所以不直接在选定方案上做，是因为它离参考系奇异点不到 1°，"
           "模型一有扰动，只动 4 个配平分量的牛顿迭代就会跨过奇异点而发散。" % (
               f(F["safe_range"], 1), f(S["tb1"], 1), f(S["payload_start"], 1)))
    putfig(d, C, "sensitivity", "灵敏度的重新优化结果与一阶估计（空心圆为一阶估计，灰色为不可行或超出规则限值）")
    rows = []
    for r in S["resolved"]:
        if r["case"].startswith(robust.COST_PREFIX):       # 裕度代价的三个情形列在 8.5 节
            continue
        fo = first.get(r["case"])
        flag = "" if (r["feasible"] and not r.get("over_rule")) else ("不可行" if not r["feasible"] else "超出规则限值")
        rows.append([r["case"], f(r["payload_fine"], 1), pm(r["payload_fine"] - ref) if r["feasible"] else "—",
                     pm(fo["payload_fine"] - S["payload_start"]) if (fo and fo["trim_res"] < 1e-2) else "—", flag])
    puttab(d, C, "sens", "灵敏度：重新优化与一阶估计的载荷变化（kg；数据：results/analysis/sensitivity.json）",
           ["情形", "载荷 (kg)", "重新优化：变化", "一阶估计：变化", "备注"], rows, [0.40, 0.16, 0.18, 0.16, 0.10], "lrrrl", size=7.5,
           note="“限值收紧 / 放宽 5%”是在内缩限值的基础上改动，是假想情形；放宽后的解会超出规则限值。另有三个“动压与跨声速攻角限值同时收紧”的情形（裕度的载荷代价），列在 8.5 节。")
    corner = res["容差盒下限角点"]
    eb_lo = next(c["eb_lo"] for c in S["case_setup"] if c.get("eb_lo") is not None)
    r_eb = res["节流下限提高到 %s" % eb_lo]
    d.para("载荷对比冲最敏感：两级比冲变化 1%%，载荷变化约 %s kg；推力变化 1%%（比冲不变）只有约 %s kg，因为总冲没变，只是燃烧时间长短不同。"
           "到限的三个约束里，动压限值变动 5%% 影响约 %s kg，一级轴向过载限值约 %s kg；跨声速攻角与攻角限值在这个点上几乎不起作用。"
           "入轨目标高度每高 20 km，载荷少约 %s kg；倾角偏离 0.5° 少约 %s kg。把终端条件挪到规则容差盒的下限角点（高度 %s km、速度 %s m/s）能多 %s kg，"
           "但那是近地点约 %s km 的椭圆轨道，与“500 km 圆轨道”的目标不符，本方案不这样做。节流下限若提高到 %s，一级燃尽端的轴向过载压不到 4 g 以内，"
           "固定一次点火时长时求不到可行解（越界项：%s）。" % (
               f(half("两级比冲 +1%", "两级比冲 -1%")), f(half("两级推力 +1%（比冲不变）", "两级推力 -1%（比冲不变）")),
               f(half("动压限值放宽 5%", "动压限值收紧 5%")), f(half("一级轴向过载限值放宽 5%", "一级轴向过载限值收紧 5%")),
               f(half("目标高度 480 km", "目标高度 520 km")), f(half("目标倾角 54.5 度", "目标倾角 55.5 度")),
               f(S["corner_target"]["h"] / 1e3, 1), f(S["corner_target"]["v"], 1), f(corner["payload_fine"] - ref),
               f(perigee(corner["endpoint"], C["rocket"]), 0), f(eb_lo, 2), "、".join(MET_CN.get(k, k) for k in r_eb["violations"])))

    rows_l = [r for r in C["layouts"] if r["feasible"] == "True"]
    d.h2("7.2  节点数")
    plain = [r for r in rows_l if r["n_psi"] == "0"]
    main = next(r for r in rows_l if r["layout"] == "P8Y2")
    d.para("在同一一次点火时长（%s s）下比较了 %d 种节点布局，各自的最大载荷见图 %d 与表 %d。不用偏航时，俯仰折点从 %d 个增加到 %d 个，载荷只再涨 %s kg；"
           "用偏航能再多一些，但偏航通道的平段也要占折点。选定布局 P8Y2 的两通道折点合计恰为 %d，是两种节点数读法都合规的布局里载荷最高的。" % (
               f(float(rows_l[0]["tb1"]), 0), len(rows_l), fig_no("layouts"), tab_no("layouts"), min(int(r["n_phi"]) for r in plain),
               max(int(r["n_phi"]) for r in plain), f(max(float(r["payload"]) for r in plain) - min(float(r["payload"]) for r in plain), 1),
               int(main["k_phi"]) + int(main["k_psi"])))
    putfig(d, C, "layouts", "节点数敏感性", width=report.HALF)
    cells = [[r["layout"], r["k_phi"], r["k_psi"], str(int(r["k_phi"]) + int(r["k_psi"])), r["n_rows"], r["payload"]] for r in rows_l]
    half = -(-len(cells) // 2)                                  # 左右两栏排 (右栏接着左栏往下数), 行数减半
    puttab(d, C, "layouts", "各节点布局的最大载荷（数据：results/analysis/layout_sensitivity.csv）",
           ["布局", "俯仰折点", "偏航折点", "折点合计", "行数", "载荷 (kg)"] * 2,
           [cells[i] + (cells[i + half] if i + half < len(cells) else [""] * 6) for i in range(half)],
           [0.105, 0.072, 0.072, 0.072, 0.055, 0.104] * 2, "lccccr" * 2, size=7.0,
           note="布局名里的数字是俯仰、偏航两通道的节点数，T 表示带节流降推。这些是探索阶段的存档解，重新积分核对后列出，不是一键流程重新优化的。")


def sensitivity2(d, C):
    rob, lim = C["rob"]["rows"], C["lim"]
    step = max(abs(r["dh"]) for r in rob if r["case"].startswith("积分步长"))
    aero = max(abs(r["dh"]) for r in rob if r["case"].startswith("气动"))
    isp = [r for r in rob if r["case"].startswith("两级比冲")]
    i_max = max(isp, key=lambda r: abs(r["dh"]))
    v_seco1 = next(e["v"] for e in C["F"]["events"] if e["name"] == "二级一次关机")
    d.h2("7.3  数值鲁棒性")
    d.para("设计不变、不重新配平，只改积分步长或给模型与初值一个微小扰动，看终端状态偏移多少（表 %d）。步长从 0.5 s 改成 0.1~1.0 s，终端高度最多变 %s m；"
           "气动系数整体偏差 0.01%%，终端高度变 %s m 左右；都在规则容差（高度 %s km、速度 %s m/s）的很小分数之内。"
           "两级比冲偏差 0.1%% 时情况不同：开环飞行的终端高度偏差达到 %s km，超过了 %s km 的容差。原因是长滑行把一次关机处的速度误差放大了——"
           "换算下来，一次关机速度每差 1 m/s，入轨高度差约 %s km。比赛里模型是确定的，交付的是模型内的弹道；实际飞行中这类偏差要靠制导闭合，"
           "这是长滑行弹道的固有特点。" % (
               tab_no("rob"), f(step), f(aero), f(lim.dh / 1e3, 0), f(lim.dv, 0), f(abs(i_max["dh"]) / 1e3, 1), f(lim.dh / 1e3, 0),
               f(abs(i_max["dh"]) / 1e3 / (0.001 * v_seco1), 1)))
    puttab(d, C, "rob", "数值鲁棒性：设计不变时的终端偏移（数据：results/analysis/robustness.json）",
           ["扰动", "高度 (m)", "速度 (m/s)", "弹道倾角 (°)", "轨道倾角 (°)"],
           [[r["case"], pm(r["dh"], 2), pm(r["dv"], 4), pm(r["dgamma"], 5), pm(r["dinc"], 5)] for r in rob],
           [0.34, 0.17, 0.17, 0.16, 0.16], "lrrrr", size=7.5)


# ====================================================================== 8 拓展模块
def extensions(d, C):
    J, rec, lim = C["j2"], C["rec"], C["lim"]
    d.h1("8  拓展模块")
    d.h2("8.1  J2 引力场精化")
    df, db, dr = J["final"]["deviation"], J["baseline"]["deviation"], J["drift"]
    d.para("把地球非球形引力的 J2 项（赛题说明式 4-5）加进动力学，设计不变时重新积分，入轨点状态会偏移（表 %d）。偏移主要在轨道倾角上：选定方案飞行 %s s，"
           "轨道倾角偏了 %s°，相当于规则容差 %s° 的 %s%%；基准弹道飞行时间短，偏移小一些。在 J2 场中只重新配平就能闭合终端条件（配平残差 %s），代价是载荷减少 %s kg。"
           "入轨后 J2 使升交点赤经每天漂移 %s°、近地点幅角每天漂移 %s°（一阶长期项），轨道维持时要考虑。" % (
               tab_no("j2"), f(C["F"]["tl"]["tf"], 0), pm(df["dinc"], 4), f(lim.dinc, 1), f(100.0 * abs(df["dinc"]) / lim.dinc, 0),
               sci(J["retrimmed"]["trim_res"], 1), f(abs(J["retrimmed"]["d_payload"]), 1), f(dr["raan_deg_day"], 3), f(dr["argp_deg_day"], 3)))
    puttab(d, C, "j2", "J2 精化：设计不变时计入 J2 的终端偏差（数据：results/analysis/j2.json）", ["量", "基准弹道", "选定方案", "规则容差"], [
        ["高度偏差 (m)", pm(db["dh"], 1), pm(df["dh"], 1), f(lim.dh, 0)],
        ["速度偏差 (m/s)", pm(db["dv"], 3), pm(df["dv"], 3), f(lim.dv, 1)],
        ["弹道倾角偏差 (°)", pm(db["dgamma"], 5), pm(df["dgamma"], 5), f(lim.dgamma, 1)],
        ["轨道倾角偏差 (°)", pm(db["dinc"], 5), pm(df["dinc"], 5), f(lim.dinc, 1)]], [0.30, 0.23, 0.23, 0.24], "lrrr")

    d.h2("8.2  回收预留")
    d.para("设一级为返回预留 %s m/s 的速度增量，按一级真空比冲折算成推进剂（取一级干重为返回质量），这部分推进剂随一级抛离、不参与上升。"
           "其余设计不变、只重新配平，载荷损失见表 %d 与图 %d(b)。" % (" 与 ".join(f(r["dv"], 0) for r in rec["rows"]), tab_no("rec"), fig_no("j2")))
    puttab(d, C, "rec", "回收预留（数据：results/analysis/recovery.json）", ["预留 Δv (m/s)", "预留推进剂 (kg)", "载荷 (kg)", "载荷变化 (kg)"],
           [[f(r["dv"], 0), f(r["m_reserve"], 1), f(r["payload_fine"], 1), pm(r["d_payload"], 1)] for r in rec["rows"]], [0.22, 0.28, 0.25, 0.25], "rrrr")
    putfig(d, C, "j2", "J2 精化与回收预留")


# ====================================================================== 8.3 风扰动 (拓展模块 2)
WIND_CN = dict(qmax="动压", alp_tr="跨声速攻角", alp_atm="攻角（大气段）", alp_vac="攻角（真空段）", nx1="一级轴向过载", nx2="二级轴向过载",
               nymax="法向过载", alp_rate="攻角变化率")
WIND_KEYS = ("qmax", "alp_tr", "alp_atm", "alp_vac", "nx1", "nx2", "nymax", "alp_rate")
DEV_CN = dict(dh="入轨高度 Δh (km)", dv="入轨速度 ΔV (m/s)", dgamma="弹道倾角 Δγ (°)", dinc="轨道倾角 Δi (°)")
DEV_SCALE = dict(dh=1e-3, dv=1.0, dgamma=1.0, dinc=1.0)


def wind_ext(d, C):
    """拓展模块 2: 风扰动鲁棒性 (蒙特卡洛打靶). 全部数字读自 results/analysis/wind_mc.json."""
    M = C["mc"]
    mod, tol, W = M["model"], M["tolerance"], M["wind"]
    full, rnd, mo = M["cases"]["full"], M["cases"]["random"], M["mean_only"]
    gate = mod["gate_vair"]
    d.h2("8.3  风扰动鲁棒性")

    def fw(k, v):                                                  # 约束峰值的显示值 (动压换成 kPa)
        return f(v / 1e3 if k == "qmax" else v, 3)

    def fv(k, v, signed=True):                                     # 偏差的显示值 (高度换成 km)
        return (pm if signed else f)(v * DEV_SCALE[k], 2 if k in ("dh", "dv") else 3)

    def mean_speed(h):
        for (h0, v0, _), (h1, v1, _) in zip(tab, tab[1:]):
            if h0 <= h <= h1:
                return v0 + (v1 - v0) * (h - h0) / (h1 - h0)
        return tab[-1][1]

    tab = mod["mean_profile"]
    jet = max(tab, key=lambda r: r[1])
    d.para("数据包没有风的数据，这里的风场是申报的工程近似（参数见表 %d，全部写在代码 src/wind.py 的顶部），不是发射场的实测风。把大气看成相对地面流动的空气，"
           "风速只随高度变化，箭体沿弹道依次穿过各层。风剖面由三部分叠加：分层平均风廓线（%s km 处最强，%s m/s），每 %g km 一个随机节点的扰动"
           "（相邻节点之间的斜率就是随机切变），以及“1-cos”形的离散阵风。风只通过相对气流进入气动力，%s km 以上气动关闭，风也就不再起作用。" % (
               tab_no("wind_model"), f(jet[0], 0), f(jet[1], 0), mod["knot_step_km"], f(H_CUT / 1e3, 0)))
    i11, i2 = W["stat_h_km"].index(11.0), W["stat_h_km"].index(2.0)
    sp = W["speed"]
    puttab(d, C, "wind_model", "风场与打靶的申报参数（数据：results/analysis/wind_mc.json 的 model）", ["项目", "取值"], [
        ["平均风的水平速度", "高度 %s km 处依次是 %s m/s" % (
            "、".join("%g" % h for h in (0.0, 5.0, 11.0, 20.0, 34.0, 50.0, 80.0)), "、".join("%g" % mean_speed(h) for h in (0.0, 5.0, 11.0, 20.0, 34.0, 50.0, 80.0)))],
        ["平均风的吹向（方位角）", "%g°（地面）到 %g°（高空）" % (tab[0][2], tab[-2][2])],
        ["随机扰动", "节点间距 %g km；水平标准差 = %g × 平均风速 + %g m/s（11 km 处 %s m/s），垂直标准差 %g m/s" % (
            mod["knot_step_km"], mod["sig_frac"], mod["sig_floor"], f(mod["sig_frac"] * mean_speed(11.0) + mod["sig_floor"], 1), mod["sig_w"])],
        ["阵风", "平均 %g 个，中心高度在 0~%g km 均匀分布，全波长 %g~%g km，每个以 %g%% 的概率出现" % (
            mod["n_slot"] * mod["p_gust"], mod["gust_top_km"], mod["gust_len_km"][0], mod["gust_len_km"][1], 100.0 * mod["p_gust"])],
        ["阵风的幅值", "水平分量半正态，尺度 %g m/s；垂直分量正态，尺度 %g m/s；方向在水平面内均匀" % (mod["gust_sigma"], mod["gust_w_sigma"])],
        ["高空收缩", "%g km 以上线性收到 0（86 km 处为 0）" % mod["taper_top_km"]],
        ["样本与随机数", "%d 个样本，第 k 个用 default_rng([%d, k])，与优化器的种子无关" % (mod["n"], mod["seed"])],
        ["积分与统计", "步长 %g s（滑行段 %g s），每 %g s 采样逐点取峰值；攻角与攻角变化率自空速 %g m/s 起统计" % (
            mod["dt"], mod["dt_coast"], mod["record"], gate)]], [0.28, 0.72], "ll", size=7.5,
        note="按这个模型抽出的剖面，水平风速在 11 km 处的均值是 %s m/s、95%% 分位 %s m/s、最大 %s m/s；2 km 处是 %s、%s、%s m/s。" % (
            f(sp["mean"][i11], 1), f(sp["p95"][i11], 1), f(sp["max"][i11], 1), f(sp["mean"][i2], 1), f(sp["p95"][i2], 1), f(sp["max"][i2], 1)))
    putfig(d, C, "wind_profile", "风场示例：(a) 水平风随高度；(b) 名义弹道沿程所见的顺航向与侧向风（点线为跨声速攻角峰与最大动压时刻）")

    d.para("打靶时设计完全不变（程序表、时序、发射方位角都不动），每个样本抽一条风剖面，统计入轨偏差与约束越界。有两点口径需要说明。其一，攻角与攻角变化率从空速达到 "
           "%g m/s 起统计：起飞后头十几秒上升速度还小，上升速度 30 m/s 时 5 m/s 的横风就对应 9.5° 的攻角，而那里的动压不到限值的 1%%，攻角没有工程意义；"
           "不设起算速度时，全程口径下攻角的越界概率是 %s%%，峰值都出现在起飞后的头几秒。其二，做了两组样本：“全额风”是平均风加随机部分；“只含随机部分”把平均风去掉，"
           "相当于发射前按当日风做了风修正之后剩下的散布（一阶近似：没有重新设计带风的程序，只是把可预测的部分从扰动里去掉）。" % (
               gate, f(100.0 * full["all_flight"]["alp_all"]["p_violation"], 0)))
    rows = []
    for k in ("dh", "dv", "dgamma", "dinc"):
        a, b = full["dispersion"][k], rnd["dispersion"][k]
        rows.append([DEV_CN[k], "±%g" % (tol[k] * DEV_SCALE[k]), fv(k, mo["dev"][k])] + [fv(k, a[s], s == "mean") for s in ("mean", "std", "p99", "max_abs")]
                    + [fv(k, b[s], s == "mean") for s in ("mean", "std", "p99", "max_abs")])
    puttab(d, C, "wind_disp", "风扰动下的入轨偏差（相对无风的名义弹道；数据：results/analysis/wind_mc.json）",
           ["量", "容差", "只有平均风", "全额风：均值", "标准差", "99% 分位", "最大", "随机部分：均值", "标准差", "99% 分位", "最大"], rows,
           [0.14, 0.07, 0.09, 0.09, 0.08, 0.08, 0.08, 0.10, 0.08, 0.08, 0.08], "lrrrrrrrrrr", size=7.0,
           note="均值带符号；99% 分位与最大值取绝对值。“随机部分”即只含随机部分的那组。")
    putfig(d, C, "wind_dispersion", "风扰动下的终端散布（%d 个样本，虚线为规则容差）：(a) 高度-速度平面；(b) 弹道倾角-轨道倾角平面；(c) 高度偏差的分布" % mod["n"])
    rows = []
    for k in WIND_KEYS:
        a, b = full["constraints"][k], rnd["constraints"][k]
        rows.append([WIND_CN[k], fw(k, a["limit"]), fw(k, a["nominal"]), "%.1f%%" % (100.0 * a["p_violation"]), fw(k, a["p99"]),
                     "+" + fw(k, a["max_excess"]) if a["n_violation"] else "—", "%.1f%%" % (100.0 * b["p_violation"]), fw(k, b["p99"]),
                     "+" + fw(k, b["max_excess"]) if b["n_violation"] else "—"])
    puttab(d, C, "wind_viol", "风扰动下的约束越界（数据：results/analysis/wind_mc.json）",
           ["约束", "限值", "无风", "全额风：越界概率", "99% 分位", "最大越界", "随机部分：越界概率", "99% 分位", "最大越界"], rows,
           [0.19, 0.075, 0.075, 0.12, 0.09, 0.09, 0.145, 0.10, 0.105], "lrrrrrrrr", size=7.5,
           note="动压单位 kPa，攻角与攻角变化率单位 ° 与 °/s，过载单位 g。99% 分位是各样本峰值分布的分位数；最大越界是超过限值的最大量，没有样本越界时记 —。")
    putfig(d, C, "wind_violation", "风扰动下的约束越界：(a) 各约束的越界概率；(b) 各样本的峰值相对限值的偏差（越界为正）")

    q, tr = W["key_times"]["qmax"], W["key_times"]["alp_tr"]
    met_tab = C["F"]["met_table"]                                # 裕度用表 7 的“traj 表列峰值”那一组数 (打靶的无风弹道是 0.5 s 步长, 第四位小数略有出入, 不用它)
    mq, mt = (100.0 * (1.0 - met_tab[k] / tol[k]) for k in ("qmax", "alp_tr"))
    w_q = 0.5 * (mq / 100.0) * q["v_air"]                             # 把动压裕度用完所需的逆风: 动压正比于相对气流速度的平方
    w_t = (mt / 100.0 * tol["alp_tr"]) * math.pi / 180.0 * tr["v_air"]   # 把跨声速攻角裕度用完所需的侧风
    isp = max((r for r in C["rob"]["rows"] if r["case"].startswith("两级比冲")), key=lambda r: abs(r["dh"]))
    v_seco1 = next(e["v"] for e in C["F"]["events"] if e["name"] == "二级一次关机")
    km_per = abs(isp["dh"]) / 1e3 / (0.001 * v_seco1)
    df, dr_ = full["dispersion"], rnd["dispersion"]
    d.para("全额风下，入轨高度平均偏 %s km（标准差 %s km，绝对值的 99%% 分位 %s km），入轨速度平均偏 %s m/s，轨道倾角平均偏 %s°。去掉平均风之后均值只剩 %s km，"
           "散布来自随机部分：标准差 %s km，绝对值的 99%% 分位 %s km。按 7.3 节的换算（一次关机速度每差 1 m/s，入轨高度差约 %s km），这相当于一次关机处约 %s m/s 的"
           "速度误差。四项终端条件同时落在容差内的样本，全额风占 %s%%，只含随机部分占 %s%%。" % (
               fv("dh", df["dh"]["mean"]), f(df["dh"]["std"] / 1e3, 2), f(df["dh"]["p99"] / 1e3, 2), fv("dv", df["dv"]["mean"]), fv("dinc", df["dinc"]["mean"]),
               fv("dh", dr_["dh"]["mean"]), f(dr_["dh"]["std"] / 1e3, 2), f(dr_["dh"]["p99"] / 1e3, 2), f(km_per, 1), f(dr_["dh"]["std"] / 1e3 / km_per, 1),
               f(100.0 * full["within_box"], 1), f(100.0 * rnd["within_box"], 1)))
    d.para("约束越界集中在动压与跨声速攻角上，原因是没有余量：按 traj 表列口径，选定方案这两项的裕度只有 %s%% 与 %s%%（跨声速攻角按积分器步中点采样的"
           "真峰值算是 %s%%，见表 %d）。最大动压处（%s s、%s km，相对气流速度约 %s m/s）%s m/s 的逆风就把动压裕度用完，跨声速攻角峰处（%s s、%s km）%s m/s 的侧风"
           "就把攻角裕度用完；而这两个高度上随机部分的顺航向、侧向分量的标准差分别是 %s 与 %s m/s。" % (
               f(mq, 2), f(mt, 2), f(100.0 * (1.0 - C["F"]["met"]["alp_tr"] / C["F"]["rule"]["alp_tr"]), 2), tab_no("met"),
               f(q["t"], 1), f(q["h"] / 1e3, 1), f(q["v_air"], 0), f(w_q, 1), f(tr["t"], 1), f(tr["h"] / 1e3, 1), f(w_t, 2),
               f(q["along"]["std"], 1), f(tr["cross"]["std"], 1)) +
           "所以扣掉平均风之后，动压与跨声速攻角的越界概率仍有 %s%% 与 %s%%。全额风下，平均风在最大动压处沿航向的分量是 %s m/s（正值为顺风），动压的越界概率是 %s%%；"
           "侧向分量的均值是 %s m/s，跨声速攻角的越界概率是 %s%%。" % (
               f(100.0 * rnd["constraints"]["qmax"]["p_violation"], 1), f(100.0 * rnd["constraints"]["alp_tr"]["p_violation"], 1),
               f(q["along_mean_only"], 1), f(100.0 * full["constraints"]["qmax"]["p_violation"], 1),
               f(tr["cross_mean_only"], 1), f(100.0 * full["constraints"]["alp_tr"]["p_violation"], 1)))
    d.para("真空段的攻角是推力方向与速度的夹角，没有气动载荷的含义，限值同样是 8°。全额风下它的中位数是 %s°，越界概率 %s%%；只含随机部分时是 %s%%。"
           "这正是因为选定方案离参考系奇异点近（5.3 节）：参考方向随位置转动，在 90° 航程附近转得极快，弹道偏离一点，滑行段里的推力方向相对速度就偏出很多。"
           "其余各项在全部样本里都没有越界：一级轴向过载、二级轴向过载、法向过载、攻角变化率的最大值分别是 %s、%s、%s g 与 %s°/s。" % (
               fw("alp_vac", full["constraints"]["alp_vac"]["p50"]), f(100.0 * full["constraints"]["alp_vac"]["p_violation"], 1),
               f(100.0 * rnd["constraints"]["alp_vac"]["p_violation"], 1),
               *[fw(k, max(full["constraints"][k]["max"], rnd["constraints"][k]["max"])) for k in ("nx1", "nx2", "nymax", "alp_rate")]))
    sc = M["step_check"]
    d.para("入轨高度偏差最大的 1%% 的样本（%d 个）用 %g s 的步长复核，高度偏差最多改变 %s m，是散布标准差的 %s%%，步长不影响上面的结论。" % (
        sc["n"], sc["dt"], f(sc["max_change"]["dh"], 2), f(100.0 * sc["max_change_over_std"]["dh"], 3)))
    d.para("这些数字说明：按无风大气优化出来的开环程序对风几乎没有裕度，这是把动压与攻角推到限值附近的代价。实际飞行中有三道环节处理风：发射前按当日实测风做风修正，"
           "把可预测的部分抵消掉（对应上面的“只含随机部分”）；飞行中由制导关闭终端条件，由减载控制抑制风致攻角；设计上给动压与攻角留出的裕度要盖得住风的预报误差。"
           "本模块是开环评估，没有模拟这三道环节，给出的越界概率应看作上限。它的局限还有：风场参数是申报的工程近似；阵风的全波长取 %g~%g km，更短的阵风在 %g s 的步长下"
           "分辨不出来；箭体的姿态响应没有建模。" % (mod["gust_len_km"][0], mod["gust_len_km"][1], mod["dt"]))
    closure_ext(d, C)


# ====================================================================== 8.3 节末尾: 制导闭合的代价
CASE_SHORT = dict(random="只含随机部分", full="全额风")


def closure_ext(d, C):
    """制导闭合的等效评估: 一阶闭合与精确配平复核. 全部数字读自 results/analysis/wind_closure.json; 没有这个结果时如实说明."""
    CL = C["closure"]
    d.para("**制导闭合的代价**　上面的越界概率与散布都是开环评估的结果。实际飞行中制导会关闭终端条件。这里不模拟制导律，只用配平估算闭合的代价："
           "在选定方案处，把每个风样本的终端偏差 $\\mathrm{dev}$ 用四个配平分量 $\\boldsymbol{w}$（载荷、方位角、滑行时长、一次关机俯仰角）的一阶代价吸收，"
           "$\\Delta\\boldsymbol{w}=-\\boldsymbol{J}^{-1}\\,\\mathrm{dev}$，雅可比 $\\boldsymbol{J}=\\partial(h_f,\\,V_f,\\,\\gamma_f,\\,i_f)/\\partial\\boldsymbol{w}$ 用中心差分求。这与 7.1 节的一阶口径是同一个思想（最优点处重新优化一阶上等价于只重新配平）；"
           "载荷在这里是个等效量，对应二级燃尽时多剩或少剩的推进剂。")
    if CL is None:
        d.para("本次运行没有这一项的结果（results/analysis/wind_closure.json 不存在），下面的数字缺失。")
        return

    def loss(key, case):
        return CL[key]["first_order"]["cases"][case]["loss"]

    def cmp_(key, case):
        return CL[key]["compare"][case]

    rows = []
    for key, cn in (("final", "选定方案"), ("safe", "安全起点")):
        for case in ("random", "full"):
            ls, cp = loss(key, case), cmp_(key, case)
            ex = cp["loss_exact"]
            rows.append(["%s，%s" % (cn, CASE_SHORT[case]), pm(ls["mean"]), f(ls["std"]), f(ls["p95"]), f(ls["p99"]), f(ls["max"])]
                        + [(pm(ex["mean"]) if j == "mean" else f(ex[j])) if cp["n_ok"] else "—" for j in ("mean", "std", "max")]
                        + ["%d/%d" % (cp["n_ok"], cp["n"])])
    puttab(d, C, "closure", "制导闭合后的载荷代价（kg，正值为载荷减少；数据：results/analysis/wind_closure.json）",
           ["设计点与样本组", "一阶：均值", "标准差", "95% 分位", "99% 分位", "最大", "精确配平：均值", "标准差", "最大", "收敛"],
           rows, [0.215, 0.085, 0.075, 0.085, 0.085, 0.075, 0.105, 0.08, 0.075, 0.08], "lrrrrrrrrc", size=7.0,
           note="一阶估计用了该组的全部样本（选定方案 %d 个、安全起点 %d 个）；分位数带符号，读作“这么多比例的样本载荷损失不超过这个数”。"
                "精确配平在选定方案上每组取终端偏差最大的 %d 个与随机抽取的 %d 个样本，在安全起点上取最大的 %d 个与随机抽取的 %d 个；"
                "统计只计收敛的，“收敛”一列是收敛的样本数与总数。" % (
                    CL["final"]["first_order"]["cases"]["random"]["n"], CL["safe"]["first_order"]["cases"]["random"]["n"],
                    CL["final"]["model"]["n_top"], CL["final"]["model"]["n_random"], CL["safe"]["model"]["n_top"], CL["safe"]["model"]["n_random"]))
    lr, lf = loss("final", "random"), loss("final", "full")
    d.para("选定方案处，只含随机部分时闭合后的载荷代价均值 %s kg、标准差 %s kg，95%% 的样本不超过 %s kg，99%% 不超过 %s kg，最大 %s kg；"
           "全额风下标准差 %s kg、99%% 分位 %s kg。8.3 节里 %s km 的入轨高度散布，折成载荷只是几十公斤。" % (
               pm(lr["mean"]), f(lr["std"]), f(lr["p95"]), f(lr["p99"]), f(lr["max"]), f(lf["std"]), f(lf["p99"]),
               f(C["mc"]["cases"]["random"]["dispersion"]["dh"]["std"] / 1e3, 2)))
    fr, ff, sr, sf = cmp_("final", "random"), cmp_("final", "full"), cmp_("safe", "random"), cmp_("safe", "full")
    pct = lambda x: f(100.0 * x, 1) if x is not None else "—"       # noqa: E731
    worst = max(z["rms_over_std"] for z in (fr, ff, sr, sf) if z["rms_over_std"] is not None) if any(z["n_ok"] for z in (fr, ff, sr, sf)) else None
    d.para("精确配平的复核见表 %d。选定方案处，只含随机部分有 %d/%d 个样本收敛，收敛样本上精确配平与一阶估计的载荷代价相差均方根 %s kg（一阶标准差的 %s%%），最大 %s kg；"
           "全额风下 %d/%d 个收敛，不收敛的样本残差停在 %s 到 %s（以规则容差的 1%% 为 1）。原因在这个设计本身：它离参考系奇异点不到 1°（5.3 节），"
           "风把入轨点吹偏之后，只动四个配平分量收不回来，与 7.1 节不在选定方案上做灵敏度是同一件事。作为对照，在安全起点上（二次点火处航程角 %s°）配平能收敛："
           "只含随机部分 %d/%d、全额风 %d/%d，精确配平与一阶估计相差均方根 %s kg 与 %s kg（一阶标准差的 %s%% 与 %s%%）。"
           "所以一阶估计的非线性误差不超过一阶标准差的 %s%%，表里的载荷代价以一阶估计为准。" % (
               tab_no("closure"), fr["n_ok"], fr["n"], f(fr["diff"]["rms"], 2) if fr["n_ok"] else "—", pct(fr["rms_over_std"]),
               f(fr["diff"]["max_abs"], 2) if fr["n_ok"] else "—", ff["n_ok"], ff["n"],
               ("%.2f" % ff["trim_res_min_failed"]) if ff["n_failed"] else "—", ("%.2f" % ff["trim_res_max_failed"]) if ff["n_failed"] else "—",
               f(CL["safe"]["range"]["restart"], 1) if CL["safe"].get("range") else "—", sr["n_ok"], sr["n"], sf["n_ok"], sf["n"],
               f(sr["diff"]["rms"], 2) if sr["n_ok"] else "—", f(sf["diff"]["rms"], 2) if sf["n_ok"] else "—", pct(sr["rms_over_std"]), pct(sf["rms_over_std"]),
               pct(worst)))


# ====================================================================== 8.5 鲁棒设计权衡
def robust_ext(d, C):
    """鲁棒设计权衡: 约束裕度是算过的设计选择. 数字读自 results/analysis/robust_margin.json、backup_robust.json、wind_mc.json、
    robust_wind_mc.json 与 robust_wind_mc_iter1.json (第一次迭代设计的打靶)."""
    M, mc, F, B, BR = C["margin"], C["mc"], C["F"], (C["margin"] or {}).get("backup"), C["backup_robust"]
    d.h2("8.5  鲁棒设计权衡")
    if M is None:
        d.para("本次运行没有鲁棒设计权衡的结果（results/analysis/robust_margin.json 不存在）。")
        return
    two = bool(B and B.get("iterations") and len(B["iterations"]) >= 2)      # 做了第二次迭代
    IT1 = "第一次迭代的设计"
    d.para("8.3 节的结论是：按无风大气优化出来的开环程序对风几乎没有裕度。这一节把它变成有数的设计选择：要多大裕度才能把风致越界概率压到目标值，"
           "这些裕度要花多少载荷，这样的设计能不能通过独立校验器。取“只含随机部分”那组样本（发射前按当日风做了风修正之后剩下的散布）：逐样本的风致增量 = 样本峰值 − 名义峰值，"
           "名义峰值不超过“规则限值 − 增量的 95%% 分位数”时，越界概率不超过 5%%。这里先假设增量是加性的，近似不随名义峰值变化；本节末尾用求出的设计的打靶检验这条假设%s。" % (
               "，不成立时迭代一次" if two else ""))
    if C["mc_robust"] is not None:
        putfig(d, C, "robust_trade", "风致越界概率随名义裕度的变化（只含随机部分；星号为选定方案，菱形为风鲁棒备选方案%s；点线为按选定方案算出的所需裕度，虚线为 5%% 的目标）" % (
            "，空心菱形为第一次迭代的设计" if two else ""))
    if B and B["available"]:
        others = B["others"]
        has = lambda k: (k in others and others[k]["feasible"])             # noqa: E731
        its = B["iterations"] or [dict(payload_fine=B["payload_fine"], d_payload=B["d_payload"], margins=B["chosen"], tight=B["tight"],
                                       range=B["range"], met=None)]       # 只有主体、没有迭代记录的旧存档: 当作一次迭代

        def row(label, r, feasible=None):
            tight, m = r["tight"], r["margins"]
            return [label,
                    ("%s%%（%s kPa）" % (f(100.0 * m["qmax"]["frac"], 2), f(m["qmax"]["delta"] / 1e3, 2))) if "q" in tight else "—",
                    ("%s%%（%s°）" % (f(100.0 * m["alp_tr"]["frac"], 2), f(m["alp_tr"]["delta"], 2))) if "alp_tr" in tight else "—",
                    f(r["payload_fine"], 1), pm(r["d_payload"], 1),
                    "可行" if (r.get("feasible", True) if feasible is None else feasible) else "不可行:" + "、".join(r["violations"])]

        rows = []
        if has("p90"):
            rows.append(row("%d%% 不越界" % round(100.0 * others["p90"]["level"]), others["p90"]))
        rows.append(row("%d%% 不越界（按选定方案的风致增量定裕度）" % round(100.0 * B["target"]), dict(its[0], margins=its[0]["margins"])))
        if two:
            rows.append(row("%d%% 不越界（迭代之后，%s）" % (round(100.0 * B["target"]), ROBUST_CN), dict(its[-1], margins=its[-1]["margins"])))
        if has("p99"):
            rows.append(row("%d%% 不越界" % round(100.0 * others["p99"]["level"]), others["p99"]))
        if has("q_only"):
            rows.append(row("95%，只收紧动压", others["q_only"]))
        if has("alp_tr_only"):
            rows.append(row("95%，只收紧跨声速攻角", others["alp_tr_only"]))
        puttab(d, C, "margin_target", "把风致越界概率压到目标值所需的裕度与载荷代价（数据：results/analysis/robust_margin.json、design/robust.json）",
               ["情形", "动压裕度（增量）", "跨声速攻角裕度（增量）", "载荷 (kg)", "载荷代价 (kg)", "求解结果"], rows,
               [0.27, 0.16, 0.185, 0.11, 0.13, 0.14], "lrrrrl", size=7.5,
               note="裕度 = 风致增量的 90% / 95% / 99% 分位数除以规则限值（动压 40 kPa、跨声速攻角 3°），traj 表列与积分器两种峰值口径里取较大的一个。"
                    "按它收紧内缩限值后从选定方案出发求解（固定二级一次点火时长，限值分级延续收紧）；载荷代价相对选定方案。")
        rq = others.get("q_only") if has("q_only") else None
        ra = others.get("alp_tr_only") if has("alp_tr_only") else None
        i0 = its[0]
        d.para("动压的裕度是代价的主体：目标 95%% 时只收紧动压载荷少 %s kg，只收紧跨声速攻角少 %s kg，两项同时少 %s kg。跨声速攻角的裕度从名义的 3.3%% 加到 %s%%，"
               "载荷几乎不变；按 95%% 这个点折算，动压每多留 1 个百分点的裕度，载荷少约 %s kg。%s" % (
                   f(-rq["d_payload"], 1) if rq else "—", f(-ra["d_payload"], 1) if ra else "—", f(-i0["d_payload"], 1),
                   f(100.0 * i0["margins"]["alp_tr"]["frac"], 1), f(-(i0["d_payload"]) / (100.0 * i0["margins"]["qmax"]["frac"]), 1),
                   ("代价随裕度加快：目标从 95%% 提到 %d%%，动压裕度只多 %s 个百分点，载荷再少 %s kg。" % (
                       round(100.0 * others["p99"]["level"]), f(100.0 * (others["p99"]["margins"]["qmax"]["frac"] - i0["margins"]["qmax"]["frac"]), 2),
                       f(i0["payload_fine"] - others["p99"]["payload_fine"], 1))) if has("p99") else ""))
    cost = M["cost"]
    puttab(d, C, "margin_cost", "在安全起点上把两项限值同时收紧后的载荷（限值相对规则限值；数据：results/analysis/sensitivity.json）",
           ["情形", "动压限值 (kPa)", "动压裕度", "跨声速攻角限值 (°)", "攻角裕度", "载荷 (kg)", "载荷变化 (kg)"],
           [["名义（内缩限值）" if r["step"] == 0 else "同时收紧 %d%%" % r["step"], f(r["q_limit"] / 1e3, 2), "%s%%" % f(100.0 * r["q_margin"], 2),
             f(r["alp_limit"], 3), "%s%%" % f(100.0 * r["alp_margin"], 2), f(r["payload"], 1), pm(r["d_payload"], 1)] for r in cost],
           [0.19, 0.14, 0.11, 0.21, 0.11, 0.12, 0.12], "lrrrrrr", size=7.5,
           note="安全起点与 7.1 节相同（载荷 %s kg）；各情形固定一次点火时长、从同一点出发求解，载荷变化是相对名义情形的。"
                "跨声速攻角的内缩限值本身已是规则限值的 3.3%%，收紧 2%% 时仍取内缩限值。" % f(cost[0]["payload"], 1))
    d.para("在安全起点上得到的是同一条规律（表 %d）：两项限值同时收紧 2%% 与 4%%，载荷分别少 %s kg 与 %s kg；从名义到收紧 6%% 平均折算，动压裕度每多 1 个百分点，载荷少约 %s kg。" % (
        tab_no("margin_cost"), f(-cost[1]["d_payload"], 1), f(-cost[2]["d_payload"], 1),
        f((cost[0]["payload"] - cost[-1]["payload"]) / max(r["step"] for r in cost), 1)))
    if not (B and B["available"] and BR and BR.get("available") and M.get("backup_mc")):
        d.para("%s这一次不可用（%s）。" % (ROBUST_CN, (B or {}).get("reason", "没有打靶结果")))
        return
    bm, fm, i1, pc = M["backup_mc"]["cases"], M["final_mc"]["cases"], M.get("iter1_mc"), lambda v: "%.1f%%" % (100.0 * v)     # noqa: E731
    i1c = i1["cases"] if i1 else None                                  # 第一次迭代的设计: 它的打靶摘要 (没有单独导出, 峰值取打靶里的名义值); i1c 是各组, i1["peaks"] 是名义峰值
    one = its[0]
    d.para("%s按上表 95%% 的裕度收紧限值后从选定方案出发求解得到。%s" % (
        ROBUST_CN,
        ("第一次这样做出来的设计载荷 %s kg（比选定方案少 %s kg），对它打靶（表 %d，第二列）：动压的越界概率降到了 %s，跨声速攻角却只降到 %s，没有达到 5%%。"
         "原因正是加性假设对跨声速攻角不成立：选定方案的跨声速攻角峰在 %s s、%s km 高度，那里随机风分量的标准差约 %s m/s；名义值压低之后，峰挪到了 %s s、%s km，"
         "那里随机风分量的标准差约 %s m/s，风致增量的 95%% 分位数由 %s° 涨到 %s°，而且变成单侧的（名义值低了，窗口里的最大值基本上就是风致攻角本身，只增不减）。"
         "所以按这个设计的打靶重定裕度，每一项取两次迭代里较大的增量，再解一次，得到%s。" % (
             f(one["payload_fine"], 1), f(-one["d_payload"], 1), tab_no("robust_check"), pc(i1c["random"]["table"]["qmax"]), pc(i1c["random"]["table"]["alp_tr"]),
             f(mc["wind"]["key_times"]["alp_tr"]["t"], 1), f(mc["wind"]["key_times"]["alp_tr"]["h"] / 1e3, 1), f(mc["wind"]["key_times"]["alp_tr"]["along"]["std"], 1),
             f(C["mc_robust"]["wind"]["key_times"]["alp_tr"]["t"], 1), f(C["mc_robust"]["wind"]["key_times"]["alp_tr"]["h"] / 1e3, 1),
             f(C["mc_robust"]["wind"]["key_times"]["alp_tr"]["along"]["std"], 1),
             f(M["required"]["peaks"]["alp_tr"]["delta"]["0.95"], 2), f(M["iter1_required"]["peaks"]["alp_tr"]["delta"]["0.95"], 2), ROBUST_CN))
        if two else ""))
    def both(m, case, key):                                # 两种口径: traj 表列 / 积分器
        return "%s / %s" % (pc(m[case]["table"][key]), pc(m[case]["integrator"][key]))

    def full(m):                                           # 全额风下动压与跨声速攻角的越界概率 (表列口径)
        return "%s / %s" % (pc(m["full"]["table"]["qmax"]), pc(m["full"]["table"]["alp_tr"]))

    def trio(a, b, c):                                     # 三列 (只有两列时中间一个不出现)
        return [a, b, c] if two else [a, c]

    last = its[-1]
    cols = [("项目", 0.33), ("选定方案（提交）", 0.235), ((IT1, 0.215) if two else (None, 0.0)), (ROBUST_CN, 0.22 if two else 0.435)]
    rows = [
        ["载荷 (kg)"] + trio(f(F["payload_fine"], 1), f(one["payload_fine"], 1), f(B["payload_fine"], 1)),
        ["动压峰值：积分器 / traj 表列 (kPa)"] + trio(
            " / ".join(f(z, 3) for z in (F["met"]["qmax"] / 1e3, F["met_table"]["qmax"] / 1e3)),
            " / ".join(f(z, 3) for z in (one["met"]["qmax"] / 1e3, i1["peaks"]["table"]["qmax"] / 1e3)) if (two and i1c) else "—",
            " / ".join(f(z, 3) for z in (BR["met"]["qmax"] / 1e3, BR["met_table"]["qmax"] / 1e3))),
        ["跨声速攻角峰值：积分器 / traj 表列 (°)"] + trio(
            " / ".join(f(z, 3) for z in (F["met"]["alp_tr"], F["met_table"]["alp_tr"])),
            " / ".join(f(z, 3) for z in (one["met"]["alp_tr"], i1["peaks"]["table"]["alp_tr"])) if (two and i1c) else "—",
            " / ".join(f(z, 3) for z in (BR["met"]["alp_tr"], BR["met_table"]["alp_tr"]))),
        ["二次点火处航程角 (°)"] + trio(f(F["range"]["restart"], 2), f(one["range"]["restart"], 2), f(B["range"]["restart"], 2)),
        ["动压越界概率：只含随机部分，表列 / 积分器"] + trio(both(fm, "random", "qmax"), both(i1c, "random", "qmax") if (two and i1c) else "—", both(bm, "random", "qmax")),
        ["跨声速攻角越界概率：只含随机部分，表列 / 积分器"] + trio(both(fm, "random", "alp_tr"), both(i1c, "random", "alp_tr") if (two and i1c) else "—", both(bm, "random", "alp_tr")),
        ["动压 / 跨声速攻角越界概率：全额风（表列）"] + trio(full(fm), full(i1c) if (two and i1c) else "—", full(bm)),
        ["全部约束都不越界的样本：只含随机部分"] + trio(pc(fm["random"]["table"]["all_ok"]), pc(i1c["random"]["table"]["all_ok"]) if (two and i1c) else "—", pc(bm["random"]["table"]["all_ok"])),
        ["入轨高度散布的标准差：只含随机部分 (km)"] + trio(f(fm["random"]["dh_std"] / 1e3, 2), f(i1c["random"]["dh_std"] / 1e3, 2) if (two and i1c) else "—", f(bm["random"]["dh_std"] / 1e3, 2)),
    ]
    puttab(d, C, "robust_check", "选定方案与风鲁棒备选方案的对比（数据：results/analysis 下的 final.json、backup_robust.json、wind_mc.json、robust_wind_mc*.json）",
           [c[0] for c in cols if c[0]], rows, [c[1] for c in cols if c[0]], "l" + "r" * (3 if two else 2), size=7.0,
           note="越界概率按两种峰值口径给出（4.2 节）：traj 表列口径是按交付的 0.5 s 网格表复算看到的数，积分器口径是真峰值；各组都是 %d 个样本。"
                "最后一列的设计四份数据由一键流程导出（results/backup_robust/，不进提交目录），独立校验器 %d 项%s。" % (
                    mc["model"]["n"], BR["checks"], "全部通过" if not BR["failed"] else "中有 %d 项未通过" % len(BR["failed"])))
    off = max(abs(bm["random"][c][k] - 0.05) for c in ("table", "integrator") for k in ("qmax", "alp_tr"))
    q0, q1, a0, a1 = (M["required"]["peaks"]["qmax"]["delta"]["0.95"], M["backup_required"]["peaks"]["qmax"]["delta"]["0.95"],
                      M["required"]["peaks"]["alp_tr"]["delta"]["0.95"], M["backup_required"]["peaks"]["alp_tr"]["delta"]["0.95"])
    d.para("%s的最终结果：载荷 %s kg，比选定方案少 %s kg（%s%%）；二次点火处航程角 %s°。只含随机部分时，动压与跨声速攻角的越界概率为 %s 与 %s"
           "（traj 表列口径；积分器口径是 %s 与 %s），与 5%% 的目标相差最多 %.1f 个百分点。加性假设的检验：选定方案与%s的风致增量 95%% 分位数分别是 %s 与 %s kPa（动压，相差 %s%%）、"
           "%s° 与 %s°（跨声速攻角，相差 %s%%）。" % (
               ROBUST_CN, f(B["payload_fine"], 1), f(-B["d_payload"], 1), f(-100.0 * B["d_payload"] / F["payload_fine"], 2), f(B["range"]["restart"], 2),
               pc(bm["random"]["table"]["qmax"]), pc(bm["random"]["table"]["alp_tr"]), pc(bm["random"]["integrator"]["qmax"]), pc(bm["random"]["integrator"]["alp_tr"]),
               100.0 * off, ROBUST_CN, f(q0 / 1e3, 2), f(q1 / 1e3, 2), f(100.0 * (q1 / q0 - 1.0), 1), f(a0, 2), f(a1, 2), f(100.0 * (a1 / a0 - 1.0), 1)))
    gap = {k: 100.0 * (bm["random"][c][k] - 0.05) for c in ("table", "integrator") for k in ("qmax", "alp_tr")}
    d.para("结论：选定方案在动压与跨声速攻角上裕度很小，是算过的取舍。用约 %s kg（%s%%）的载荷，可以把这两项的风致越界概率从 %s 和 %s 压到 %s 和 %s："
           "动压达到了 5%% 的目标，跨声速攻角按迭代一次后的结果仍比目标高 %s 个百分点（两种口径里较大的一个），原因是风致增量随名义值降低而变大，再往下压还要再花载荷，本轮没有继续迭代。"
           "按 traj 表列口径，全部约束都不越界的样本从 %s 升到 %s。提交的是表 %d 的方案；%s与%s（第 1 节）一样，只作为口径说明，数据可由代码包重新生成。" % (
               f(-B["d_payload"], 0), f(-100.0 * B["d_payload"] / F["payload_fine"], 2), pc(fm["random"]["table"]["qmax"]), pc(fm["random"]["table"]["alp_tr"]),
               pc(bm["random"]["table"]["qmax"]), pc(bm["random"]["table"]["alp_tr"]), f(max(gap["alp_tr"], 0.0), 1),
               pc(fm["random"]["table"]["all_ok"]), pc(bm["random"]["table"]["all_ok"]), tab_no("key"), ROBUST_CN, SAME_CN))


# ====================================================================== 8.4 分离体落点 (拓展模块 4)
LAND_CN = {True: "陆地", False: "海", None: "—"}


def impact_ext(d, C):
    """拓展模块 4: 一子级分离后的落点与散布. 全部数字读自 results/analysis/impact.json."""
    im = C["im"]
    src, nom, disp, num, par = im["source"], im["nominal"], im["dispersion"], im["numerical"], im["params"]
    R = C["rocket"]
    d.h2("8.4  分离体落点")
    d.para("一子级在级间分离时刻（%s s）被抛离，此时高度 %s km、速度 %s m/s、弹道倾角 %s°，质量 %s t，之后是无动力的自由飞行体。起始状态取自交付弹道的分离事件，"
           "积分用正式模型的同一套大气与气动表模块：RK4 定步长，%s km 以上步长 %g s，%s~%s km 为 %g s，以下为 %g s，落地点在步内二分定位。"
           "86 km 以上是无摄动的开普勒运动，解析解与数值积分的无气动落点相差 %s m。" % (
               f(src["t_sep"], 2), f(src["h"] / 1e3, 2), f(src["v"], 1), f(src["gamma"], 2), f(src["mass"] / 1e3, 0), f(H_CUT / 1e3, 0), par["dt_s"][0],
               f(par["h_low_m"] / 1e3, 0), f(H_CUT / 1e3, 0), par["dt_s"][1], par["dt_s"][2], f(num["vacuum"]["kepler_shift_m"], 1)))
    d.para("数据包只给了全箭的气动表，没有分离后一级的升阻特性，所以申报了四种气动口径，把落点夹在一个区间里。无气动：只有引力，落点离发射点最远。零攻角：阻力系数取全箭表的 "
           "c_x(Ma, 0)，参考面积取全箭的 %s m²，是全箭表能给出的最小阻力。攻角 12 度：阻力系数取全箭表的 c_x(Ma, 12°)（表的钳位值），是全箭表能给出的最大阻力。"
           "翻滚等效：一级离体后没有姿态控制，按翻滚处理，平均迎风面积取圆柱总表面积的四分之一（级长按 %g m 估，数据包没有给；直径 %s m 由参考面积反推），"
           "阻力系数取常数 %g。四种口径都不计升力，阻力沿相对气流速度的反方向，不计风。" % (
               f(R.sref, 2), par["l_stage_m"], f(math.sqrt(4.0 * R.sref / math.pi), 2), par["c_d_roll"]))
    rng = [nom[m]["ground_km"] for m in IMP_MODES]
    puttab(d, C, "impact_modes", "四种气动口径下的标称落点（数据：results/analysis/impact.json）",
           ["口径", "阻力面积 (m²)", "β (kg/m²)", "离发射点 (km)", "航向 (°)", "经度 (°E)", "纬度 (°N)", "分离后 (s)", "落地速度 (m/s)", "减速峰 (g)", "海陆"],
           [[MODE_CN[m], " / ".join(f(c, 1) if c > 0.0 else "0" for c in nom[m]["drag_area_m2"][1:]),
             f(nom[m]["beta_kg_m2"][2], 0) if nom[m]["beta_kg_m2"][2] else "—", f(nom[m]["ground_km"], 1), f(nom[m]["bearing"], 1),
              f(nom[m]["lon"], 3), f(nom[m]["lat"], 3), f(nom[m]["dt_after_sep"], 0), f(nom[m]["speed"], 0), f(nom[m]["decel_max_g"], 1), LAND_CN[nom[m]["land"]]]
            for m in IMP_MODES],
           [0.10, 0.12, 0.085, 0.10, 0.07, 0.09, 0.09, 0.085, 0.10, 0.085, 0.06], "lrrrrrrrrrc", size=7.0,
           note="阻力面积 = 阻力系数 × 参考面积，按 Ma = 2 / 5 / 10 给出；β = 弹道系数 = 质量 / 阻力面积（取 Ma = 5 的值）。离发射点的距离是地固系里从发射点到落点的"
                "大圆距离，航向自正北顺时针；按 traj 表 Downrange 列的惯性口径（式 D-8）量则是 %s~%s km，两者不同是因为地球在分离后的飞行期间转过了一段。"
                "经纬度为 WGS84 大地坐标；海陆按随代码附带的海岸线数据（Natural Earth，公有领域）判断。" % (
                    f(min(nom[m]["arc_km"] for m in IMP_MODES), 1), f(max(nom[m]["arc_km"] for m in IMP_MODES), 1)))
    on_land = [nom[m]["land"] for m in IMP_MODES] + [disp[m]["land_fraction"] for m in IMP_MODES]
    all_land = all(z is True for z in on_land[:4]) and all(z == 1.0 for z in on_land[4:] if z is not None)
    where = ("四种口径的标称落点与全部样本都落在陆地上" if all_land else
             "标称落点的海陆：" + "、".join("%s%s" % (MODE_CN[m], LAND_CN[nom[m]["land"]]) for m in IMP_MODES))
    t, v0 = nom["tumbling"], nom["vacuum"]
    use = ("按这个发射方位角，一子级落在陆地上，实际使用时要另做落区选择或一级受控再入。" if all_land else
           "落点离海岸线不远，实际使用时要按落区安全的要求另做安排。")
    d.para("四种口径的落点都在同一片区域：东经 %s°~%s°、北纬 %s°~%s°，离发射点 %s~%s km，航向约 %s°（东北）；%s。"
           "阻力越大，箭体越早在再入段减速；减速后它随大气一起运动，相对地面几乎没有水平速度，此后只是缓慢下落，所以地面上的距离随阻力增大而缩短。"
           "翻滚等效口径最接近实际：落点比无气动近 %s km，落地时刻晚 %s s，落地速度 %s m/s，再入减速峰值 %s g。"
           "赛题不考核落区安全（数据包写明“亦不考核落区安全”），这不影响提交的有效性；作为工程结论，%s" % (
               f(min(nom[m]["lon"] for m in IMP_MODES), 2), f(max(nom[m]["lon"] for m in IMP_MODES), 2), f(min(nom[m]["lat"] for m in IMP_MODES), 2),
               f(max(nom[m]["lat"] for m in IMP_MODES), 2), f(min(rng), 1), f(max(rng), 1), f(t["bearing"], 0), where,
               f(v0["ground_km"] - t["ground_km"], 1), f(t["dt_after_sep"] - v0["dt_after_sep"], 0), f(t["speed"], 0), f(t["decel_max_g"], 1), use))
    putfig(d, C, "impact", "一子级落点：(a) 海岸线、发射点、四种口径的落点与两者之间的大圆；(b) 标称落点处的散布与 1σ、3σ 椭圆")
    sd = [disp[m]["sigma_km"] for m in IMP_MODES]
    el = [disp[m]["ellipse"] for m in IMP_MODES]
    tilt = max(min(abs(e_["angle_deg"]), 180.0 - abs(e_["angle_deg"])) for e_ in el)     # 长轴与纵向的夹角 (±180° 即与纵向重合)
    d.para("散布：对分离时刻的状态加申报的误差（位置、速度每个惯性系分量的 3σ 分别为 %g m、%g m/s），每种口径打 %d 个样本，落点在标称落点处的地面坐标系里统计。"
           "纵向标准差 %s~%s km，横向 %s~%s km；1σ 椭圆的长半轴 %s~%s km、短半轴 %s~%s km，长轴与纵向的夹角不超过 %s°；3σ 椭圆的长半轴不超过 %s km，"
           "全部样本离各自标称落点最远 %s km。位置误差本身只有百米量级，散布主要来自速度误差经过分离后 %s~%s s 的自由飞行被放大。" % (
               par["sigma_pos_3s"], par["sigma_vel_3s"], par["n"], f(min(s[0] for s in sd), 2), f(max(s[0] for s in sd), 2), f(min(s[1] for s in sd), 2),
               f(max(s[1] for s in sd), 2), f(min(e_["a_km"] for e_ in el), 2), f(max(e_["a_km"] for e_ in el), 2), f(min(e_["b_km"] for e_ in el), 2),
               f(max(e_["b_km"] for e_ in el), 2), f(tilt, 0), f(max(3.0 * e_["a_km"] for e_ in el), 2), f(max(disp[m]["max_km"] for m in IMP_MODES), 2),
               f(min(nom[m]["dt_after_sep"] for m in IMP_MODES), 0), f(max(nom[m]["dt_after_sep"] for m in IMP_MODES), 0)))
    puttab(d, C, "impact_disp", "落点散布（相对各口径的标称落点；数据：results/analysis/impact.json）",
           ["口径", "纵向 σ (km)", "横向 σ (km)", "3σ 长半轴 (km)", "短半轴 (km)", "长轴方向 (°)", "99% 分位 (km)", "最大 (km)", "在陆地上"],
           [[MODE_CN[m], f(disp[m]["sigma_km"][0], 3), f(disp[m]["sigma_km"][1], 3), f(3.0 * el[i]["a_km"], 2), f(3.0 * el[i]["b_km"], 2), f(el[i]["angle_deg"], 0),
             f(disp[m]["p99_km"], 2), f(disp[m]["max_km"], 2), ("%.0f%%" % (100.0 * disp[m]["land_fraction"])) if disp[m]["land_fraction"] is not None else "—"]
            for i, m in enumerate(IMP_MODES)], [0.13, 0.10, 0.10, 0.12, 0.11, 0.11, 0.11, 0.09, 0.09], "lrrrrrrrc", size=7.5,
           note="纵向沿落地速度的水平投影方向，横向垂直于它、指向航向左侧；长轴方向自纵向起算、逆时针为正（±180° 即与纵向重合）。99% 分位与最大值是样本到标称落点的距离。")
    d.para("数值核对：步长全部减半后，四种口径的落点最多移动 %s m。这项分析的局限：级长与翻滚阻力系数是申报值；没有考虑风对下落段的影响，也没有考虑再入时的解体与烧蚀。" % (
        f(max(num[m]["shift_m"] for m in IMP_MODES), 1)))


# ====================================================================== 9 交付物
GROUPS = (("文件格式：表头、编码、分隔符、列数", ("traj: UTF-8", "orbit: UTF-8", "program: UTF-8", "events: 表头")),
          ("方位角、事件顺序与时间序列结构", ("发射方位角", "events: 8 个事件", "traj: 时间非降", "traj: 包含事件表", "traj: 抛离质量", "时序")),
          ("程序表：节点、节流与节点数", ("program: 节点时刻", "program: 节流比", "program: 程序角节点数", "program: 程序表行数", "program: 与 traj")),
          ("各列由前 7 列与程序角复算，质量与特征点自洽", ("traj: 位置速度列之外", "traj: 法向过载", "质量", "events: 各事件", "orbit: 与末行")),
          ("终端约束与过程约束", ("终端", "过程约束")),
          ("控制约束", ("控制约束",)),
          ("只用程序表与数据包独立重放", ("重放",)))


def group_of(check):
    for i, (_, keys) in enumerate(GROUPS):
        if check["check"].startswith(keys):
            return i
    raise KeyError("核验项没有归入任何一组: " + check["check"])


def delivery(d, C):
    F, V, env, rep = C["F"], C["V"], C["env"], C["repro"]
    checks = V["checks"]
    d.h1("9  交付物、复现与申报事项")
    d.h2("9.1  数据文件与口径申报")
    d.para("四份 CSV 都是 UTF-8（无 BOM）、英文逗号分隔、首行为含单位的列名，坐标系为地心惯性系。与数据包参考表的口径不同之处申报如下（依据见决策记录）：")
    d.items([
        "traj 表为 0.5 s 网格加全部飞行特征点，共 %d 行；末行质量减 %s kg 即载荷 %s kg。发射方位角不在标准列里，在表尾追加一列 A0[deg]（8 位小数），"
        "否则无法由前 7 列复核推力方向与攻角。" % (F["rows"], f(C["rocket"].s2_burnout_mass, 0), f(F["payload_fine"], 1)),
        "时刻给 6 位小数（参考表为 2 位）：事件时刻只给 2 位时，按事件表重放的舍入误差在入轨点相当于几十米。程序角两列给 6 位小数，与程序表一致。",
        "级间分离与抛罩处同一时刻各有两行（抛离前、后）；事件行的发动机状态沿用参考表记法（关机行记关机后，点火行记点火后）；t = 0 行的 INC 记发射点纬度，与参考表一致。",
        "程序表为各通道节点时刻的并集，节点间线性插值。节流列在一级关机时刻取末端节流比，在二级点火时刻回到 1.0；偏航通道用到时 PSI 给 6 位小数。",
        "行尾用 LF。二级为耗尽关机，没有剩余推进剂，载荷不需要扣减。",
    ])
    d.h2("9.2  独立校验器")
    d.para("verify.py 不 import 本项目的仿真模块，物理公式按赛题说明另写一遍。它只读四份 CSV 与数据包，先核验格式与自洽性，再复算全部约束，"
           "最后只用程序表和数据包重新积分一遍，与 traj 逐行对比。对交付文件的 %d 项核验全部通过，分组见表 %d。" % (len(checks), tab_no("verify")))
    n_by = [0] * len(GROUPS)
    ok_by = [True] * len(GROUPS)
    for c in checks:
        g = group_of(c)
        n_by[g] += 1
        ok_by[g] = ok_by[g] and c["passed"]
    puttab(d, C, "verify", "独立校验器的核验分组（数据：results/verify_%s.json）" % C["team"], ["核验内容", "项数", "结果"],
           [[title, str(n), "全部通过" if ok else "有未通过项"] for (title, _), n, ok in zip(GROUPS, n_by, ok_by)], [0.60, 0.14, 0.26], "lcc")
    replay = next(c["detail"] for c in checks if c["check"].startswith("重放: 与 traj"))
    d.para("独立重放与交付弹道的逐行对比：%s。" % replay.replace(", ", "，"))

    d.h2("9.3  一键运行与运行环境")
    if rep["kind"] == "full_vs_archive":
        tail = "加 --mode full 则不从存档读设计，而是从数据包出发完整优化，本机得到的候选设计与存档%s（%d 项）。" % (
            "逐位相同" if not rep["mismatch"] else "有 %d 项不同" % rep["mismatch"], rep["items"])
    else:
        tail = "交付前在本机做了两次从零优化，得到的候选设计%s（%d 项），默认方式读入的存档就是其中一次的结果。" % (
            "逐位相同" if not rep["mismatch"] else "有 %d 项不同" % rep["mismatch"], rep["items"])
    d.para("解压代码包后运行 python run_all.py --data <数据包目录> --id <队号>。默认方式读入存档的设计向量，重新生成四份 CSV、全部图表与本报告，并跑一遍独立校验器；"
           + tail)
    d.para("风扰动打靶（选定方案、%s、安全起点各一次）、一子级落点散布、制导闭合的配平复核与积分器步进缺陷的触发频率统计是分析不是求解：结果存档随代码包提供，默认方式读存档，需要现算时加 --mc；"
           "它们不计入“单次完整求解不超过 30 分钟”的时长。自适应积分器对拍每次现算（本机约半分钟），做不了只提示。随机数只用在差分进化交叉验证和这几项分析里，种子都是 42。" % ROBUST_CN)
    d.para("出这份报告的环境（数据：results/environment.json）：Python %s，%s，%s；NumPy %s、SciPy %s、Matplotlib %s、pandas %s。直接用到的第三方库只有这四个；"
           "中文字体是随代码包附带的思源黑体子集（Noto Sans CJK SC，SIL OFL 1.1 许可）。" % (
               env["Python"], env["操作系统"], env["处理器"], env["NumPy"], env["SciPy"], env["Matplotlib"], env["pandas"]))
    d.para("代码包里的 README 说明了目录结构、各脚本的用途与两种运行方式的差别。")


# ====================================================================== 10 AI 协作、局限与结论
def closing(d, C):
    F = C["F"]
    alt = alt_info(C)
    tl = F["tl"]
    gain = 100.0 * (F["payload_fine"] / C["loss"]["payload"]["baseline"] - 1.0)
    d.h1("10  AI 协作说明、局限与结论")
    d.para("**AI 协作说明**　本工作的代码、分析与报告文字由 AI 编程助手（ZCode，模型 GLM-5.4）按用户给定的执行方案逐步生成。用户的介入是：给出执行方案与工作纪律，"
           "在优化阶段结束后确认四项决定（飞行时间不限、终端条件取名义入轨点、峰值取离奇异点适中的方案、主布局取 P8Y2）。用户没有逐个核对报告里的数字。"
           "数字的正确性依靠五道彼此独立的检查：与数据包参考弹道对数（表 %d）、与仿真模块无关的独立校验器（表 %d）、单元测试、从零优化结果的逐位比较，以及报告关键数字的自动对照（关键数字从交付文件独立取值后，到报告里逐页检索，结果在 results/report_number_audit.md）。%s" % (
               tab_no("g1"), tab_no("verify"),
               ("交付弹道另外与建在校验器物理实现上的 8 阶自适应积分器逐行对拍（表 %d）。" % tab_no("replay")) if C["adaptive"] is not None else ""))
    d.para("打磨提分阶段（报告 8.5 节、8.3 节末尾、2.5 节与附录 B 的内容）同样是 AI 按用户给定的执行方案做的：开工时向用户问过人工抽查与几项待定事宜，没有收到回复，"
           "全部按执行方案里的默认值处理（风鲁棒备选方案只作备选、不更换主方案）。有几项取舍是 AI 依据实际情况先定的——裕度按两种峰值口径取较大的一个、"
           "风鲁棒备选方案的裕度迭代一次、一个存量数值缺陷没有修（局限第 5 条）——逐条列在决策记录第 47 条起，待用户过目。")
    cfr = ((C["closure"] or {}).get("final") or {}).get("compare", {}).get("full")
    crr = ((C["closure"] or {}).get("final") or {}).get("compare", {}).get("random")
    sd = C["step_defect"]
    defect = "" if sd is None else (
        "(5) 积分器在不记录输出的那条路径（优化器的评估路径）上有一个已知的数值缺陷：判断“是否已积到段末”用的时刻容差（%s）小于 1600 s 量级时刻的浮点分辨率（%s），"
        "滑行段末尾偶尔会多走一个子步、越过二次点火时刻，那次评估就作废。实测选定方案的滑行时长在 ±%g s 内取 %d 个值，不记录的路径触发 %d 个（%s%%），"
        "交付与打靶用的带记录路径触发 %d 个；存档的 %d 个设计逐个复核，两条路径%s。优化过程中受影响的评估只是让求解路径多了少量噪声，不进入最终的解。"
        "修复只要改一行，但会改变主优化的路径、从零模式的逐位一致要重做，本轮没有改。" % (
            sci(sd["end_tol_s"], 0, unit="s"), sci(sd["ulp_at_1600s"], 1, unit="s"), sd["span_s"], sd["n"], sd["scan"]["plain"]["triggered"],
            f(100.0 * sd["scan"]["plain"]["fraction"], 1), sd["scan"]["recorded"]["triggered"], sd["archived"]["checked"],
            "都不触发" if not (sd["archived"]["plain"] or sd["archived"]["recorded"]) else "有触发"))
    d.para("**局限**　(1) 选定方案二次点火处的航程角为 %s°，离参考系奇异点不到 1°，数值上可复现，但模型一有扰动，只做配平就会发散%s，灵敏度只能在离奇异点较远的点上做。"
           "(2) 长滑行弹道对推进性能偏差敏感，开环飞行时比冲偏差 0.1%% 就会让入轨高度偏离约 %s km，要靠制导闭合。"
           "(3) 节点数有两种读法，选定布局两种都满足，但布局是在 %d 个候选布局里比较出来的，不是节点数的全局最优。"
           "(4) 风扰动打靶是开环评估，风场参数是申报的工程近似；8.5 节%s的裕度是按这个风场的打靶统计定的，没有模拟制导律与减载控制；一子级的落点分析没有考虑再入解体与烧蚀。%s" % (
               f(F["range"]["restart"], 1), ("（8.3 节末尾：全额风下精确配平 %d 个样本里 %d 个不收敛，只含随机部分时 %d 个里 %d 个不收敛）" % (cfr["n"], cfr["n_failed"], crr["n"], crr["n_failed"]))
               if (cfr and crr) else "",
               f(max(abs(r["dh"]) for r in C["rob"]["rows"] if r["case"].startswith("两级比冲")) / 1e3, 1), len(C["layouts"]), ROBUST_CN, defect))
    e1 = next(e for e in F["events"] if e["name"] == "二级一次关机")
    t_fair = next(e["t"] for e in F["events"] if e["name"] == "抛整流罩")
    burn_s2 = F["vector"]["tb1"] + tl["tf"] - tl["restart"]
    above = 100.0 * (burn_s2 - (t_fair - tl["ign"])) / burn_s2        # 二级推进剂在气动关闭高度以上燃烧的比例 (秒流量恒定)
    d.para("**长滑行方案成立的前提**　(1) 赛题模型在 %s km 以上气动为零。选定方案二级一次关机点的高度是 %s km、速度 %s m/s、弹道倾角 %s°，二级推进剂有 %s%% 是在气动关闭高度以上燃烧的；"
           "若计入稀薄区气动，阻力损失会增加，载荷会低于报告值。(2) 赛题不设热流约束，数据包写明“不设热流密度约束，亦不考核落区安全”。(3) 滑行 %s s 期间的推进剂管理"
           "（低温推进剂的蒸发损耗、姿态与轨道控制的消耗）没有计入模型，二级可用推进剂按定值处理，有损耗时载荷要相应扣减。这三条是赛题模型与数据包的约定，"
           "本报告的载荷数字只在这些约定下成立；换成实际型号要重新核对。" % (
               f(H_CUT / 1e3, 0), f(e1["h"] / 1e3, 1), f(e1["v"], 0), f(e1["gamma"], 2), f(above, 0), f(F["vector"]["tcoast"], 1)))
    same = ("按“与基准弹道同时长”的口径，Pareto 表上入轨 %s s 的方案是 %s kg（比基准高 %s%%），同样满足全部约束，四份数据可由代码包重新生成。" % (
        alt["tf"], alt["payload"], alt["gain"])) if alt["ok"] else ""
    d.para("**结论**　在赛题给定的模型与约束下，500 km、55° 圆轨道的入轨载荷可以做到 %s kg，比基准弹道高 %s%%，入轨时刻 %s s。飞行时间的依据是：赛题说明的约束清单里没有飞行时间一项，"
           "一次点火时长与滑行时长是设计自由度（4.8 节），载荷与入轨时间的 Pareto 前沿又是拓展模块之一，所以主方案取载荷最大者。%s"
           "关键做法是：用偏航通道让推力跟住随航程旋转的参考方向，把二级推进剂尽量放在一次点火里，让飞行器沿一条远地点 500 km 的转移弹道长距离滑行，"
           "最后用很短的二次点火圆化；一级靠节流斜坡把燃尽端的轴向过载压到 4 g。载荷的尽头由式 (4-11) 参考方向的几何奇异点决定。" % (
               f(F["payload_fine"]), f(gain), f(tl["tf"], 1), same))


def build(res_dir, out_pdf, team, pack, design_dir=None, png_dir=None, text_log=None):
    """生成报告, 返回页数. text_log: 给出时把逐页写下的文字 (正文每行、表格的每个单元) 写成这个 JSON 文件, 数字对照用."""
    C = collect(res_dir, team, pack, design_dir)
    global _SKIP                                             # 没有结果的可选项不排, 图号表号按实际排出的顺延 (正文里的引用同样取顺延后的号)
    B = (C["margin"] or {}).get("backup")
    _SKIP = frozenset(
        ["robust_trade"] * (C["mc_robust"] is None) + ["closure"] * (C["closure"] is None) + ["replay"] * (C["adaptive"] is None)
        + ["margin_target", "margin_cost", "robust_check"] * (C["margin"] is None)
        + ["margin_target", "robust_check"] * (C["margin"] is not None and not (B and B.get("available")))
        + ["robust_check"] * (C["margin"] is not None and B is not None and B.get("available") is True
                              and not (C["backup_robust"] and C["backup_robust"].get("available") and C["margin"].get("backup_mc"))))
    log = [] if text_log else None
    d = report.Doc(out_pdf, header="赛题一决赛 · 技术报告 · 队号 %s" % team,
                   title="考虑多约束条件的火箭弹道优化与载荷能力评估 · 技术报告", png_dir=png_dir, log=log)
    for part in (cover, summary, model, method, solution, origin, pareto, sensitivity, sensitivity2, extensions, wind_ext, impact_ext, robust_ext, delivery,
                closing, appendix, appendix_columns):
        part(d, C)
    pages = d.save()
    if text_log:
        Path(text_log).write_text(json.dumps(log, ensure_ascii=False), encoding="utf-8")
    return pages


def main(argv):
    import sys
    if len(argv) < 4:
        print(__doc__)
        return 2
    n = build(argv[0], argv[1], argv[2], argv[3], argv[4] if len(argv) > 4 else None)
    print("报告已写出: %s (%d 页)" % (argv[1], n))
    return 0




# ====================================================================== 附录: 评分维度自查表、参考文献
def selfcheck_rows():
    """评分维度自查表: 每一行是一条评分要点 -> 本报告对应的内容 -> 数据出处 (格子里只放十几个字, 表格不折行).
    报告附录与提交前检查清单共用这一份; 第一个字段为空的行沿用上一个维度. 不写路径的 JSON 都在 results/analysis 下.
    依赖的图表这次没有排出来 (可选的结果不在) 的行不列."""
    def T(name):
        n = tab_no(name)
        return "" if n is None else "表 %d" % n

    def G(name):
        n = fig_no(name)
        return "" if n is None else "图 %d" % n

    V = "verify_<队号>.json"
    rows = [
        ("载荷能力（40 分）", "入轨载荷与相对位置", "摘要、" + T("key"), "final.json、%s" % V, ()),
        ("", "飞行时间口径与备选方案", "第 1、6 节；" + T("pareto"), "backup_same_duration.json", ()),
        ("约束满足（20 分）", "过程约束的峰值与裕度", T("met") + "、" + G("loads"), "final.json、%s" % V, ()),
        ("", "裕度是算过的设计选择", "8.5 节；" + T("margin_target") + " 到" + T("robust_check"), "robust_margin.json", ("margin_target", "robust_check")),
        ("", "节点数与独立校验", "4.4 节、9.2 节；" + T("verify"), "final.json、%s" % V, ()),
        ("模型正确性（15 分）", "方程、对数与质量收支", "第 2 节；" + T("g1") + "、" + T("mass") + "、" + T("orbit"), "baseline_replay.json、final.json", ()),
        ("", "符号、单位与复算公式", T("symbols") + "、附录 B", "代码 columns.py", ()),
        ("", "积分精度与步长收敛性", "2.5 节；" + T("replay") + "、" + T("rob"), "adaptive_replay.json", ("replay",)),
        ("方法创新性（15 分）", "参数化与两层求解", "第 3 节；" + T("vars"), "reproducibility.json、de_check.json", ()),
        ("", "损失分解、Pareto、敏感性", T("loss") + "、" + T("pareto") + "、" + T("sens"), "loss.json、sensitivity.json", ()),
        ("", "拓展模块：J2、回收预留", "8.1、8.2 节；" + T("j2") + "、" + T("rec"), "j2.json、recovery.json", ()),
        ("", "拓展模块：风扰动、落点", "8.3、8.4 节；" + G("wind_profile") + " 到" + G("impact"), "wind_mc.json、impact.json", ()),
        ("", "制导闭合的代价", "8.3 节末尾；" + T("closure"), "wind_closure.json", ("closure",)),
        ("报告与代码质量（10 分）", "结构、图表与数字对照", "全文；附录 A", "report_number_audit.md", ()),
        ("", "可复现性与运行环境", "3.4 节、9.3 节", "reproducibility.json、environment.json", ()),
    ]
    out = []
    for dim, point, where, source, needs in rows:
        if any(_no(TABS, n) is None for n in needs):
            continue
        out.append((dim, point, where.replace("；；", "；").rstrip("；"), source))
    return out


REFERENCES = [
    "千亿航天（北京）科技有限公司. 考虑多约束条件的火箭弹道优化与载荷能力评估：赛题说明（V2.2）与数据包. 2026.",
    "U.S. Committee on Extension to the Standard Atmosphere. U.S. Standard Atmosphere, 1976. NOAA-S/T-76-1562. Washington, D.C., 1976.",
    "Betts J T. Practical Methods for Optimal Control and Estimation Using Nonlinear Programming. 2nd ed. Philadelphia: SIAM, 2010.",
    "Battin R H. An Introduction to the Mathematics and Methods of Astrodynamics. Revised ed. Reston: AIAA, 1999.",
    "Virtanen P, Gommers R, Oliphant T E, et al. SciPy 1.0: Fundamental algorithms for scientific computing in Python. Nature Methods, 2020, 17: 261-272.",
    "Natural Earth. 1:10m land polygons (public domain). naturalearthdata.com.",
    "Noto Sans CJK（思源黑体）. SIL Open Font License 1.1. github.com/notofonts/noto-cjk.",
]


def appendix(d, C):
    """附录: 评分维度自查表 (评分细则的要点 -> 本报告的章节图表 -> 数据出处) 与参考文献."""
    d.h1("附录 A  评分维度自查表")
    d.para("按赛题说明 5.1 节的五个评分维度，把评分要点、本报告对应的内容与数据出处列成一张表，便于逐项核对。")
    puttab(d, C, "selfcheck", "评分维度自查表", ["评分维度", "评分要点", "本报告对应的内容", "数据出处"],
           [list(r) for r in selfcheck_rows()], [0.19, 0.25, 0.27, 0.29], "llll", size=7.5,
           note="表号、图号与本报告一致。数据文件都在代码包运行后的 results 目录下，不写路径的 JSON 在它的 analysis 子目录里。")
    d.h1("参考文献")
    d.items(["[%d]  %s" % (i, r) for i, r in enumerate(REFERENCES, 1)], size=9.0)


def appendix_columns(d, C):
    """附录 B: 交付表各列的单位与复算公式. 声明只有一份 (src/columns.py 的 COLUMN_DOC), 单元测试核对它与四份 CSV 的表头逐个一致."""
    d.h1("附录 B  交付表各列的单位与复算公式")
    d.para("四份交付表的列名、单位与复算公式如下，声明只有一份（代码 src/columns.py），单元测试核对其中的列名与单位同四份 CSV 的表头逐个相同。"
           "“积分状态量”是由动力学方程积分得到的量；其余各列都能由前 7 列与程序表按给出的公式复算，独立校验器就是这样做的。")
    rows = []
    for tab, items in columns.COLUMN_DOC.items():
        for i, (name, unit, formula) in enumerate(items):
            rows.append([("%s 表" % tab) if i == 0 else "", name, unit, formula])
    puttab(d, C, "columns", "交付表各列的单位与复算公式", ["表", "列名", "单位", "复算公式"], rows, [0.085, 0.205, 0.115, 0.595], "llll", size=6.0,
           note="并写的几列（如 XI、YI、ZI）公式相同，单位依次对应。式 (4-x) 与式 (D-x) 是赛题说明的式号。程序角与节流比由程序表线性插值，"
                "不在表里的量（大气密度、声速、气动系数）按数据包的模型取值。")


if __name__ == "__main__":
    import sys
    sys.exit(main(sys.argv[1:]))
