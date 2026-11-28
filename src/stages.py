"""阶段 C、D: 定稿导出与独立校验; 分析 (损失分解、灵敏度、拓展模块、数值鲁棒性、节点数敏感性).

每个函数把结果写成 results/ 下的 JSON / CSV, 报告脚本只读这些文件.

灵敏度与拓展模块的 "只重新配平" 口径统一在安全起点上做. 安全起点是延续路径上离程序角参考系奇异点较远
(二次点火处航程角不超过 SAFE_RANGE) 的载荷最大的可行点: 峰值点离奇异点不到 1 度, 模型一有扰动, 只动 4 个配平分量的
牛顿迭代就会跨过奇异点而发散. 重新优化的口径则在安全起点上固定二级一次点火时长, 各情形 (含不做任何改动的名义情形)
用同一流程、同一起点求解, 载荷差是相对名义情形的.

蒙特卡洛类的分析 (风扰动打靶、分离体落点散布) 是分析不是求解, 各要几分钟, 不计入 "单次完整求解" 的时长: 两种模式都缺省读
design/ 下的存档结果, 加 --mc 才现算 (与重新优化的灵敏度同一套办法).
"""
import csv
import json
import math
import time
from pathlib import Path

import numpy as np

from . import analysis, audit, design, evaluate, export, geometry, impact, optimize, params, pipeline, simulate, wind
from .simulate import EV_IGN, EV_MECO, EV_RESTART, EV_SECO1, EV_TF, Program, Simulator

SAFE_RANGE = 87.5                       # 安全起点: 二次点火处航程角上限 (度)
SAME_DURATION_TAG = "tcoast_%.2f" % params.BASELINE["tcoast"]     # 与基准弹道滑行时长相同的候选: 飞行时间口径的备选 (决策记录 #12)
BACKUP_TEAM = "ALT"                     # 备选方案四份 CSV 的文件名后缀 (只放在结果目录, 不进提交目录)
CORNER_INSET = 0.01                     # 容差角点向内缩的比例 (与过程约束的内缩裕度同量级)
SING_TB1 = 197.0                        # 越过参考系奇异点的那支解: 实验用的一次点火时长 (s)
INMET = dict(qmax="q_max", alp_max="alpha_max", alp_tr="alpha_tr", nx1="nx1_max", nx2="nx2_max", nymax="ny_max",
             alp_rate="alpha_rate")     # 过程约束峰值 -> 约束文件里的限值字段


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def load_all(cand_dir):
    """一个目录下的全部摘要 -> {标签: 摘要}."""
    return {p.stem: load(p) for p in sorted(Path(cand_dir).glob("*.json"))}


def dump(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=1, default=_default), encoding="utf-8")


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def rule_limits(pack):
    """过程约束的规则限值 (constraints.txt), 键与评估摘要 met 一致."""
    lim = params.DataPack(pack).load()[1]
    rule = {k: float(getattr(lim, f)) for k, f in INMET.items()}
    rule["ma_tr"] = (float(lim.ma_tr[0]), float(lim.ma_tr[1]))        # 跨声速窗口 (马赫数下限, 上限)
    return rule


# ---------------------------------------------------------------- 阶段 C: 定稿导出与校验
def export_and_verify(pack, x, out_dir, team, verify_json=None):
    """定稿: 细步长 (dt = 0.1 s, 滑行段同) 重新积分并导出四份 CSV, 再由独立校验器核验. 返回 (仿真结果, 校验报告)."""
    sim = evaluate.get_simulator(pack, design.LAYOUT["name"])
    res = export.export_all(sim, x, out_dir, team, dt=0.1)
    import verify                                  # 项目根下的独立校验器 (不依赖本包)
    rep = verify.verify(pack, out_dir, team, None, 0.1, False, verify_json)
    return res, rep


def final_summary(res, x, layout, pack):
    """定稿方案的汇总: 时序与事件、终端状态、约束峰值、质量收支、程序表与节点数、轨道根数."""
    import verify
    R, lim = params.DataPack(pack).load()
    ev = {e["name"]: e for e in res.events}

    def mass(name):
        return float(ev[name]["y"][6])
    drops = sum(e["dm"] for e in res.events if res.tl["ign"] < e["t"] < res.tl["seco1"])      # 一次点火期间抛离的质量 (整流罩)
    used = dict(stage1=float(res.y[0, 6] - mass(EV_MECO)), stage2_burn1=mass(EV_IGN) - mass(EV_SECO1) - drops,
                stage2_burn2=mass(EV_RESTART) - mass(EV_TF))
    used["stage2"] = used["stage2_burn1"] + used["stage2_burn2"]
    remaining = float(R.s2_prop - used["stage2"])
    tab = design.program_table(res)
    t_tab = [r[0] for r in tab]
    met_tab = audit.table_peaks(res.t, res.aux[:, simulate.A_ALP], res.aux[:, simulate.A_MA], res.aux[:, simulate.A_Q], res.aux[:, simulate.A_NX],
                                res.aux[:, simulate.A_NY], np.array(res.eng), res.tl, lim)     # 按 traj 表列的口径 (0.5 s 网格, 同校验器)
    els = geometry.orbit_elements(np.asarray(res.final[:3], float), np.asarray(res.final[3:6], float), R.mu, R.re)
    ok, dev, viol = evaluate.check(evaluate.digest(res, R.re))
    return dict(
        layout=layout, vector={n: float(x[i]) for n, i in design.INDEX.items()}, payload_fine=float(res.payload()),
        az=float(x[1]), tl=dict(res.tl), endpoint=list(res.endpoint()), terminal_dev=dev, feasible=ok, violations=viol,
        met={k: float(res.met[k]) for k in evaluate.MET_KEYS}, met_table=met_tab, active=evaluate.active_set(evaluate.digest(res, R.re)),
        tolerance=dict(dh=float(lim.dh), dv=float(lim.dv), dgamma=float(lim.dgamma), dinc=float(lim.dinc)),
        events=[dict(name=e["name"], t=e["t"], h=float(np.linalg.norm(e["y"][:3]) - R.re), v=float(np.linalg.norm(e["y"][3:6])),
                     gamma=float(geometry.flight_path_angle(np.asarray(e["y"][:3], float), np.asarray(e["y"][3:6], float))),
                     m=float(e["y"][6]), dm=e["dm"]) for e in res.events],
        mass=dict(liftoff=float(res.y[0, 6]), final=float(res.final[6]), used=used, drops_in_burn1=drops, s1_jettison=float(R.s1_jettison),
                  fairing=float(R.fairing_mass), s1_prop=float(R.s1_prop), s2_prop=float(R.s2_prop), s2_burnout=float(R.s2_burnout_mass),
                  s2_remaining=remaining, payload_recomputed=float(res.final[6] - R.s2_burnout_mass - remaining)),
        program=[[float(v) for v in r] for r in tab],
        nodes=dict(rows=len(tab), phi=verify.effective_nodes(t_tab, [round(r[1], 6) for r in tab]),
                   psi=verify.effective_nodes(t_tab, [round(r[2], 6) for r in tab]), limit=int(lim.max_nodes)),
        orbit=dict(t=res.tl["tf"], a_km=els["a"] / 1e3, e=els["e"], inc=els["inc"], raan=els["raan"], argp=els["argp"], ta=els["ta"],
                   hp_km=els["hp"] / 1e3, ha_km=els["ha"] / 1e3, period=els["period"]),
        rule=rule_limits(pack), rows=int(len(res.t)))


def find_candidate(cand_dir, x):
    """存档候选里与设计向量 x 相同的那一个 -> (标签, 摘要); 找不到返回 (None, None)."""
    for path in sorted(Path(cand_dir).glob("*.json")):
        c = load(path)
        if "vector" in c and all(abs(c["vector"][n] - x[i]) <= 1e-9 * max(1.0, abs(x[i])) for n, i in design.INDEX.items()):
            return path.stem, c
    return None, None


def pick_safe(cand_dir, layout):
    """安全起点: 存档候选里可行、二次点火处航程角不超过 SAFE_RANGE 的载荷最大者 -> (标签, 设计向量, 摘要)."""
    best = None
    for path in sorted(Path(cand_dir).glob("*.json")):
        c = load(path)
        if c.get("layout") != layout or not c.get("feasible") or not c.get("range"):
            continue
        if c["range"]["restart"] <= SAFE_RANGE and (best is None or c["payload_fine"] > best[2]["payload_fine"]):
            best = (path.stem, path, c)
    if best is None:
        raise RuntimeError("存档候选里没有航程角不超过 %.1f 度的可行点" % SAFE_RANGE)
    return best[0], np.array([best[2]["vector"][n] for n in design.NAMES]), best[2]


def backup_export(pack, cand_dir, out_dir):
    """飞行时间口径的备选 (决策记录 #12): 把与基准弹道滑行时长相同的那个可行候选也导出成四份 CSV, 并由独立校验器核验.

    规则不限制飞行时间, 主方案取载荷最大者; 若评审按 "与基准弹道同时长" 认定, 用的是这个候选. 文件写到 <结果目录>/backup_same_duration/
    下 (后缀 ALT), 不进提交目录. 候选不存在或不可行时 available=False, 报告据此如实说明.
    """
    import contextlib
    import io
    import shutil
    import verify
    path = Path(cand_dir) / ("%s.json" % SAME_DURATION_TAG)
    if not path.exists():
        return dict(available=False, tag=SAME_DURATION_TAG, reason="候选目录里没有这个点")
    x, cand = evaluate.load_design(path)
    if not cand.get("feasible"):
        return dict(available=False, tag=SAME_DURATION_TAG, reason="候选不可行: " + ",".join(cand.get("violations") or []),
                    payload_fine=float(cand["payload_fine"]))
    out_dir = Path(out_dir)
    if out_dir.is_dir():
        shutil.rmtree(out_dir)
    res = export.export_all(evaluate.get_simulator(pack, cand["layout"]), x, out_dir, BACKUP_TEAM, dt=0.1)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):              # 核验明细逐条进 JSON, 控制台只留一行摘要
        rep = verify.verify(pack, out_dir, BACKUP_TEAM, None, 0.1, False, out_dir / ("verify_%s.json" % BACKUP_TEAM))
    return dict(available=True, tag=SAME_DURATION_TAG, layout=cand["layout"], vector=cand["vector"], payload_fine=float(res.payload()),
                tl=dict(res.tl), endpoint=list(res.endpoint()), met={k: float(res.met[k]) for k in evaluate.MET_KEYS},
                active=evaluate.active_set(evaluate.digest(res, evaluate.get_simulator(pack, cand["layout"]).R.re)),
                checks=len(rep.items), failed=[c["check"] for c in rep.failed], verify_metrics=rep.metrics,
                files=sorted(p.name for p in out_dir.iterdir()))


# ---------------------------------------------------------------- 阶段 D: 分析
def sensitivity_cases(R, rule):
    """一阶 (只重新配平) 与重新优化两种口径的扰动情形."""
    isp = lambda f: dict(s1_psl=R.s1_psl * f, s1_pvac=R.s1_pvac * f, s2_pvac=R.s2_pvac * f)       # noqa: E731
    thr = lambda f: dict(s1_psl=R.s1_psl * f, s1_pvac=R.s1_pvac * f, s1_mdot=R.s1_mdot * f,        # noqa: E731
                         s2_pvac=R.s2_pvac * f, s2_mdot=R.s2_mdot * f)
    v_circ = lambda h: float(math.sqrt(R.mu / (R.re + h)))                                        # noqa: E731
    tgt = lambda h, v, inc: dict(h=h, v=v, gamma=0.0, inc=inc)                                    # noqa: E731
    h0, inc0 = float(R.target_h), float(R.target_inc)
    corner = tgt(h0 - (1.0 - CORNER_INSET) * 10e3, float(R.v_circ) - (1.0 - CORNER_INSET) * 50.0, inc0)
    corner_i = dict(corner, inc=inc0 - (1.0 - CORNER_INSET) * 0.5)
    first = [dict(name="两级比冲 +1%", rocket=isp(1.01)), dict(name="两级比冲 -1%", rocket=isp(0.99)),
             dict(name="目标高度 480 km", target=tgt(480e3, v_circ(480e3), inc0)), dict(name="目标高度 520 km", target=tgt(520e3, v_circ(520e3), inc0)),
             dict(name="目标倾角 54.5 度", target=tgt(h0, float(R.v_circ), 54.5)), dict(name="目标倾角 55.5 度", target=tgt(h0, float(R.v_circ), 55.5)),
             dict(name="发射方位角 +0.1 度", shift=dict(az=0.1)), dict(name="发射方位角 -0.1 度", shift=dict(az=-0.1)),
             dict(name="容差盒下限角点", target=corner), dict(name="容差盒下限角点 + 倾角下限", target=corner_i)]
    names = dict(q="动压", alp="攻角", alp_tr="跨声速攻角", nx1="一级轴向过载")
    res = [dict(name="名义（不做改动，同一流程）"),
           dict(name="两级比冲 +1%", rocket=isp(1.01)), dict(name="两级比冲 -1%", rocket=isp(0.99)),
           dict(name="两级推力 +1%（比冲不变）", rocket=thr(1.01), scale=dict(tb1=1.0 / 1.01)),
           dict(name="两级推力 -1%（比冲不变）", rocket=thr(0.99), scale=dict(tb1=1.0 / 0.99))]
    for key, cn in names.items():
        res += [dict(name="%s限值收紧 5%%" % cn, tight={key: evaluate.TIGHT[key] * 0.95}),
                dict(name="%s限值放宽 5%%" % cn, tight={key: evaluate.TIGHT[key] * 1.05})]
    res += [dict(name="目标高度 480 km", target=tgt(480e3, v_circ(480e3), inc0)), dict(name="目标高度 520 km", target=tgt(520e3, v_circ(520e3), inc0)),
            dict(name="目标倾角 54.5 度", target=tgt(h0, float(R.v_circ), 54.5)), dict(name="目标倾角 55.5 度", target=tgt(h0, float(R.v_circ), 55.5)),
            dict(name="容差盒下限角点", target=corner), dict(name="容差盒下限角点 + 倾角下限", target=corner_i),
            dict(name="节流下限提高到 0.75", eb_lo=0.75)]
    return first, res, corner


def analysis_stage(pack, final_path, safe_path, layout_dir, res_dir, log, resolved_maxiter=25, resolved="compute", archive=None):
    """阶段 D: 依次做损失分解、灵敏度、J2、回收预留、数值鲁棒性、奇异点另一侧的解、节点数敏感性, 结果写到 results/analysis/.

    resolved: "compute" 现算重新优化的灵敏度 (约 20 个情形各一次求解, 本机 7 分钟上下); 给的是文件路径时从存档读入
    (存档来自此前的一次 compute), 一阶灵敏度、损失分解、J2、回收预留、鲁棒性等便宜的几项仍然现算.
    archive: 现算之后把结果另行存档的路径 (缺省不存).
    """
    A = Path(res_dir) / "analysis"
    A.mkdir(parents=True, exist_ok=True)
    x_final, fin = evaluate.load_design(final_path)
    x_safe, saf = evaluate.load_design(safe_path)
    trim = tuple(saf["trim_names"])
    layout = design.LAYOUT["name"]
    sim = evaluate.get_simulator(pack, layout)
    R = sim.R
    rule = rule_limits(pack)

    # 1. 损失分解: 优化弹道与数据包基准弹道
    t0 = time.perf_counter()
    res_o = analysis.optimized_flight(sim, x_final)
    sim_b, res_b = analysis.baseline_flight(pack)
    loss = dict(optimized=analysis.loss_breakdown(sim, res_o, float(x_final[1])),
                baseline=analysis.loss_breakdown(sim_b, res_b, params.BASELINE["az"]),
                events=dict(optimized=[[e["name"], e["t"], float(np.linalg.norm(e["y"][:3]) - R.re), float(np.linalg.norm(e["y"][3:6])),
                                        float(e["y"][6])] for e in res_o.events],
                            baseline=[[e["name"], e["t"], float(np.linalg.norm(e["y"][:3]) - sim_b.R.re), float(np.linalg.norm(e["y"][3:6])),
                                      float(e["y"][6])] for e in res_b.events]),
                payload=dict(optimized=float(res_o.payload()), baseline=float(res_b.payload()),
                             baseline_ref=float(analysis.baseline_ref_payload(pack))))
    dump(loss, A / "loss.json")
    log.add("损失分解", time.perf_counter() - t0)
    print("  [损失分解] 优化弹道恒等式残差 %.1e m/s, 基准弹道 %.1e m/s" % (loss["optimized"]["total"]["residual"],
                                                                loss["baseline"]["total"]["residual"]), flush=True)

    # 2、3. 灵敏度: 一阶 (只重新配平) 与重新优化 (固定 tb1, 各情形同一起点同一流程)
    first_cases, res_cases, corner = sensitivity_cases(R, rule)
    t0 = time.perf_counter()
    p_first, rows_first = analysis.first_order(sim, x_safe, trim, first_cases)
    log.add("一阶灵敏度", time.perf_counter() - t0)
    for r in rows_first:
        print("  [一阶]     %-22s 载荷 %9.3f (%+8.3f) 配平残差 %.1e" % (r["case"], r["payload_fine"], r["d_payload"], r["trim_res"]), flush=True)
    t0 = time.perf_counter()
    if resolved == "compute":
        p_res, rows_res = analysis.resolved(pack, x_safe, trim, res_cases, fixed=("tb1",), maxiter=resolved_maxiter, verbose=True)
        if archive:
            dump(dict(tb1=float(x_safe[design.INDEX["tb1"]]), payload_start=p_first, resolved=rows_res, case_setup=[
                dict(name=c["name"], rocket=bool(c.get("rocket")), target=c.get("target"), scale=c.get("scale"), eb_lo=c.get("eb_lo"),
                     tight=c.get("tight")) for c in res_cases]), archive)
    else:
        old = load(resolved)
        if abs(old["tb1"] - x_safe[design.INDEX["tb1"]]) > 1e-6 or abs(old["payload_start"] - p_first) > 1e-3:
            raise RuntimeError("存档的灵敏度结果 (%s) 与当前的安全起点不一致" % resolved)
        p_res, rows_res = old["payload_start"], old["resolved"]
        log.add("重新优化灵敏度 (读存档)", 0.0, source=str(resolved))
    for r in rows_res:
        r["over_rule"] = [k for k in evaluate.INK if r["met"] and r["met"][k] > rule[k]]
    log.add("重新优化灵敏度", time.perf_counter() - t0)
    setup = [dict(name=c["name"], rocket=bool(c.get("rocket")), target=c.get("target"), scale=c.get("scale"), eb_lo=c.get("eb_lo"),
                  tight=c.get("tight")) for c in res_cases] if resolved == "compute" else old["case_setup"]
    dump(dict(start=Path(safe_path).stem, fixed="tb1", tb1=float(x_safe[design.INDEX["tb1"]]),
              payload_start=p_first, first_order=rows_first, resolved=rows_res, rule=rule, corner_target=corner, case_setup=setup),
         A / "sensitivity.json")

    # 4. J2 引力场精化
    t0 = time.perf_counter()
    sim_j2 = Simulator(R, sim.aero, j2=True)
    b = params.BASELINE
    nodes = tuple(("ABS", float(r["T[s]"]), float(r["PHI[deg]"]))
                  for r in csv.DictReader(open(params.DataPack(pack).baseline_program, encoding="utf-8")))
    prog_b = Program(phi=nodes, tb1=b["tb1"], tcoast=b["tcoast"])
    e_b0 = list(sim.fly(prog_b, b["mpl"], b["az"], dt=0.1, s1_glimit=4.0).endpoint())
    e_b1 = list(sim_j2.fly(prog_b, b["mpl"], b["az"], dt=0.1, s1_glimit=4.0).endpoint())
    r_final = sim.fly(design.to_program(x_final), float(x_final[0]), float(x_final[1]), dt=0.1, dt_coast=0.1)
    rn, vn = np.linalg.norm(r_final.final[:3]), np.linalg.norm(r_final.final[3:6])
    j2 = dict(final=analysis.j2_deviation(sim, x_final), safe=analysis.j2_deviation(sim, x_safe),
              retrimmed=analysis.j2_retrim(sim, x_safe, trim),
              baseline=dict(nominal=e_b0, j2=e_b1, deviation=dict(dh=e_b1[0] - e_b0[0], dv=e_b1[1] - e_b0[1], dgamma=e_b1[2] - e_b0[2],
                                                                  dinc=e_b1[3] - e_b0[3])),
              drift=analysis.secular_drift(R, 1.0 / (2.0 / rn - vn * vn / R.mu), r_final.endpoint()[3]))
    dump(j2, A / "j2.json")
    log.add("J2 精化", time.perf_counter() - t0)
    print("  [J2]       设计不变: 高度 %+.1f m 速度 %+.3f m/s 弹道倾角 %+.4f 度 轨道倾角 %+.4f 度; 重新配平后载荷变化 %+.3f kg" % (
        j2["final"]["deviation"]["dh"], j2["final"]["deviation"]["dv"], j2["final"]["deviation"]["dgamma"],
        j2["final"]["deviation"]["dinc"], j2["retrimmed"]["d_payload"]), flush=True)

    # 5. 回收预留
    t0 = time.perf_counter()
    p_rec, rows_rec = analysis.recovery_reserve(sim, x_safe, trim)
    dump(dict(start=p_first, rows=rows_rec), A / "recovery.json")
    log.add("回收预留", time.perf_counter() - t0)
    for r in rows_rec:
        print("  [回收预留] 预留 %d m/s: 推进剂 %.1f kg, 载荷 %9.3f (%+8.3f)" % (r["dv"], r["m_reserve"], r["payload_fine"], r["d_payload"]), flush=True)

    # 6. 数值鲁棒性 (定稿设计不变, 不重新配平)
    t0 = time.perf_counter()
    isp = lambda f: dict(s1_psl=R.s1_psl * f, s1_pvac=R.s1_pvac * f, s2_pvac=R.s2_pvac * f)       # noqa: E731
    rob = analysis.robustness(sim, x_final, [
        dict(name="积分步长 0.1 s", dt=0.1), dict(name="积分步长 0.25 s", dt=0.25), dict(name="积分步长 1.0 s", dt=1.0),
        dict(name="气动系数 +0.01%", aero=1.0001), dict(name="气动系数 -0.01%", aero=0.9999),
        dict(name="参考面积 +0.01%", rocket=dict(sref=R.sref * 1.0001)),
        dict(name="起飞质量 +1 kg", shift=dict(mpl=1.0)), dict(name="发射方位角 +0.001 度", shift=dict(az=0.001)),
        dict(name="发射方位角 +0.01 度", shift=dict(az=0.01)),
        dict(name="两级比冲 +0.1%", rocket=isp(1.001)), dict(name="两级比冲 -0.1%", rocket=isp(0.999))])
    lim = params.DataPack(pack).load()[1]
    order = analysis.step_order(sim, x_final)          # 步长折半序列的收敛阶与 Richardson 外推极限
    dump(dict(payload=float(x_final[0]), rows=rob, order=order,
               tolerance=dict(dh=float(lim.dh), dv=float(lim.dv), dgamma=float(lim.dgamma), dinc=float(lim.dinc))), A / "robustness.json")
    log.add("数值鲁棒性", time.perf_counter() - t0)
    for r in rob:
        print("  [鲁棒]     %-16s 终端偏移 高度 %+9.2f m 速度 %+8.4f m/s 弹道倾角 %+.5f 度 轨道倾角 %+.5f 度" % (
            r["case"], r["dh"], r["dv"], r["dgamma"], r["dinc"]), flush=True)

    # 7. 越过参考系奇异点的解 (不采用): 二次点火后的偏航程序角加 180 度, 再把一次点火时长取为 SING_TB1, 只重新配平
    #    (先粗步长配平, 走不通就把一次点火时长退 1 s; 收敛后再细步长定稿)
    t0 = time.perf_counter()
    xg, r_tr, used_tb1 = design.flip_yaw(x_final), float("inf"), None
    for tb1 in (SING_TB1, SING_TB1 - 1.0):
        xg[design.INDEX["tb1"]] = tb1
        xg, r_tr, _ = optimize.trim(analysis.SerialEval(sim), xg, names=trim, dt=0.5, dt_coast=5.0, tol=1e-4, max_iter=30)
        if r_tr < 1e-3:                               # 细步长定稿. 翻转后的偏航角超出常规变量界, 所以不夹界
            xg, r_tr, _ = optimize.trim(analysis.SerialEval(sim), xg, names=trim, dt=0.1, dt_coast=0.1, tol=1e-4, max_iter=15)
            used_tb1 = tb1
            break
    if used_tb1 is None:
        raise RuntimeError("越过奇异点的解配平不收敛 (一次点火时长 %s、%s s)" % (SING_TB1, SING_TB1 - 1.0))
    r_g = sim.fly(design.to_program(xg), float(xg[0]), float(xg[1]), dt=0.1, dt_coast=0.1, record=0.5)
    d_g = evaluate.digest(r_g, sim.R.re)
    okg, devg, violg = evaluate.check(d_g)
    wc = (r_g.t > r_g.tl["seco1"]) & (r_g.t < r_g.tl["restart"])
    sing = dict(tb1=used_tb1, trim_res=float(r_tr), payload_fine=float(xg[0]), feasible=bool(okg), violations=violg,
                alp_max=float(d_g["met"]["alp_max"]), alp_rate=float(d_g["met"]["alp_rate"]),
                coast_alp_max=float(np.max(np.abs(r_g.aux[:, simulate.A_ALP][wc]))) if wc.any() else float("nan"),
                tcoast=float(xg[design.INDEX["tcoast"]]), tf=r_g.tl["tf"], endpoint=d_g.get("endpoint"),
                range=pipeline.range_angles(evaluate.Evaluator(pack, layout=layout, workers=1), xg))
    dump(sing, A / "singularity.json")
    log.add("奇异点另一侧的解", time.perf_counter() - t0)
    print("  [奇异点]   一次点火 %.1f s: 载荷 %9.3f %s 滑行段攻角最大 %.1f 度, 攻角变化率 %.2f 度/s" % (
        used_tb1, xg[0], "可行" if okg else "不可行:" + ",".join(violg), sing["coast_alp_max"], sing["alp_rate"]), flush=True)

    # 8. 节点数敏感性: 各布局在 tb1 = 193 s 处的存档最优解, 重新积分核对
    t0 = time.perf_counter()
    rows = layout_table(pack, layout_dir)
    with open(A / "layout_sensitivity.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    log.add("节点数敏感性", time.perf_counter() - t0)
    return dict(loss=loss, sensitivity=dict(first_order=rows_first, resolved=rows_res), j2=j2, recovery=rows_rec, robustness=rob,
                layouts=rows)


# ---------------------------------------------------------------- 阶段 D (下): 蒙特卡洛类的拓展模块
def _strip(obj, drop):
    """去掉计时类字段后的 JSON 文本 (逐位比较用)."""
    return json.dumps({k: v for k, v in obj.items() if k not in drop}, sort_keys=True, default=_default)


def _mc_stage(name, cn, final_path, res_dir, log, source, archive, compute, brief):
    """蒙特卡洛类拓展模块的公共流程 (风扰动打靶与落点散布共用): 现算, 或读存档 -> results/analysis/<name>.json.

    source: "compute" 现算 (结果由 compute() 给出); 给文件路径时从存档读入, 并核对它对应当前的定稿设计.
    archive: 现算之后把结果另行存档的路径 (缺省不存); 存档已存在时先把两次结果逐位比较, 结论记在 identical_to_archive 里.
    brief: 结果字典 -> 一行文字 (写日志用).
    """
    A = Path(res_dir) / "analysis"
    A.mkdir(parents=True, exist_ok=True)
    x, _ = evaluate.load_design(final_path)
    if source == "compute":
        t0 = time.perf_counter()
        res = compute()
        res["seconds"], res["origin"] = time.perf_counter() - t0, "现算"
        if archive and Path(archive).exists():
            res["identical_to_archive"] = _strip(load(archive), ()) == _strip(res, ("seconds", "identical_to_archive"))
        log.add(cn, res["seconds"], **({"identical_to_archive": res["identical_to_archive"]} if "identical_to_archive" in res else {}))
        if archive:                                       # 存档里不放耗时与比较结论, 同一设计的两次现算写出的存档逐字节相同
            dump({k: v for k, v in res.items() if k not in ("seconds", "identical_to_archive")}, archive)
    else:
        old = load(source)
        if abs(old["design"]["payload_fine"] - float(x[0])) > 1e-9:
            raise RuntimeError("存档的%s结果 (%s) 与当前的定稿设计不一致" % (cn, source))
        res = dict(old, seconds=0.0, origin="读存档")      # origin 记录结果从哪来 (不占用结果自己的键)
        log.add(cn + " (读存档)", 0.0, source=str(source))
    dump(res, A / ("%s.json" % name))
    tail = "; 与存档逐位%s" % ("一致" if res["identical_to_archive"] else "不一致") if "identical_to_archive" in res else ""
    print("  [%s] %s%s" % (name, brief(res), tail), flush=True)
    return res


def wind_stage(pack, final_path, res_dir, log, source="compute", archive=None):
    """拓展模块 2 (风扰动鲁棒性): 蒙特卡洛打靶, 或读存档 -> results/analysis/wind_mc.json. 现算本机约 4 分半钟."""
    def compute():
        x, fin = evaluate.load_design(final_path)
        _, lim = params.DataPack(pack).load()
        rule = dict(rule_limits(pack), dh=float(lim.dh), dv=float(lim.dv), dgamma=float(lim.dgamma), dinc=float(lim.dinc))
        return wind.monte_carlo(evaluate.get_simulator(pack, fin["layout"]), x, rule)

    def brief(res):
        return "%d 个样本 (两组), %.0fs; 入轨高度偏差 95%% 分位 全额风 %.2f km / 只含随机部分 %.2f km; 未完成的弹道 %d 条" % (
            res["model"]["n"], res["seconds"], res["cases"]["full"]["dispersion"]["dh"]["p95"] / 1e3,
            res["cases"]["random"]["dispersion"]["dh"]["p95"] / 1e3, len(res["failed"]))
    return _mc_stage("wind_mc", "风扰动蒙特卡洛", final_path, res_dir, log, source, archive, compute, brief)


def impact_stage(pack, final_path, res_dir, log, source="compute", archive=None):
    """拓展模块 4 (分离体落点): 四种气动口径的标称落点与散布, 或读存档 -> results/analysis/impact.json. 现算本机约半分钟."""
    def compute():
        x, fin = evaluate.load_design(final_path)
        return impact.monte_carlo(evaluate.get_simulator(pack, fin["layout"]), x, land=impact.land_test(impact.load_land()))

    def brief(res):
        rng = [res["nominal"][m]["ground_km"] for m in impact.MODES]
        hit = res["nominal"]["tumbling"]["land"]
        return "四种口径离发射点 %.1f~%.1f km, 分离后 %.0f~%.0f s 落地; 散布 (纵向标准差) %.2f km; 标称落点%s" % (
            min(rng), max(rng), min(res["nominal"][m]["dt_after_sep"] for m in impact.MODES),
            max(res["nominal"][m]["dt_after_sep"] for m in impact.MODES), res["dispersion"]["tumbling"]["sigma_km"][0],
            "在陆地上" if hit else ("在海里" if hit is False else "没有海岸线数据, 未判海陆"))
    return _mc_stage("impact", "分离体落点散布", final_path, res_dir, log, source, archive, compute, brief)


def layout_table(pack, layout_dir):
    """各节点布局的存档最优解 (同一 tb1) 重新积分: 载荷、可行性、程序表行数与两通道折点数."""
    import verify
    rows, current = [], design.LAYOUT["name"]
    for path in sorted(Path(layout_dir).glob("*.json")):
        x, _ = evaluate.load_design(path)
        sim = evaluate.make_simulator(pack, design.LAYOUT["name"])
        res = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.1, dt_coast=0.1)
        d = evaluate.digest(res, sim.R.re)
        ok, dev, viol = evaluate.check(d)
        tab = design.program_table(res)
        t = [r[0] for r in tab]
        rows.append(dict(layout=design.LAYOUT["name"], n_phi=len(res.tabs["phi"].t), n_psi=len(res.tabs["psi"].t) if res.tabs["psi"] else 0,
                         n_rows=len(tab), k_phi=verify.effective_nodes(t, [round(r[1], 6) for r in tab]),
                         k_psi=verify.effective_nodes(t, [round(r[2], 6) for r in tab]),
                         tb1="%.3f" % x[design.INDEX["tb1"]], tcoast="%.2f" % x[design.INDEX["tcoast"]], tf="%.2f" % res.tl["tf"],
                         payload="%.3f" % x[0], feasible=ok, violations="+".join(viol), active="+".join(evaluate.active_set(d)) if ok else "",
                         design=path.name))
    design.use_layout(current)
    return rows


# ---------------------------------------------------------------- 阶段 E (上): 报告用图
def figures_stage(pack, final_path, cand_dir, res_dir, log):
    """生成报告里的全部图 -> results/figs/report/*.png. 返回 {图名: 路径}."""
    from . import figs
    R_dir = Path(res_dir)
    out = R_dir / "figs" / "report"
    x, fin = evaluate.load_design(final_path)
    sim = evaluate.get_simulator(pack, fin["layout"])
    res = export.export_all(sim, x, R_dir / "_fig_tmp", "fig", dt=0.1)       # 与交付 CSV 同一次积分 (细步长, 0.5 s 记录)
    import shutil
    shutil.rmtree(R_dir / "_fig_tmp", ignore_errors=True)
    sim_b, res_b = analysis.baseline_flight(pack, dt=0.1)
    rule = rule_limits(pack)
    A = R_dir / "analysis"
    loss = load(A / "loss.json")
    sens = load(A / "sensitivity.json")
    j2 = load(A / "j2.json")
    rec = load(A / "recovery.json")
    backup = load(A / "backup_same_duration.json")
    cands = figs.load_candidates(cand_dir)
    made = {}
    t0 = time.perf_counter()
    made["profile"] = figs.fig_profile(sim, res, float(x[1]), out / "fig_profile.png")
    made["loads"] = figs.fig_loads(sim, res, float(x[1]), out / "fig_loads.png", rule)
    made["mass"] = figs.fig_mass_thrust(sim, res, float(x[1]), out / "fig_mass_thrust.png")
    made["program"] = figs.fig_program(sim, res, float(x[1]), out / "fig_program.png")
    made["ground"] = figs.fig_ground(sim, res, res_b, out / "fig_ground.png")
    made["compare"] = figs.fig_compare(sim, res, float(x[1]), res_b, params.BASELINE["az"], out / "fig_compare.png")
    alt = dict(tf=backup["tl"]["tf"], payload=backup["payload_fine"]) if backup.get("available") else None     # 与基准同时长的备选
    made["pareto"] = figs.fig_pareto(cands, dict(tf=res_b.tl["tf"], payload=res_b.payload()), out / "fig_pareto.png", alt)
    made["family"] = figs.fig_family(cands, out / "fig_family.png", limit_deg=pipeline.RANGE_LIMIT)
    made["loss"] = figs.fig_loss(loss, out / "fig_loss.png")
    made["sensitivity"] = figs.fig_sensitivity(sens, out / "fig_sensitivity.png")
    made["layouts"] = figs.fig_layouts(out / "fig_layouts.png", A / "layout_sensitivity.csv")
    lim = params.DataPack(pack).load()[1]
    made["j2"] = figs.fig_j2_recovery(j2, rec, out / "fig_j2_recovery.png",
                                      dict(dh=float(lim.dh), dv=float(lim.dv), dgamma=float(lim.dgamma), dinc=float(lim.dinc)))
    mc = load(A / "wind_mc.json")                     # 拓展模块 2: 风扰动打靶 (结果现算或读存档, 图都从结果文件画)
    made["wind_profile"] = figs.fig_wind_profile(mc, out / "fig_wind_profile.png")
    made["wind_dispersion"] = figs.fig_wind_dispersion(mc, out / "fig_wind_dispersion.png")
    made["wind_violation"] = figs.fig_wind_violation(mc, out / "fig_wind_violation.png")
    made["impact"] = figs.fig_impact(load(A / "impact.json"), impact.load_land(), out / "fig_impact.png")   # 拓展模块 4: 一子级落点
    ev = evaluate.Evaluator(pack, layout=fin["layout"], workers=1)
    try:                                          # 每个可行候选一页九宫格概览图 (图表包里与报告用图一起交)
        made.update(pipeline.candidate_figures(ev, load_all(cand_dir), R_dir / "figs" / "candidates"))
    finally:
        ev.close()
    log.add("出图 (报告用图 + 候选概览)", time.perf_counter() - t0, count=len(made))
    return made




# ---------------------------------------------------------------- 可复现性的证据文件
def reproducibility(ref_cands, test_cands, out_json, method, kind, machine=None):
    """两组候选设计逐位比较 (设计向量、载荷、可行性; 另比差分进化与容差估值), 结果写成证据文件.

    ref_cands / test_cands 是两个 candidates 目录; kind 为 "two_runs" (两次从零优化) 或 "full_vs_archive" (从零优化对存档).
    差分进化、容差估值这两个附加结果只在一侧存在时无从比较, 记在 unpaired 里, 不计入项数也不算不一致.
    """
    def load_run(cand_dir):
        cand_dir = Path(cand_dir)
        out = {p.stem: load(p) for p in sorted(cand_dir.glob("*.json"))}
        for name in ("de_check", "tolerance_corners"):
            if (cand_dir.parent / ("%s.json" % name)).exists():
                out[name] = load(cand_dir.parent / ("%s.json" % name))
        return out
    a, b = load_run(ref_cands), load_run(test_cands)
    if not a or not b:
        raise RuntimeError("逐位比较的两边都要有候选设计: %s (%d 个), %s (%d 个)" % (ref_cands, len(a), test_cands, len(b)))
    items, bad, unpaired = [], [], []
    for tag in sorted(set(a) | set(b)):
        if tag in ("de_check", "tolerance_corners") and (tag in a) != (tag in b):
            unpaired.append(tag)
            continue
        ca, cb = a.get(tag), b.get(tag)
        if tag in ("de_check", "tolerance_corners"):          # 计时字段 (seconds) 因机器负载而异, 不参与比较
            strip = lambda c: {k: v for k, v in c.items() if k != "seconds"}  # noqa: E731
            same = json.dumps(strip(ca), sort_keys=True, default=_default) == json.dumps(strip(cb), sort_keys=True, default=_default)
        else:
            same = ca is not None and cb is not None and ca["vector"] == cb["vector"] and ca["payload_fine"] == cb["payload_fine"]
        items.append(dict(tag=tag, identical=bool(same)))
        if not same:
            bad.append(tag)
    out = dict(kind=kind, method=method, machine=machine or "", items=len(items), mismatch=len(bad), differing=bad, unpaired=unpaired,
               detail=items, reference=str(ref_cands), test=str(test_cands))
    dump(out, out_json)
    return out


def copy_run_results(run_dir, res_dir):
    """把优化运行目录里报告要用的两个文件拷到结果目录 (Pareto 表、差分进化结果)."""
    import shutil
    for name in ("pareto_payload_vs_time.csv", "de_check.json"):
        src = Path(run_dir) / name
        if src.exists():
            shutil.copy(src, Path(res_dir) / name)
