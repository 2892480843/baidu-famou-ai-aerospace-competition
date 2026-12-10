"""求解风鲁棒备选方案并存档 (design/robust.json), 供报告 8.5 节与一键流程使用.

做法 (算法见 src/robust.py): 从定稿设计的打靶存档 (design/wind_mc.json) 算出 "把风致越界概率压到目标值所需的裕度" (两种峰值口径取较大的一个),
按它收紧动压与跨声速攻角的内缩限值 (其余限值不变), 从定稿设计出发求解. 求解的做法与重新优化的灵敏度相同 (analysis.resolved):
固定二级一次点火时长, 限值分 ramp 级从内缩限值延续收紧到目标值、各级直接在该级限值上求解, optimize.solve (含回退) 之后细步长 polish.
两处收尾见 solve_admissible: 解只比限值高一点点时, 收紧一点重解一级; 二次点火处的航程角超过 89.5 度时, 把一次点火时长每次退 0.1 s 重解.

迭代 (--mc2): 裕度假设风致增量是加性的 (不随名义设计变化). 这条假设对动压基本成立, 对跨声速攻角不成立: 名义攻角压低之后, 跨声速攻角峰
挪到了风更大的高度, 增量变大 (实测 95% 分位数从 1.39 度涨到 1.87 度). 所以对求出的设计再打一次靶, 把它的打靶存档用 --mc2 传进来,
按 "每一项取两次迭代里较大的增量" 重定裕度, 再解一次. 存档里两次迭代都留着 (iterations), 主体是最后一次的设计.

除目标值的主设计之外, 同时按第一次迭代的裕度求出另外四个情形的载荷, 供 "目标—裕度—代价" 表使用: 目标 90% 与 99%, 以及只收紧动压、
只收紧跨声速攻角 (用来分摊两项裕度各自的代价).

求解要几分钟, 而且是优化不是分析, 所以不进一键流程: 这里求解一次并存档, 一键流程读存档 (导出四份 CSV、过独立校验器、打靶).
存档的主体是候选摘要的格式 (layout、vector、payload_fine 等), 一键流程按导出候选的同一套办法导出它.

用法: python scripts/robust_design.py --data <数据包目录> [--target 0.95] [--maxiter 60] [--ramp 6] [--mc2 上一次迭代设计的打靶存档]
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import analysis, design, evaluate, pipeline, robust, stages  # noqa: E402

RANGE_LIMIT = pipeline.RANGE_LIMIT     # 二次点火处航程角上限 (度), 与主流程一致
OTHERS = (("p90", 0.90, None), ("p99", 0.99, None), ("q_only", None, ("qmax",)), ("alp_tr_only", None, ("alp_tr",)))
TIGHT_OF = dict(qmax="q", alp_tr="alp_tr")     # 约束 -> 内缩限值的键
MARGIN_RETRY, RETIGHTEN = 0.005, 0.004         # 解只比限值高 MARGIN_RETRY 以内时, 把限值再收紧 RETIGHTEN 重解一级


def solve_one(pack, x, trim, name, tight, maxiter, ramp):
    """一个情形: 固定一次点火时长求解 (限值分 ramp 级延续收紧) -> 摘要 (载荷、可行性、峰值、航程角、各阶段记录)."""
    _, rows = analysis.resolved(pack, x, trim, [dict(name=name, tight=tight, ramp=ramp)], fixed=("tb1",), maxiter=maxiter,
                                backoff_iter=15, verbose=True)
    r = dict(rows[0])
    r.pop("seconds", None)
    ev = evaluate.Evaluator(pack, layout=design.LAYOUT["name"], workers=1)
    try:
        r["range"] = pipeline.range_angles(ev, np.array([r["vector"][n] for n in design.NAMES]))
    finally:
        ev.close()
    return r


def violations_under(r, tight):
    """按给定的限值 (没给出的取内缩限值) 判定的越界项; 配平残差过大的记 "配平"."""
    lim = dict(evaluate.TIGHT)
    lim.update(tight)
    return [k for k, l in evaluate.INK.items() if r["met"][k] > lim[l] * (1.0 + evaluate.NTOL)] + (["配平"] if r["trim_res"] >= 1e-2 else [])


def over_by(r, tight):
    """解相对给定那几项限值的最大相对越界量 (都满足时不超过 0)."""
    return max(r["met"][k] / tight[l] - 1.0 for k, l in evaluate.INK.items() if l in tight)


def solve_admissible(pack, x, trim, name, tight, maxiter, ramp):
    """求解, 并处理两种收尾. 返回 (摘要, 实际出发的设计向量).

    (1) 解出来只比限值高出一点点 (MARGIN_RETRY 以内): 粗细步长之间跨声速攻角的峰值差有 1e-3 量级, 回退不一定盖得住.
        把限值再收紧 RETIGHTEN, 从这个解出发直接解一级 (ramp = 1), 再按原来的限值判可行.
    (2) 可行, 但二次点火处的航程角超过上限: 把一次点火时长每次退 0.1 s 重解 (最多 6 次).
    """
    x0 = np.array(x, float)
    for attempt in range(6):
        r = solve_one(pack, x0, trim, name, tight, maxiter, ramp)
        over = over_by(r, tight)
        if r["trim_res"] < 1e-2 and 0.0 < over <= MARGIN_RETRY:
            print("  [%s] 解只比收紧的限值高 %.2f%%: 把限值再收紧 %.2f%%, 从这个解出发重解一级" % (name, 100.0 * over, 100.0 * RETIGHTEN), flush=True)
            r2 = solve_one(pack, np.array([r["vector"][n] for n in design.NAMES]), trim, name + " 收紧重解",
                           {k: v * (1.0 - RETIGHTEN) for k, v in tight.items()}, maxiter, 1)
            if not violations_under(r2, tight):
                r = dict(r2, tightened_retry=RETIGHTEN)
        r["feasible"], r["violations"] = not violations_under(r, tight), violations_under(r, tight)
        r["attempts"] = attempt + 1
        if not r["feasible"] or r["range"]["restart"] <= RANGE_LIMIT:
            return r, x0
        print("  [%s] 二次点火处航程角 %.3f 度超过上限 %.1f 度, 一次点火时长退到 %.2f s 重解" % (
            name, r["range"]["restart"], RANGE_LIMIT, x0[design.INDEX["tb1"]] - 0.1), flush=True)
        x0 = x0.copy()
        x0[design.INDEX["tb1"]] -= 0.1
    return r, x0


def brief(r):
    return "载荷 %.3f kg %s 动压 %.3f kPa 跨声速攻角 %.3f 度 航程角 %.2f 度 一次点火 %.2f s 配平残差 %.1e" % (
        r["payload_fine"], "可行" if r["feasible"] else "不可行:" + ",".join(r["violations"]), r["met"]["qmax"] / 1e3, r["met"]["alp_tr"],
        r["range"]["restart"], r["vector"]["tb1"], r["trim_res"])


def load_mc(path, payload):
    """读一个打靶存档, 并核对它是属于载荷为 payload 的那个设计的."""
    mc = stages.load(path)
    if abs(mc["design"]["payload_fine"] - payload) > 1e-6:
        raise SystemExit("打靶存档 %s 对应的设计 (载荷 %.3f kg) 与当前的设计 (载荷 %.3f kg) 不一致" % (path, mc["design"]["payload_fine"], payload))
    return mc


def iteration_record(k, source, margins, r, base):
    """一次迭代的记录 (写进存档)."""
    return dict(k=k, margins_source=source, margins=margins, tight={TIGHT_OF[n]: margins[n]["limit"] for n in robust.KEYS},
                payload_fine=r["payload_fine"], d_payload=r["payload_fine"] - base, feasible=r["feasible"], violations=r["violations"],
                range=r["range"], attempts=r["attempts"], tb1_start=r["tb1_start"], tightened_retry=r.get("tightened_retry"),
                met={q: r["met"][q] for q in ("qmax", "alp_tr")}, vector=r["vector"])


def main(argv=None):
    ap = argparse.ArgumentParser(description="求解风鲁棒备选方案并存档")
    ap.add_argument("--data", required=True, help="数据包目录")
    ap.add_argument("--target", type=float, default=0.95, help="目标: 这么多比例的风样本不越界")
    ap.add_argument("--maxiter", type=int, default=60, help="最后一级限值里外层 SLSQP 的迭代上限 (延续各级取一半)")
    ap.add_argument("--ramp", type=int, default=6, help="限值延续的级数 (第一次迭代; 缺省 6): 改动的限值从内缩限值按几何级数分几级收到目标值")
    ap.add_argument("--ramp2", type=int, default=8, help="第二次迭代的限值延续级数 (裕度更大, 级数多一些)")
    ap.add_argument("--mc", default=str(ROOT / "design" / "wind_mc.json"), help="定稿设计的打靶存档")
    ap.add_argument("--mc2", default=None, help="上一次迭代求出的设计的打靶存档: 给了就做第二次迭代")
    ap.add_argument("--out", default=str(ROOT / "design" / "robust.json"), help="存档输出路径")
    args = ap.parse_args(argv)
    x, fin = evaluate.load_design(ROOT / "design" / "final.json")
    base = float(x[0])
    mc1 = load_mc(args.mc, base)
    levels = robust.LEVELS if args.target in robust.LEVELS else tuple(sorted(robust.LEVELS + (args.target,)))
    req1 = robust.required(mc1, levels=levels)
    trim = tuple(fin["trim_names"])
    t_all = time.perf_counter()
    others, iterations, main_r, margins, last_r = {}, [], None, None, None
    plan = [("main", args.target, None, args.mc, args.ramp)] + ([(None, args.target, None, args.mc2, args.ramp2)] if args.mc2 else []) \
        + [(k, lv if lv is not None else args.target, only, None, args.ramp) for k, lv, only in OTHERS]
    for key, level, only, mc_path, ramp in plan:
        second = key is None                                   # 第二次迭代: 裕度按上一次迭代设计的打靶重定, 每项取两次迭代里较大的增量
        if second:
            ch1 = margins
            ch_new = robust.choose(robust.required(load_mc(mc_path, main_r["payload_fine"]), levels=levels), level)
            ch = {k: dict(delta=max(ch1[k]["delta"], ch_new[k]["delta"]), frac=max(ch1[k]["frac"], ch_new[k]["frac"]),
                          limit=ch1[k]["limit"] - max(0.0, ch_new[k]["delta"] - ch1[k]["delta"])) for k in robust.KEYS}
            key, name = "main2", "风鲁棒 main 第二次迭代"
        else:
            ch = robust.choose(req1, level)
            name = "风鲁棒 %s" % key
        tight = {TIGHT_OF[k]: ch[k]["limit"] for k in (only or robust.KEYS)}
        t0 = time.perf_counter()
        print("== %s: 目标 %.0f%% 不越界, 收紧 %s" % (name, 100.0 * level, "、".join("%s <= %.4f" % (k, v) for k, v in tight.items())), flush=True)
        r, x0 = solve_admissible(args.data, x, trim, name, tight, args.maxiter, ramp)
        r.update(level=level, tight=tight, margins={k: ch[k] for k in (only or robust.KEYS)}, seconds=time.perf_counter() - t0,
                 tb1_start=float(x0[design.INDEX["tb1"]]), range_limit=RANGE_LIMIT)
        if key in ("main", "main2"):
            last_r = r                                               # 主设计的完整摘要 (候选摘要的格式, 一键流程按导出候选的同一套办法用它)
        print("  [%s] %s, %.0fs" % (name, brief(r), r["seconds"]), flush=True)
        if key == "main":
            margins, main_r = r["margins"], r
            iterations.append(iteration_record(1, "定稿设计的打靶 (%s)" % Path(mc_path).name, r["margins"], r, base))
        elif second:
            iterations.append(iteration_record(2, "第一次迭代设计的打靶 (%s), 每项取两次迭代里较大的增量" % Path(mc_path).name, r["margins"], r, base))
        else:
            others[key] = r
    last = iterations[-1]
    arch = dict(
        说明="风鲁棒备选方案 (报告 8.5 节): 按把风致越界概率压到目标值所需的裕度收紧动压与跨声速攻角的内缩限值, 从定稿设计出发求解; "
            "给了上一次迭代设计的打靶存档时按它重定裕度再解一次 (iterations 按次序留着). 由 scripts/robust_design.py 生成; "
            "一键流程读这个存档, 把主体设计导出成四份 CSV 并过独立校验器, 再读它的打靶存档.",
        source=dict(tag="final", payload_fine=base, vector=fin["vector"]), target=args.target, case=robust.CASE,
        required=req1, chosen={k: last["margins"][k] for k in robust.KEYS}, tight=last["tight"], iterations=iterations,
        layout=fin["layout"], vector=last["vector"], payload_fine=last["payload_fine"], feasible=last["feasible"],
        violations=last["violations"], trim_names=list(trim), d_payload=last["d_payload"],
        met=last_r["met"], tl=last_r["tl"], endpoint=last_r["endpoint"], rule_met=last_r["rule_met"], range=last_r["range"],
        trim_res=last_r["trim_res"], failed_start=bool(last_r.get("failed_start")), stages=last_r["stages"],
        solve=dict(maxiter=args.maxiter, backoff_iter=15, ramp=args.ramp, ramp2=args.ramp2 if args.mc2 else None, n_iterations=len(iterations),
                   fixed=["tb1"], range_limit=RANGE_LIMIT, attempts=last["attempts"], tb1_start=last["tb1_start"],
                   tightened_retry=last.get("tightened_retry"),
                   procedure="analysis.resolved (限值延续收紧, 各级直接求解; optimize.solve 含回退, 再 polish)"),
        others={k: {f: r[f] for f in ("level", "tight", "margins", "payload_fine", "feasible", "violations", "trim_res", "range",
                                      "attempts", "tb1_start", "stages")} | dict(d_payload=r["payload_fine"] - base,
                                                                                 met={q: r["met"][q] for q in ("qmax", "alp_tr")}, tb1=r["vector"]["tb1"],
                                                                                 tightened_retry=r.get("tightened_retry"))
                for k, r in others.items()})
    stages.dump(arch, args.out)
    print("已写入 %s: %d 次迭代; 风鲁棒备选方案载荷 %.3f kg (定稿 %.3f kg, %+.3f kg), 共 %.0fs" % (
        args.out, len(iterations), last["payload_fine"], base, last["d_payload"], time.perf_counter() - t_all))
    return 0 if last["feasible"] else 1


if __name__ == "__main__":
    sys.exit(main())
