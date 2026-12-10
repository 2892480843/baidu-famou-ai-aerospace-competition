"""G2 汇总: 从一次优化运行目录读出 Pareto 表、峰值方案的终端残差与约束裕度、活跃约束、耗时、交叉验证与容差估值.

用法: python scripts/g2_summary.py <运行目录> [基准载荷 kg]
所有数字直接读自 results 下的文件, 不手抄.
"""
import csv
import json
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from src import evaluate  # noqa: E402

CN = dict(qmax="动压", alp_max="攻角", alp_tr="跨声速攻角", nx1="一级轴向过载", nx2="二级轴向过载", nymax="法向过载", alp_rate="攻角变化率")
RULE = dict(qmax=40e3, alp_max=8.0, alp_tr=3.0, nx1=4.0, nx2=12.0, nymax=2.0, alp_rate=5.0)


def main():
    run = pathlib.Path(sys.argv[1])
    base = float(sys.argv[2]) if len(sys.argv) > 2 else 8214.7
    rows = list(csv.DictReader(open(run / "pareto_payload_vs_time.csv", encoding="utf-8")))
    log = json.loads((run / "run_log.json").read_text(encoding="utf-8"))
    summ = json.loads((run / "optimize_summary.json").read_text(encoding="utf-8")) if (run / "optimize_summary.json").exists() else {}
    best = summ.get("best") or max((r for r in rows if r["feasible"] == "True"), key=lambda r: float(r["payload"]))["tag"]
    print("== Pareto 表 (按入轨时刻; 仅可行点) ==")
    print("  %-18s %8s %9s %9s %9s %8s  %s" % ("候选", "tb1 s", "滑行 s", "t_f s", "载荷 kg", "比基准", "到限约束"))
    for r in rows:
        if r["feasible"] == "True":
            print("  %-18s %8s %9s %9s %9s %+7.1f%%  %s" % (
                r["tag"], r["tb1"], r["tcoast"], r["tf"], r["payload"], 100.0 * (float(r["payload"]) / base - 1.0),
                "、".join(CN.get(k, k) for k in r["active"].split("+") if k)))
    bad = [r for r in rows if r["feasible"] != "True"]
    print("  不可行的尝试 %d 个: %s" % (len(bad), "、".join(r["tag"] for r in bad)))
    c = json.loads((run / "candidates" / ("%s.json" % best)).read_text(encoding="utf-8"))
    dev, met = c["terminal_dev"], c["met"]
    print("== 峰值方案 %s: 载荷 %.3f kg (基准 %.1f kg, %+.1f%%) ==" % (best, c["payload_fine"], base, 100.0 * (c["payload_fine"] / base - 1.0)))
    tl = c["tl"]
    print("  时序 s: 一级关机 %.3f 分离 %.3f 二级点火 %.3f 抛罩 %.3f 一次关机 %.3f 二次点火 %.3f 入轨 %.3f (一次点火 %.3f, 滑行 %.3f, 二次点火 %.3f)" % (
        tl["meco"], tl["sep"], tl["ign"], tl["fair"], tl["seco1"], tl["restart"], tl["tf"], c["vector"]["tb1"], c["vector"]["tcoast"],
        tl["tf"] - tl["restart"]))
    print("  发射方位角 %.4f 度; 二次点火处航程角 %.2f 度, 入轨点 %.2f 度 (参考系奇异点在 90 度)" % (
        c["vector"]["az"], c["range"]["restart"], c["range"]["tf"]))
    print("  终端残差 (占规则容差): dh %+.4f m (%.4f%%)  dV %+.6f m/s (%.4f%%)  dgam %+.7f 度 (%.4f%%)  dinc %+.7f 度 (%.4f%%)" % (
        dev["dh"], 100 * abs(dev["dh"]) / 10e3, dev["dv"], 100 * abs(dev["dv"]) / 50.0, dev["dgamma"], 100 * abs(dev["dgamma"]) / 0.5,
        dev["dinc"], 100 * abs(dev["dinc"]) / 0.5))
    print("  过程约束峰值 (规则限值, 内缩限值, 相对规则限值的裕度):")
    for k in ("qmax", "alp_tr", "alp_max", "nx1", "nx2", "nymax", "alp_rate"):
        tight = evaluate.TIGHT[evaluate.INK[k]]
        print("    %-10s %9.4f  (限值 %g, 内缩 %g, 裕度 %+.2f%%)" % (CN[k], met[k], RULE[k], tight, 100.0 * (1.0 - met[k] / RULE[k])))
    print("    节流比范围 %.4f ~ %.4f; 攻角变化率峰值 %.4f 度/s" % (met["eta_min"], met["eta_max"], met["alp_rate"]))
    secs = {s["step"]: s["seconds"] for s in log["steps"]}
    pts = {k: v for k, v in secs.items() if k.startswith("优化点")}
    print("== 耗时 == 优化阶段合计 %.0f s (记录时刻); 各点: 最快 %.1f s, 中位 %.1f s, 最慢 %.1f s (%s); 差分进化 %.0f s" % (
        sum(secs.values()), min(pts.values()), sorted(pts.values())[len(pts) // 2], max(pts.values()),
        max(pts, key=pts.get), secs.get("差分进化交叉验证", float("nan"))))
    if (run / "de_check.json").exists():
        de = json.loads((run / "de_check.json").read_text(encoding="utf-8"))
        n_ok = de["hist"][-1][3] if len(de["hist"][-1]) > 3 else -1
        print("== 差分进化交叉验证 == 种群 %d, %d 代, %.0f s: 最优个体载荷 %.3f kg 可行 %s (起点 %.3f kg); 末代可行且配平收敛的个体 %d/%d, 末代适应度中位数 %.2f" % (
            de["pop"], de["gens"], de["seconds"], de["payload_fine"], de["feasible"], de["seed_payload"], n_ok, de["pop"], de["hist"][-1][2]))
    if (run / "tolerance_corners.json").exists():
        print("== 容差利用估值 (设计不变, 只把终端条件挪到容差盒角点) ==")
        for name, v in json.loads((run / "tolerance_corners.json").read_text(encoding="utf-8")).items():
            print("  %-30s 载荷 %9.3f kg (%+8.3f) %s" % (name, v["payload_fine"], v["d_payload"], "可行" if v["feasible"] else "不可行:" + ",".join(v["violations"])))
    if summ.get("figures"):
        print("== 概览图 == %d 张: %s" % (len(summ["figures"]), summ["figures"][best]))


if __name__ == "__main__":
    main()
