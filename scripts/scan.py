"""延续扫描: 固定二级一次点火时长 tb1, 逐点求最大载荷 (滑行时长自由), 每个点在细步长上复核.

用法: python scripts/scan.py <数据包目录> <起点 json> <布局> <tb1 列表(逗号分隔)> <输出前缀> [粗步长迭代上限]

每点: 从上一点的设计出发 -> solve() -> 细步长 (dt=0.1) 重新配平并评估. 结果追加到 <前缀>.csv,
设计存 <前缀>_<tb1>.json. 已在 CSV 里的 tb1 会跳过 (可续跑).
"""
import csv
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np

from src import design, evaluate, optimize

FIELDS = ["tb1", "tcoast", "tf", "payload", "payload_fine", "meco", "fair", "ign", "seco1", "restart",
          "qmax", "alp_max", "alp_tr", "nx1", "nx2", "nymax", "alp_rate", "h_seco1", "v_seco1", "h_restart", "v_restart",
          "active", "feasible", "trim_names", "trim_cond", "seconds", "nit", "az"]


def event_state(d, name, k):
    for e in d["events"]:
        if e[0] == name:
            return e[k]
    return float("nan")


def fine_check(ev, x, info):
    """细步长定稿评估: 同一组配平分量在 dt=0.1 上重新配平."""
    x, d = optimize.polish(ev, x, info["trim_names"], dt=0.1)
    ok, dev, viol = evaluate.check(d)
    return x, d, ok, viol


def main():
    pack, start, layout, tb1s, prefix = sys.argv[1], sys.argv[2], sys.argv[3], [float(v) for v in sys.argv[4].split(",")], sys.argv[5]
    maxiter = int(sys.argv[6]) if len(sys.argv) > 6 else 120
    design.use_layout(layout)
    x, _ = evaluate.load_design(start)
    csv_path = Path(prefix + ".csv")
    done = {}
    if csv_path.exists():
        for row in csv.DictReader(open(csv_path, encoding="utf-8")):
            done[round(float(row["tb1"]), 4)] = row
        last = sorted(done)[-1] if done else None
        if last is not None:
            x, _ = evaluate.load_design("%s_%.2f.json" % (prefix, last))
    rows = [done[k] for k in sorted(done)]
    ev = evaluate.Evaluator(pack, layout=layout)
    try:
        for tb1 in tb1s:
            if round(tb1, 4) in done:
                continue
            x = x.copy()
            x[design.INDEX["tb1"]] = tb1
            t0 = time.perf_counter()
            x, info = optimize.solve(ev, x, fixed=("tb1",), maxiter=maxiter, verbose=True, label="tb1=%.2f" % tb1)
            secs = time.perf_counter() - t0
            x, d, ok, viol = fine_check(ev, x, info)
            m = d["met"]
            ev_ = d["events"]
            row = dict(tb1="%.4f" % tb1, tcoast="%.3f" % x[design.INDEX["tcoast"]], tf="%.3f" % d["tl"]["tf"],
                       payload="%.3f" % info["digest"]["payload"], payload_fine="%.3f" % x[0],
                       **{k: "%.3f" % d["tl"][k] for k in ("meco", "fair", "ign", "seco1", "restart")},
                       qmax="%.4f" % (m["qmax"] / 1e3), alp_max="%.4f" % m["alp_max"], alp_tr="%.4f" % m["alp_tr"],
                       nx1="%.4f" % m["nx1"], nx2="%.4f" % m["nx2"], nymax="%.4f" % m["nymax"], alp_rate="%.4f" % m["alp_rate"],
                       h_seco1="%.0f" % event_state({"events": ev_}, "二级一次关机", 2), v_seco1="%.2f" % event_state({"events": ev_}, "二级一次关机", 3),
                       h_restart="%.0f" % event_state({"events": ev_}, "二级二次点火", 2), v_restart="%.2f" % event_state({"events": ev_}, "二级二次点火", 3),
                       active="+".join(evaluate.active_set(d)), feasible=ok, trim_names="+".join(info["trim_names"]),
                       trim_cond="%.1f" % info["trim_cond"], seconds="%.1f" % secs, nit=sum(s["nit"] for s in info["stages"]),
                       az="%.4f" % x[design.INDEX["az"]])
            rows.append({k: str(v) for k, v in row.items()})
            print("tb1=%7.2f 载荷=%9.3f (细步长 %9.3f) %s 滑行=%7.2f tf=%8.2f  SECO1 %.0f km/%.0f  活跃=%s  配平=%s(%.0f)  %ds" % (
                tb1, info["digest"]["payload"], x[0], "可行" if ok else "不可行:" + ",".join(viol), x[design.INDEX["tcoast"]],
                d["tl"]["tf"], float(row["h_seco1"]) / 1e3, float(row["v_seco1"]), row["active"], row["trim_names"],
                info["trim_cond"], secs), flush=True)
            evaluate.save_design("%s_%.2f.json" % (prefix, tb1), x, dict(info=info, layout=layout, fine=d))
            with open(csv_path, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=FIELDS)
                w.writeheader()
                for r in rows:
                    w.writerow({k: r.get(k, "") for k in FIELDS})
    finally:
        ev.close()


if __name__ == "__main__":
    main()
