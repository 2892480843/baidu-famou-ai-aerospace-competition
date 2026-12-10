"""布局对比: 把一个已知设计投影到各个节点布局, 在同一 tb1 下分别求最大载荷.

用来量化每个节点的边际价值 (节点数敏感性) 与偏航通道的收益.

用法: python scripts/compare_layouts.py <数据包目录> <参考设计 json> <布局逗号列表> <tb1 数值> <输出 csv>
"""
import csv
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

import numpy as np

from src import design, evaluate, optimize, seed

FIELDS = ["layout", "n_phi", "n_psi", "n_rows", "tb1", "tcoast", "tf", "payload", "payload_fine", "qmax", "alp_max", "alp_tr",
          "nx1", "nx2", "alp_rate", "active", "feasible", "trim_names", "trim_cond", "seconds", "design"]


def main():
    pack, ref, layouts, tb1, out = sys.argv[1], sys.argv[2], sys.argv[3].split(","), float(sys.argv[4]), sys.argv[5]
    x_ref, d_ref = evaluate.load_design(ref)
    layout_ref = design.LAYOUT["name"]
    sim = evaluate.get_simulator(pack, layout_ref)
    res_ref = sim.fly(design.to_program(x_ref), float(x_ref[0]), float(x_ref[1]), dt=0.5)
    rows = []
    for layout in layouts:
        design.use_layout(layout_ref)
        x0 = seed.from_design(x_ref, layout_ref, layout, res_ref, tb1=tb1)
        ev = evaluate.Evaluator(pack, layout=layout)
        try:
            t0 = time.perf_counter()
            x, info = optimize.solve(ev, x0, fixed=("tb1",), verbose=False, label=layout)
            secs = time.perf_counter() - t0
            x, d = optimize.polish(ev, x, info["trim_names"], dt=0.1)
            ok, dev, viol = evaluate.check(d)
            res = ev.fly(x, dt=0.25)
            n_phi = len(res.tabs["phi"].t)
            n_psi = len(res.tabs["psi"].t) if res.tabs["psi"] is not None else 0
            n_rows = len(design.program_table(res))
            m = d["met"]
            row = dict(layout=layout, n_phi=n_phi, n_psi=n_psi, n_rows=n_rows, tb1="%.2f" % tb1,
                       tcoast="%.2f" % x[design.INDEX["tcoast"]], tf="%.2f" % d["tl"]["tf"], payload="%.3f" % info["digest"]["payload"],
                       payload_fine="%.3f" % x[0], qmax="%.4f" % (m["qmax"] / 1e3), alp_max="%.4f" % m["alp_max"],
                       alp_tr="%.4f" % m["alp_tr"], nx1="%.4f" % m["nx1"], nx2="%.4f" % m["nx2"], alp_rate="%.4f" % m["alp_rate"],
                       active="+".join(evaluate.active_set(d)), feasible=ok, trim_names="+".join(info["trim_names"]),
                       trim_cond="%.1f" % info["trim_cond"], seconds="%.0f" % secs,
                       design="%s_%s_%.2f.json" % (out[:-4], layout, tb1))
            evaluate.save_design(row["design"], x, dict(info=info, fine=d, layout=layout))
            print("%-7s 俯仰%2d+偏航%d 行数%2d  载荷 %9.3f (细 %9.3f) %s 滑行=%7.2f  活跃=%-28s 配平=%s(%.0f) %.0fs" % (
                layout, n_phi, n_psi, n_rows, info["digest"]["payload"], x[0], "可行" if ok else "不可行:" + ",".join(viol),
                x[design.INDEX["tcoast"]], row["active"], row["trim_names"], info["trim_cond"], secs), flush=True)
        finally:
            ev.close()
        rows.append({k: str(v) for k, v in row.items()})
        with open(out, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS)
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k, "") for k in FIELDS})


if __name__ == "__main__":
    main()
