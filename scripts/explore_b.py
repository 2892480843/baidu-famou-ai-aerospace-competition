"""探索 b: tb1 延续扫描 (滑行时长自由), 每点 SLSQP. 用法: python scripts/explore_b.py <数据包目录> <起点 json> [tb1 列表]"""
import sys, time, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize


def main():
    ev = evaluate.Evaluator(sys.argv[1])
    try:
        x, _ = evaluate.load_design(sys.argv[2])
        tb1_list = [float(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [166.19, 180, 188, 192, 194, 195, 196, 196.5, 197, 197.5]
        out = []
        for tb1 in tb1_list:
            x = x.copy(); x[design.INDEX["tb1"]] = tb1
            prob = optimize.Problem(ev, fixed=("tb1",))
            t0 = time.perf_counter()
            x, info = optimize.solve_slsqp(prob, x, maxiter=250, ftol=1e-12)
            d = ev.run([x], dt=0.5)[0]
            ok, dev, viol = evaluate.check(d)
            m = d.get("met", {})
            active = [k for k in ("qmax", "alp_max", "alp_tr", "nx1", "nx2", "nymax", "alp_rate") if m and m[k] > 0.995 * evaluate.TIGHT[dict(
                qmax="q", alp_max="alp", alp_tr="alp_tr", nx1="nx1", nx2="nx2", nymax="ny", alp_rate="rate")[k]]]
            print("tb1=%7.2f 载荷=%9.3f 可行=%s t_f=%8.2f 滑行=%8.2f  活跃=%s  nit=%d %.0fs %s" % (
                tb1, x[0], ok, d["tl"]["tf"], x[3], active, info["nit"], time.perf_counter() - t0, info["message"][:40]), flush=True)
            if not ok:
                print("      越界:", viol, " 终端:", {k: round(v, 4) for k, v in dev.items()}, " 峰值:", {k: round(m.get(k, 0), 4) for k in ("qmax", "alp_max", "alp_tr", "nx1", "nx2", "alp_rate")})
            out.append(dict(tb1=tb1, x=x.tolist(), digest=d, info={k: v for k, v in info.items() if k != "hist"}))
            evaluate.save_design("results/explore/b_tb1_%.2f.json" % tb1, x, dict(info={k: v for k, v in info.items() if k != "hist"}, digest=d))
        json.dump(out, open("results/explore/b_scan.json", "w"), ensure_ascii=False)
    finally:
        ev.close()


if __name__ == "__main__":
    main()
