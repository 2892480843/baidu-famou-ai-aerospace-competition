"""探索 c: 以 recon 的高抛族摸底解为起点 (投影到较丰富的布局), 检验两层求解器的收敛.
用法: python scripts/explore_c.py <数据包目录> [recon 解 npy] [布局] [free|tb1 数值]"""
import sys, time, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from src import design, evaluate, optimize

T_IGN = 168.74


def start_from_recon(path, layout, eta_min=0.6913):
    """recon 摸底解 (11 个固定时刻的俯仰节点, 闭环节流) -> 指定布局的设计向量 (开环节流斜坡)."""
    xr = np.load(path)
    mpl, az, tb1, tc = xr[:4]
    tb2 = 199.365 - tb1
    s1, e1 = T_IGN, T_IGN + tb1
    tn = [0, 10, 30, 60, 110, T_IGN, e1, e1 + 0.5 * tc, e1 + tc, e1 + tc + 0.5 * tb2, e1 + tc + tb2]
    ph = [90.0] + list(xr[4:])
    design.use_layout(layout)
    x = np.zeros(design.N)
    base = dict(mpl=mpl, az=az, tb1=tb1, tcoast=tc, t1=10.0, dt2=20.0, dt3=30.0, dt4=50.0, ta=125.0, eb=eta_min)
    for k, v in base.items():
        if k in design.INDEX:
            x[design.INDEX[k]] = v
    lay = design.LAYOUT
    tl = dict(meco=158.7, sep=162.7, ign=168.74, seco1=e1, restart=e1 + tc, tf=e1 + tc + tb2)
    return design.fit_values(x, tl, lambda t: float(np.interp(t, tn, ph)))


def main():
    x0 = start_from_recon(sys.argv[2], sys.argv[3])
    fixed = () if sys.argv[4] == "free" else ("tb1",)
    if sys.argv[4] != "free":
        x0[design.INDEX["tb1"]] = float(sys.argv[4])
    ev = evaluate.Evaluator(sys.argv[1], layout=sys.argv[3])     # 评估器须与设计布局一致
    try:
        d0 = ev.run([x0], dt=0.5)[0]
        optimize.describe(x0, d0, "起点 %s" % sys.argv[3])
        t0 = time.perf_counter()
        x, info = optimize.solve(ev, x0, fixed=fixed, verbose=True, label="%s" % sys.argv[3])
        optimize.describe(x, info["digest"], "求解 %s (%s) %.0fs" % (sys.argv[3], sys.argv[4], time.perf_counter() - t0))
        for st in info["stages"]:
            print("   限值x%.2f 载荷=%.3f nit=%d %.1fs 终点配平残差 %.1e 最小裕度 %+.4f %s" % (
                st["factor"], st["payload"], st["nit"], st["seconds"], st["trim_res"], st["min_ineq"], st["message"][:40]))
        evaluate.save_design("results/explore/c_%s_%s.json" % (sys.argv[3], sys.argv[4]), x, dict(info=info))
        print("设计:", {n: round(float(x[i]), 4) for n, i in design.INDEX.items()})
    finally:
        ev.close()


if __name__ == "__main__":
    main()
