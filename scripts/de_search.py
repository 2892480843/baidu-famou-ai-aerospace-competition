"""差分进化交叉验证: 在 "内层配平 + 罚函数" 的适应度上做无梯度全局搜索.

用途: 检查两层 SLSQP 得到的解是不是更好的弹道族. 适应度 = -载荷 + 终端配平残差罚 + 过程约束越界罚,
所以种群可以穿过不可行区. 随机种子固定 (42), 结果可复现.

用法: python scripts/de_search.py <数据包目录> <起点 json> <tb1 数值|free> <输出 json> [种群] [代数]
"""
import pathlib
import sys
import time

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.optimize import differential_evolution

from src import design, evaluate, optimize


def main():
    pack, start, tb1, out = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
    pop = int(sys.argv[5]) if len(sys.argv) > 5 else 40
    gens = int(sys.argv[6]) if len(sys.argv) > 6 else 60
    x_seed, _ = evaluate.load_design(start)
    fixed = () if tb1 == "free" else ("tb1",)
    if fixed:
        x_seed = x_seed.copy()
        x_seed[design.INDEX["tb1"]] = float(tb1)
    ev = evaluate.Evaluator(pack, layout=design.LAYOUT["name"])
    try:
        trim_names, cond = optimize.choose_trim(ev, x_seed, fixed)
        prob = optimize.Problem(ev, fixed=fixed, tight=evaluate.TIGHT)
        outer = np.array([k for k in np.where(prob.free)[0] if design.NAMES[k] not in trim_names])
        scale = prob.scale[outer]
        lo = np.array([design.SPEC[i][1] for i in outer]) / scale
        hi = np.array([design.SPEC[i][2] for i in outer]) / scale
        z_seed = x_seed[outer] / scale
        n_eval = [0]

        def fitness(z):
            """外层变量 (归一化) -> 适应度: 载荷越大越好, 配平不到位或过程约束越界则加罚."""
            n_eval[0] += 1
            x = x_seed.copy()
            x[outer] = z * scale
            x, res, _ = optimize.trim(ev, x, names=trim_names, dt=0.5, dt_coast=5.0, tol=1e-4, max_iter=6)
            d = ev.run([x], dt=0.5, dt_coast=5.0)[0]
            if not d.get("ok"):
                return 50.0
            g = prob.margins(d["segs"], x, d["tl"])
            return -d["payload"] / 1000.0 + 100.0 * max(0.0, res - 1e-3) + 10.0 * float(np.sum(np.maximum(0.0, -g)))

        rng = np.random.default_rng(42)
        init = [z_seed]
        for k in range(pop - 1):                       # 一半在起点附近, 三成中等范围, 两成全域
            sigma = 0.2 if k % 2 == 1 else (0.8 if k % 10 < 6 else None)
            init.append(z_seed + rng.normal(0.0, sigma, len(z_seed)) if sigma else rng.uniform(lo, hi))
        init = np.clip(np.array(init), lo, hi)
        f0 = fitness(z_seed)
        print("起点适应度 %.4f (载荷 %.3f); 外层变量 %d 个; 配平分量 %s (条件数 %.1f)" % (
            f0, x_seed[0], len(outer), "+".join(trim_names), cond), flush=True)
        t0 = time.perf_counter()
        r = differential_evolution(fitness, list(zip(lo, hi)), init=init, maxiter=gens, mutation=(0.5, 1.0),
                                   recombination=0.7, tol=0.0, seed=42, polish=False)
        x = x_seed.copy()
        x[outer] = r.x * scale
        x, _, _ = optimize.trim(ev, x, names=trim_names, dt=0.1, dt_coast=0.1, tol=1e-4)
        d = ev.run([x], dt=0.1, dt_coast=0.1)[0]
        ok, dev, viol = evaluate.check(d)
        secs = time.perf_counter() - t0
        m = d.get("met", {})
        print("差分进化: 种群 %d, %d 代, %d 次评估, %.0fs; 最优适应度 %.4f (起点 %.4f)" % (pop, r.nit, n_eval[0], secs, r.fun, f0))
        print("最优个体 (细步长): 载荷 %.3f 可行=%s%s 滑行=%.2f t_f=%.2f" % (
            x[0], ok, "" if ok else " 越界:" + ",".join(viol), x[design.INDEX["tcoast"]],
            d["tl"]["tf"] if d.get("ok") else float("nan")))
        if d.get("ok"):
            print("   峰值 q=%.3f alp=%.3f alp_tr=%.3f nx1=%.4f nx2=%.3f" % (
                m["qmax"] / 1e3, m["alp_max"], m["alp_tr"], m["nx1"], m["nx2"]))
        evaluate.save_design(out, x, dict(de=dict(pop=pop, gens=r.nit, n_eval=n_eval[0], seconds=secs, fun=r.fun,
                                                    seed_payload=float(x_seed[0]), trim_names=list(trim_names), feasible=ok),
                                           fine=d))
    finally:
        ev.close()


if __name__ == "__main__":
    main()
