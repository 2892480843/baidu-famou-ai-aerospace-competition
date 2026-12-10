"""单元测试 (自写断言脚本, 不依赖 pytest). 用法: python tests/test_units.py <数据包目录>

通过线 (赛题一决赛执行方案 阶段 A):
  大气 6 个校核点偏差 < 1%; 86 km 处及以上 rho = 0、Ma 记 0、压强有限;
  气动表格点回读误差 < 1e-12, 钳位正确; 轨道根数正反算误差 < 1 m; 质量收支闭合 < 0.1 kg.
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src import aero, columns, geometry as geo, params, program, simulate  # noqa: E402
from src.atmosphere import H_CUT, LAYERS  # noqa: E402

CHECKS = []          # (名称, 是否通过, 实测值文本)


def check(name, cond, detail=""):
    CHECKS.append((name, bool(cond), detail))


def test_atmosphere(atm):
    pts = [(0, 1.225), (11000, 0.3639), (20000, 0.0880), (32000, 0.01323), (47000, 1.428e-3), (71000, 6.42e-5)]
    devs = [abs(atm.at(h)[0] / ref - 1.0) for h, ref in pts]
    check("大气: 6 个校核点偏差 < 1%", max(devs) < 0.01, "最大偏差 %.3f%%" % (100 * max(devs)))
    rho, sound, p = atm.at(H_CUT)
    ok = rho == 0.0 and sound == 0.0 and math.isfinite(p) and p > 0.0
    for h in (86000.0, 90000.0, 200000.0, 700000.0):
        r1, s1, p1 = atm.at(h)
        ok &= r1 == 0.0 and s1 == 0.0 and math.isfinite(p1)
    check("大气: 86 km 及以上 rho=0、声速记 0、压强有限", ok, "p(86 km)=%.4f Pa, p(700 km)=%.3e Pa" % (p, atm.at(7e5)[2]))
    below = atm.at(H_CUT - 1e-6)
    check("大气: 压强在 86 km 截断处连续", abs(below[2] - p) < 1e-9 * p, "|dp|/p = %.1e" % (abs(below[2] - p) / p))
    jumps = max(abs(atm.at(h - 1e-6)[2] - atm.at(h)[2]) / atm.at(h)[2] for h, _, _ in LAYERS[1:])
    check("大气: 各层边界处压强连续", jumps < 1e-9, "最大相对跳变 %.1e" % jumps)
    check("大气: 海平面压强 = p0", abs(atm.at(0.0)[2] - atm.p0) < 1e-9 * atm.p0, "p(0)=%.6f Pa" % atm.at(0.0)[2])
    hs = np.linspace(-500.0, 7e5, 2001)
    rho_v, sound_v, p_v = atm.state(hs)
    ref = np.array([atm.at(float(h)) for h in hs])
    err = max(np.max(np.abs(rho_v - ref[:, 0]) / 1.225), np.max(np.abs(sound_v - ref[:, 1]) / 340.3),
              np.max(np.abs(p_v - ref[:, 2]) / atm.p0))
    check("大气: 向量化与标量实现一致", err < 1e-13, "最大相对差 %.1e" % err)


def test_aero(tab):
    err = 0.0
    for i, m in enumerate(tab.ma):
        for j, a in enumerate(tab.al):
            cx, cy = tab(m, a)
            err = max(err, abs(cx - tab.cx[i][j]), abs(cy - tab.cy[i][j]))
    check("气动: 格点回读误差 < 1e-12", err < 1e-12, "最大 %.1e" % err)
    top = tab(tab.ma[-1], tab.al[-1])
    clamp_m = tab(15.0, 0.0)
    clamp_a = tab(5.0, 20.0)
    clamp_lo = tab(0.05, 0.0)
    check("气动: Ma=15 钳位到 Ma=10", clamp_m == tab(10.0, 0.0) and top == tab(15.0, 12.0), "cx=%.5f" % clamp_m[0])
    check("气动: alpha=20 钳位到 12 度 (负攻角取绝对值)", clamp_a == tab(5.0, 12.0) and tab(5.0, -20.0) == clamp_a,
          "cx=%.5f cy=%.5f" % clamp_a)
    check("气动: Ma=0.05 钳位到 0.3", clamp_lo == tab(0.3, 0.0), "cx=%.5f" % clamp_lo[0])
    mid = tab(0.5 * (tab.ma[3] + tab.ma[4]), 0.5 * (tab.al[2] + tab.al[3]))
    avg = 0.25 * (tab(tab.ma[3], tab.al[2])[0] + tab(tab.ma[4], tab.al[2])[0] + tab(tab.ma[3], tab.al[3])[0] + tab(tab.ma[4], tab.al[3])[0])
    check("气动: 双线性插值在格点中心等于四点平均", abs(mid[0] - avg) < 1e-12, "|d| = %.1e" % abs(mid[0] - avg))
    rng = np.random.default_rng(42)
    ma, al = rng.uniform(0.0, 15.0, 500), rng.uniform(-25.0, 25.0, 500)
    cx_v, cy_v = tab.eval(ma, al)
    cx_s = np.array([tab(float(m), float(a))[0] for m, a in zip(ma, al)])
    check("气动: 向量化与标量实现一致", np.max(np.abs(cx_v - cx_s)) < 1e-12, "最大 %.1e" % np.max(np.abs(cx_v - cx_s)))


def test_geometry(R, dp):
    rng = np.random.default_rng(42)
    worst_r = worst_v = 0.0
    for _ in range(200):
        r = rng.normal(size=3)
        r *= rng.uniform(6.5e6, 7.5e6) / np.linalg.norm(r)
        v = rng.normal(size=3)
        v *= math.sqrt(R.mu / np.linalg.norm(r)) * rng.uniform(0.9, 1.1) / np.linalg.norm(v)
        el = geo.orbit_elements(r, v, R.mu, R.re)
        r2, v2 = geo.state_from_elements(el, R.mu)
        worst_r = max(worst_r, np.linalg.norm(r2 - r))
        worst_v = max(worst_v, np.linalg.norm(v2 - v))
    check("轨道根数: 正反算位置误差 < 1 m", worst_r < 1.0, "最大 %.2e m" % worst_r)
    check("轨道根数: 正反算速度误差 < 1e-6 m/s", worst_v < 1e-6, "最大 %.2e m/s" % worst_v)
    circ = dict(a=R.re + 500e3, e=0.0, inc=55.0, raan=90.0, argp=0.0, ta=123.0)
    r2, v2 = geo.state_from_elements(circ, R.mu)
    check("轨道根数: 500 km 圆轨道速度 = V_circ", abs(np.linalg.norm(v2) - R.v_circ) < 0.05,
          "|dv| = %.4f m/s" % abs(np.linalg.norm(v2) - R.v_circ))
    rows = list(csv.DictReader(open(dp.ref_trajectory, encoding="utf-8")))
    last = rows[-1]
    r = np.array([float(last[k]) for k in ("XI[m]", "YI[m]", "ZI[m]")])
    v = np.array([float(last[k]) for k in ("VXI[m/s]", "VYI[m/s]", "VZI[m/s]")])
    el = geo.orbit_elements(r, v, R.mu, R.re)
    ref = next(csv.DictReader(open(dp.ref_orbit, encoding="utf-8")))
    mine = [el["a"] / 1e3, el["e"], el["inc"], el["raan"], el["argp"], el["ta"], el["hp"] / 1e3, el["ha"] / 1e3, el["period"]]
    theirs = [float(ref[k]) for k in ("a[km]", "e", "INC[deg]", "RAAN[deg]", "ARGP[deg]", "TA[deg]", "hp[km]", "ha[km]", "Period[s]")]
    worst = max(abs(a - b) for a, b in zip(mine, theirs))
    check("轨道根数: 由参考弹道末行复算 ref_orbit.csv", worst < 2e-3, "各列最大差 %.1e" % worst)
    rhat0, nhat0, ehat0 = geo.launch_frame(R.lat0, R.lon0)
    ea = geo.aim_vector(42.94, R.lat0, R.lon0)
    vertical = geo.thrust_direction(90.0, 0.0, rhat0 * R.re, ea)
    flat = geo.thrust_direction(0.0, 0.0, rhat0 * R.re, ea)
    check("推力方向: PHI=90 沿地心矢径, PHI=0 沿瞄准方向", np.allclose(vertical, rhat0, atol=1e-15) and np.allclose(flat, ea, atol=1e-8),
          "夹角 %.1e / %.1e rad" % (np.linalg.norm(vertical - rhat0), np.linalg.norm(flat - ea)))
    lon, lat = geo.subpoint(rhat0 * R.re, 0.0, R.omega)
    check("星下点: t=0 时经纬度等于发射点", abs(lon - R.lon0) < 1e-9 and abs(lat - R.lat0) < 1e-9, "%.4f, %.4f" % (lon, lat))
    v0 = np.cross([0.0, 0.0, R.omega], rhat0 * R.re)
    check("初始牵连速度: 大小 465.1*cos(B0) 且指向正东", abs(np.linalg.norm(v0) - R.omega * R.re * math.cos(math.radians(R.lat0))) < 1e-9
          and np.allclose(v0 / np.linalg.norm(v0), ehat0), "|v0| = %.3f m/s" % np.linalg.norm(v0))


def test_program():
    pw = program.Piecewise([0.0, 10.0, 20.0], [1.0, 0.5, 0.5])
    ok = (abs(pw.integral(0.0, 20.0) - 12.5) < 1e-12 and abs(pw.integral(5.0, 15.0) - 5.625) < 1e-12
          and abs(pw.solve(0.0, 10.0) - 15.0) < 1e-9 and abs(pw.solve(0.0, 40.0) - 75.0) < 1e-9)
    ok = ok and all(abs(pw.integral(0.0, pw.solve(0.0, x)) - x) < 1e-9 for x in (0.3, 7.5, 12.3, 33.0))
    check("分段线性: 积分与反解自洽 (含末节点后保持端值)", ok)
    check("分段线性: 端值非正且未达目标时无解", program.Piecewise([0.0, 1.0], [1.0, 0.0]).solve(0.0, 5.0) is None)
    n1 = program.count_nodes([0, 5, 10, 20, 30], [90, 90, 80, 70, 70])
    n2 = program.count_nodes([0, 1, 2, 3], [0.0, 0.0, 0.0, 0.0])
    n3 = program.count_nodes([0, 1, 2, 3, 4], [0.0, 0.0, 1.0, 2.0, 2.0])
    check("节点计数: 共线点与全零通道不计", (n1, n2, n3) == (5, 0, 4), "%d %d %d (期望 5 0 4)" % (n1, n2, n3))


def test_design(dp):
    """设计向量 <-> 飞行程序: 节点取值正确、投影工具能精确再现同节点的分段线性程序、程序表合成正确."""
    from src import design as D
    for layout in D.LAYOUTS:
        D.use_layout(layout)
        x = np.array([D.SCALE[i] * (0.3 + 0.05 * i) for i in range(D.N)])
        x = np.array([min(max(v, lo), hi) for v, (lo, hi) in zip(x, D.bounds())])
        x[D.INDEX["az"]] = 42.94
        prog = D.to_program(x)
        nodes = [(k, a, u) for k, a, u in D.node_list()[0] if k is not None]
        ok = len(nodes) == len(prog.phi) - 1
        for (k, a, u), (pa, pu, pv) in zip(nodes, prog.phi[1:]):
            if a[0] == "T":                              # 一级自由节点: 绝对时刻来自设计向量
                ok = ok and pa == "ABS" and abs(pu - D.node_time(a, u, None, x)) < 1e-12
            else:
                ok = ok and pa == a and pu == u
            ok = ok and abs(pv - x[D.INDEX[k]]) < 1e-12
        check("设计 %s: 设计向量 -> 节点表 取值正确" % layout, ok)
    D.use_layout("P9Y3")
    x = np.zeros(D.N)
    for k, v in dict(mpl=8700.0, az=42.94, tb1=170.0, tcoast=360.0, t1=13.0, dt2=22.0, dt3=33.0, p1=82.0, p2=78.0, p3=43.0,
                     p4=25.0, p_ign=26.0, p_end1=17.0, p_r=1.0, p_f=-2.0, ta=128.0, eb=0.69).items():
        x[D.INDEX[k]] = v
    tl = dict(meco=159.5, sep=163.5, ign=169.5, seco1=339.5, restart=699.5, tf=732.0)
    target = D.to_program(x).phi
    tab = D.Piecewise([D.node_time(a, u, tl, x) for a, u, _ in target], [v for _, _, v in target])
    x2 = D.fit_values(np.zeros(D.N) + x, tl, tab)        # 目标本身就是同节点的分段线性函数 -> 应精确再现
    err = max(abs(x2[D.INDEX[k]] - x[D.INDEX[k]]) for k in ("p1", "p2", "p3", "p4", "p_ign", "p_end1", "p_r", "p_f"))
    check("设计: 加权最小二乘投影对同节点的分段线性程序精确再现", err < 1e-9, "最大偏差 %.1e" % err)
    # 带偏航的布局: 偏航节点与俯仰节点同序 (分量名, 锚点, 参数); 给出偏航目标时投影同样精确再现
    for layout in ("P9Y3", "P10Y2", "P8Y2", "P13Y3T"):
        D.use_layout(layout)
        xs = np.zeros(D.N)
        for k, v in dict(mpl=8700.0, tb1=170.0, tcoast=360.0, p4=25.0, p_ign=26.0, p_end1=17.0, p_r=1.0, p_f=-2.0).items():
            xs[D.INDEX[k]] = v
        ys = D.node_list()[1]
        vals = dict(y_e1=1.5, y_r=-3.0, y_f=2.0)                                       # 偏航目标: 恰由本布局的偏航节点给出 (首节点之前恒定)
        tabp = D.Piecewise([D.node_time(a, u, tl, xs) for k, a, u in ys], [vals[k] for k, a, u in ys])
        x3 = D.fit_values(xs, tl, tab, tabp)
        e_y = max(abs(x3[D.INDEX[k]] - tabp(D.node_time(a, u, tl, x3))) for k, a, u in ys)
        ok = all(k in D.INDEX and a in ("B1", "R", "B2") for k, a, u in ys)
        check("设计 %s: 偏航节点定义与投影正确" % layout, ok and e_y < 1e-9, "最大偏差 %.1e" % e_y)
    D.use_layout("P10Y2")
    xs = np.zeros(D.N)
    xs[D.INDEX["y_e1"]], xs[D.INDEX["y_r"]], xs[D.INDEX["p_r"]] = 1.5, -3.0, 0.5
    fl = D.flip_yaw(xs)
    check("设计: 参考系翻转处理只给二次点火起的偏航节点加 180 度, 其余分量不动",
          fl[D.INDEX["y_r"]] == 177.0 and fl[D.INDEX["y_e1"]] == 1.5 and fl[D.INDEX["p_r"]] == 0.5 and xs[D.INDEX["y_r"]] == -3.0,
          "y_r=%.3f y_e1=%.3f" % (fl[D.INDEX["y_r"]], fl[D.INDEX["y_e1"]]))
    D.use_layout("P10Y0")


def test_counts(sim, dp):
    """节点数: 主布局 P10Y0 的程序表行数与两通道折点合计都不超过 12; 带偏航的备选布局只满足行数读法."""
    import verify
    from src import design as D, seed
    for layout, yaws, want in (("P10Y0", (), (12, 10, 0)), ("P8Y2", (1.5, -3.0), (10, 8, 4)), ("P10Y2", (1.5, -3.0), (12, 10, 4))):
        x, _ = seed.from_baseline(dp, layout)
        for k, v in zip(("y_e1", "y_r"), yaws):
            x[D.INDEX[k]] = v
        res = sim.fly(D.to_program(x), float(x[0]), float(x[1]), dt=0.5)
        rows = D.program_table(res)
        t = [r[0] for r in rows]
        n_phi = verify.effective_nodes(t, [round(r[1], 6) for r in rows])
        n_psi = verify.effective_nodes(t, [round(r[2], 6) for r in rows])
        got = (len(rows), n_phi, n_psi)
        check("节点数 %s: 程序表 %d 行, 俯仰折点 %d + 偏航折点 %d = %d (行数读法 %s, 折点读法 %s)" % (
            layout, len(rows), n_phi, n_psi, n_phi + n_psi, "满足" if len(rows) <= 12 else "不满足",
            "满足" if n_phi + n_psi <= 12 else "不满足"), got == want, "实测 %s" % (got,))


def test_optimize(sim, dp):
    """优化器 (串行评估, 较慢, --slow 时运行): 从基准初值出发能求到可行解; 整批配平、差分进化、容差盒判定可用且可复现."""
    from src import design as D, evaluate, optimize, seed
    from src.analysis import SerialEval
    ev = SerialEval(sim)
    x0, _ = seed.from_baseline(dp, "P8Y2")
    x, info = optimize.solve(ev, x0, fixed=("tb1",), maxiter=60)
    x, d = optimize.polish(ev, x, info["trim_names"], dt=0.1)
    ok, dev, viol = evaluate.check(d)
    check("优化: 从基准初值出发 (tb1 = 166.19 s) 求到可行解, 载荷 > 8700 kg", ok and x[0] > 8700.0,
          "载荷 %.3f kg, 可行 %s%s" % (x[0], ok, "" if ok else " " + ",".join(viol)))
    corner = dict(d, endpoint=[490.1e3, 7563.1, 0.0, 55.0])
    check("容差盒: 终端落在规则容差角点内侧 (490.1 km / 7563.1 m/s) 时按容差盒判可行、按名义入轨判不可行; 出界判不可行",
          evaluate.check_box(corner)[0] and not evaluate.check(corner)[0]
          and not evaluate.check_box(dict(d, endpoint=[489e3, 7563.1, 0.0, 55.0]))[0]
          and not evaluate.check_box(dict(d, endpoint=[500e3, 7612.6, 0.6, 55.0]))[0])
    rng = np.random.default_rng(0)
    X = np.array([x + rng.normal(0.0, 1.0, D.N) * D.SCALE * 0.002 for _ in range(6)])
    Xb, res = optimize.batch_trim(ev, X, info["trim_names"])
    check("优化: 整批配平把 6 个邻点的终端残差压到 1e-3 以内", float(np.max(res)) < 1e-3, "最大残差 %.1e" % np.max(res))
    a = optimize.differential_evolution(ev, x, pop=6, gens=1, trim_names=info["trim_names"])
    b = optimize.differential_evolution(ev, x, pop=6, gens=1, trim_names=info["trim_names"])
    check("优化: 差分进化固定种子两次结果逐位一致", a["hist"] == b["hist"] and a["payload_fine"] == b["payload_fine"]
          and a["vector"] == b["vector"])
    check("优化: 差分进化的最优个体可行且不劣于起点", a["feasible"] and a["payload_fine"] >= x[0] - 1e-6,
          "载荷 %.3f 对起点 %.3f" % (a["payload_fine"], x[0]))
    bad = x.copy()
    bad[D.INDEX["tb1"]], bad[D.INDEX["tcoast"]] = 40.0, 3000.0
    _, ib = optimize.solve(ev, bad, fixed=("tb1",), maxiter=60)
    check("优化: 起点配平失败时直接返回, 不做外层优化", bool(ib.get("failed_start")) and not ib["stages"])


def test_stages():
    """限值收紧序列: 从起点的越界幅度出发逐级收到 1.0, 必须递减且末级为 1.0."""
    from src import evaluate, optimize
    for over in (0.9, 1.02, 1.2, 1.5, 2.5):
        d = dict(ok=True, met={k: over * evaluate.TIGHT[lim] for k, lim in evaluate.INK.items()})
        f = optimize.stage_factors(d)
        check("收紧序列: 起点越界 %.2f 倍 -> %s" % (over, [round(v, 3) for v in f]),
              f[-1] == 1.0 and all(a > b for a, b in zip(f, f[1:])) and len(f) <= optimize.MAX_TIGHTEN_STEPS
              and (len(f) == 1 if over <= 1.06 else f[0] >= over))      # 只有百分之几的越界: 直接在内缩限值上求解


def test_package():
    """打包: 换队号重跑时, 提交目录里上一轮七项齐全的旧队号文件被清掉; 七项不全的另一套与别的文件不动."""
    import tempfile
    from src import run
    keep = [pat % "ABCD" for pat in run.DELIVERY_FILES[:3]] + ["提交前检查清单.md", "report_draft.pdf"]
    with tempfile.TemporaryDirectory() as tmp:
        sub = Path(tmp)
        for n in [pat % "XXXX" for pat in run.DELIVERY_FILES] + keep:
            (sub / n).write_text("x", encoding="utf-8")
        removed = run.clear_stale(sub, "1234")
        left = sorted(p.name for p in sub.iterdir())
    check("打包: 旧队号且七项齐全的一套被清掉, 七项不全的另一套与别的文件不动", removed == 1 and left == sorted(keep),
          "删掉 %d 套; 剩下 %s" % (removed, left))


def test_id():
    """队号是交付文件名的后缀: 带路径分隔符、空格、中文或超长的队号在流程开始前就被拦下并说明原因 (不留到写文件时才抛异常)."""
    from src import run
    bad = ["a/b", "a\\b", "", "我队", "team 01", ".", "..", "x" * 33]
    check("队号: 非法的队号 (路径分隔符、空、中文、空格、超长) 都给出提示", all(run.id_error(x) for x in bad),
          [x for x in bad if not run.id_error(x)])
    check("队号: 合法的队号通过", not any(run.id_error(x) for x in ("XXXX", "12345", "Team_1-a", "x" * 32)), "")


def test_table_widths():
    """表格列宽自适应 (单元不折行): 某列最宽的文字放不下时从有余量的列里匀宽度, 总宽不变; 都放得下时列宽不变."""
    import tempfile
    from src import report
    d = report.Doc(Path(tempfile.mkdtemp()) / "t.pdf")
    header, rows = ["情形", "载荷 (kg)", "备注"], [["95% 不越界（按选定方案的风致增量定裕度）", "9885.2", "可行"], ["90% 不越界", "9901.8", "可行"]]
    w = d._fit_widths(header, rows, [0.27, 0.4, 0.33], 7.5)

    def fits(cells, bold):
        return all(sum(d._width(report.Token(t.text, bold, t.math), 7.5) for t in report.tokenize(c)) <= wi * report.W_TEXT * 0.9 + 1e-9 for c, wi in zip(cells, w))
    check("列宽自适应: 放不下文字的列变宽, 其余列让出宽度, 总宽不变, 每格都放得下",
          abs(sum(w) - 1.0) < 1e-9 and w[0] > 0.27 and w[1] < 0.4 and fits(header, True) and all(fits(r, False) for r in rows),
          "列宽 %s" % [round(x, 4) for x in w])
    same = d._fit_widths(["a", "b"], [["1", "2"]], [0.5, 0.5], 8.0)
    check("列宽自适应: 都放得下时列宽不变", same == [0.5, 0.5], str(same))
    report.plt.close("all")


def test_compare_timing():
    """现算结果与存档的逐位比较不看耗时: 任何一层里的 seconds 都不算 (灵敏度每个情形的每一级各有一个 seconds, 漏掉一层就会把一致判成不一致)."""
    from src import stages
    a = dict(x=1.0, seconds=1.23, rows=[dict(seconds=0.5, stages=[dict(seconds=0.1, nit=11), dict(nit=12, seconds=0.2)])])
    b = dict(x=1.0, seconds=9.99, rows=[dict(seconds=0.7, stages=[dict(seconds=0.9, nit=11), dict(nit=12, seconds=0.3)])])
    same = lambda u, v: stages._strip(stages._no_timing(u), ()) == stages._strip(stages._no_timing(v), ())   # noqa: E731
    c = dict(b, rows=[dict(b["rows"][0], stages=[dict(seconds=0.9, nit=13), dict(nit=12, seconds=0.3)])])
    check("逐位比较: 各层里的耗时不同不算不一致", same(a, b), "")
    check("逐位比较: 耗时以外的数不同就算不一致", not same(a, c), "")


def test_clear_figures():
    """出图前清掉图目录里上一轮留下的 PNG (图名改了之后旧图不能混进图表包); 别的文件不动."""
    import tempfile
    from src import stages
    with tempfile.TemporaryDirectory() as tmp:
        for rel in ("figs/report/fig_old.png", "figs/report/keep.txt", "figs/candidates/old.png"):
            p = Path(tmp) / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b"x")
        n = stages.clear_figures(tmp)
        left = sorted(str(q.relative_to(tmp)) for d in ("report", "candidates") for q in (Path(tmp) / "figs" / d).iterdir())
    check("出图前清掉旧图: 两个图目录里的 PNG 都删掉, 别的文件不动", n == 2 and left == ["figs/report/keep.txt"], "删掉 %d 个; 剩下 %s" % (n, left))


def test_reproducibility():
    """可复现性比对: 候选与差分进化结果逐位比较 (计时字段不计); 只在一侧有的附加结果记为 unpaired, 不算不一致."""
    import tempfile
    from src import stages
    cand = dict(vector=dict(mpl=1.0, az=2.0), payload_fine=1.0)
    de = dict(pop=30, gens=40, hist=[[1, 2.0]])
    with tempfile.TemporaryDirectory() as tmp:
        ra, rb = Path(tmp) / "a", Path(tmp) / "b"
        for r, seconds in ((ra, 1.0), (rb, 9.0)):                # 两次运行的耗时不同, 不应算差异
            stages.dump(dict(cand), r / "candidates" / "tb1_1.json")
            stages.dump(dict(de, seconds=seconds), r / "de_check.json")
        stages.dump(dict(payload=1.0), rb / "tolerance_corners.json")               # 只在一侧有的附加结果
        out = stages.reproducibility(ra / "candidates", rb / "candidates", Path(tmp) / "out.json", "测试", "two_runs")
        stages.dump(dict(cand, payload_fine=2.0), rb / "candidates" / "tb1_1.json")  # 改掉一个候选的载荷
        out2 = stages.reproducibility(ra / "candidates", rb / "candidates", Path(tmp) / "out2.json", "测试", "two_runs")
    check("可复现性比对: 计时字段不计, 只在一侧有的附加结果记为 unpaired, 候选载荷不同算不一致",
          out["items"] == 2 and out["mismatch"] == 0 and out["unpaired"] == ["tolerance_corners"]
          and out2["mismatch"] == 1 and out2["differing"] == ["tb1_1"],
          str((out["items"], out["mismatch"], out["unpaired"], out2["differing"])))


def test_simulator(sim, dp):
    nodes = tuple(("ABS", float(r["T[s]"]), float(r["PHI[deg]"])) for r in csv.DictReader(open(dp.baseline_program, encoding="utf-8")))
    prog = simulate.Program(phi=nodes, tb1=166.19, tcoast=352.13)
    out = {}
    for dt in (0.05, 0.1, 0.25, 0.5, 1.0):
        out[dt] = sim.fly(prog, 8214.70, 42.94, dt=dt, s1_glimit=4.0)
    fine, coarse = out[0.1].endpoint(), out[0.5].endpoint()
    check("积分: 步长 0.5 s 与 0.1 s 的终端差 < 1 m / 0.01 m/s",
          abs(coarse[0] - fine[0]) < 1.0 and abs(coarse[1] - fine[1]) < 0.01,
          "dh = %.3f m, dV = %.5f m/s, dgam = %.5f deg" % (coarse[0] - fine[0], coarse[1] - fine[1], coarse[2] - fine[2]))
    check("积分: 步长 0.25 s 与 0.1 s 的终端差 < 0.5 m / 0.005 m/s",
          abs(out[0.25].endpoint()[0] - fine[0]) < 0.5 and abs(out[0.25].endpoint()[1] - fine[1]) < 0.005)
    dq = max(abs(out[k].met["qmax"] - out[0.05].met["qmax"]) for k in (0.1, 0.25, 0.5)) / 1e3
    da = max(abs(out[k].met["alp_tr"] - out[0.05].met["alp_tr"]) for k in (0.1, 0.25, 0.5))
    check("峰值估计: 动压峰值在步长 0.05~0.5 s 间一致 (< 0.01 kPa)", dq < 0.01, "最大差 %.4f kPa" % dq)
    check("峰值估计: 跨声速攻角峰值在步长 0.05~0.5 s 间一致 (< 0.005 度)", da < 0.005, "最大差 %.5f 度" % da)
    check("质量: 收支闭合误差 < 0.1 kg", all(abs(r.met["mass_err"]) < 0.1 for r in out.values()),
          "max |dm| = %.2e kg" % max(abs(r.met["mass_err"]) for r in out.values()))
    # 开环模式: 节点全部作为断点, 质量被 RK4 精确积分, t_meco/t_f 由闭式反解
    thr1 = (("ABS", 0.0, 1.0), ("ABS", 128.0, 1.0), ("ABS", 158.0, 0.6941))
    prog2 = simulate.Program(phi=nodes, tb1=166.19, tcoast=352.13, thr1=thr1)
    r2 = sim.fly(prog2, 8214.70, 42.94, dt=0.5)
    m_at_meco = next(e["y"][6] for e in r2.events if e["name"] == simulate.EV_MECO)
    dm = abs(m_at_meco - (sim.R.s1_dry + sim.R.s2_mass + sim.R.fairing_mass + 8214.70))
    check("开环: 一级燃尽时刻由闭式质量反解, 与 RK4 积分质量一致 (< 1e-6 kg)", dm < 1e-6, "|dm| = %.2e kg" % dm)
    check("开环: 质量收支闭合误差 < 1e-6 kg", abs(r2.met["mass_err"]) < 1e-6, "|dm| = %.2e kg" % r2.met["mass_err"])
    # 积分器逐步 aux 与向量化列对拍
    res = sim.fly(prog, 8214.70, 42.94, dt=0.1, record=0.5, s1_glimit=4.0)
    a = res.aux
    tab = columns.trajectory_columns(sim, 42.94, res.t, res.y[:, :3], res.y[:, 3:6], res.y[:, 6], res.eng,
                                     a[:, simulate.A_ETA], a[:, simulate.A_PHI], a[:, simulate.A_PSI])
    pairs = [("ALP[deg]", simulate.A_ALP, 1.0, 1e-6), ("BET[deg]", simulate.A_BET, 1.0, 1e-6), ("Ma", simulate.A_MA, 1.0, 1e-6),
             ("Q[kPa]", simulate.A_Q, 1e-3, 1e-6), ("P[kN]", simulate.A_P, 1e-3, 1e-6), ("Drag[kN]", simulate.A_DRAG, 1e-3, 1e-6),
             ("NX[g]", simulate.A_NX, 1.0, 1e-6), ("NY[g]", simulate.A_NY, 1.0, 1e-9), ("NZ[g]", simulate.A_NZ, 1.0, 1e-9)]
    worst = max(np.max(np.abs(tab[k] - a[:, i] * s)) / tol for k, i, s, tol in pairs)
    check("导出列: 积分器逐步辅助量与向量化重算一致 (按各自容差)", worst < 1.0, "最大 (偏差/容差) = %.2f" % worst)
    names = [e["name"] for e in res.events]
    ts = [e["t"] for e in res.events]
    check("事件: 8 个事件齐全且按时刻非降", names[0] == simulate.EV_LIFTOFF and names[-1] == simulate.EV_TF and len(names) == 8
          and all(b >= a for a, b in zip(ts, ts[1:])), " ".join(names))


def test_wind(sim, dp, pkg):
    """风扰动 (拓展模块 2): 风场函数的有限性与方向; 无风回归 (带零风回调与不带回调逐位相同, 定稿设计的细步长积分与存档一致); 小样本打靶可复现."""
    import json
    from src import design as D, evaluate, stages, wind
    R = sim.R
    ok, top = True, True
    for k in range(8):
        p = wind.WindProfile.sample(np.random.default_rng([42, k]), R.re)
        for h in (0.0, 11e3, 20e3, 32e3, 47e3, 71e3, 86e3, 100e3):
            u, v, w = p.at(h)
            xyz = p(0.0, R.re + h, 0.0, 0.0)
            ok = ok and all(math.isfinite(z) for z in (u, v, w) + xyz)
            top = top and (u == v == w == 0.0 if h >= wind.H_CUT else True)
        ok = ok and all(math.isfinite(float(z)) for z in p.u) and all(math.isfinite(float(z)) for z in p.v) and all(math.isfinite(float(z)) for z in p.w)
    check("风场: 8 条抽样剖面在 0/11/20/32/47/71/86/100 km 处的分量与回调全部有限", ok)
    check("风场: 86 km 及以上风速为 0", top and wind.WindProfile.mean(R.re).at(wind.H_CUT) == (0.0, 0.0, 0.0))
    m = wind.WindProfile.mean(R.re)
    u, v, w = m.at(11e3)
    tab = {r[0]: r[1] for r in wind.MEAN_PROFILE}
    check("风场: 平均风剖面在 11 km 处等于申报的 %g m/s, 垂直分量为 0" % tab[11.0], abs(math.hypot(u, v) - tab[11.0]) < 1e-9 and w == 0.0,
          "%.4f m/s" % math.hypot(u, v))
    grid = wind.WindProfile.grid()
    east = wind.WindProfile(R.re, grid, np.ones_like(grid), np.zeros_like(grid), np.zeros_like(grid))
    r0 = geo.initial_state(R.lat0, R.lon0, R.re, R.omega)[0]
    wv = np.array(east(0.0, r0[0], r0[1], r0[2]))
    ehat0 = geo.launch_frame(R.lat0, R.lon0)[2]
    check("风场: 回调把东风分量放在当地正东方向 (在发射点即正东)", abs(float(np.dot(wv, ehat0)) - 1.0) < 1e-12 and abs(float(np.linalg.norm(wv)) - 1.0) < 1e-12,
          "点积 %.12f" % float(np.dot(wv, ehat0)))
    # 无风回归之一: 带零风回调与不带回调逐位相同 (闭环基准弹道, 含抛罩定位)
    nodes = tuple(("ABS", float(r["T[s]"]), float(r["PHI[deg]"])) for r in csv.DictReader(open(dp.baseline_program, encoding="utf-8")))
    prog = simulate.Program(phi=nodes, tb1=166.19, tcoast=352.13)
    a = sim.fly(prog, 8214.70, 42.94, dt=0.5, record=0.5, s1_glimit=4.0)
    b = sim.fly(prog, 8214.70, 42.94, dt=0.5, record=0.5, s1_glimit=4.0, wind=lambda t, x, y, z: (0.0, 0.0, 0.0))
    check("积分: 带零风回调与不带风回调的结果逐位相同 (轨迹、辅助量、峰值)", np.array_equal(a.y, b.y) and np.array_equal(a.aux, b.aux) and a.met == b.met)
    # 无风回归之二: 定稿设计按导出口径 (细步长) 积分, 载荷与存档一致
    root = Path(__file__).resolve().parents[1]
    x, fin = evaluate.load_design(root / "design" / "final.json")
    r = sim.fly(D.to_program(x), float(x[0]), float(x[1]), dt=0.1, dt_coast=0.1, record=0.5)
    check("回归: 定稿设计细步长积分的载荷与存档一致 (相对 1e-9)", r.ok and abs(r.payload() - fin["payload_fine"]) <= 1e-9 * fin["payload_fine"],
          "%.9f kg 对 %.9f kg" % (r.payload(), fin["payload_fine"]))
    rule = dict(stages.rule_limits(pkg), dh=10e3, dv=50.0, dgamma=0.5, dinc=0.5)
    one = json.dumps(wind.monte_carlo(sim, x, rule, n=4), sort_keys=True)
    two = json.dumps(wind.monte_carlo(sim, x, rule, n=4), sort_keys=True)
    check("打靶: 4 个样本的打靶两次结果逐位一致", one == two)
    D.use_layout("P10Y0")


def test_impact(sim, dp, pkg):
    """分离体落点 (拓展模块 4): 数值积分对开普勒解析解、步长收敛、阻力只会让落点更近、海陆判定、散布打靶可复现."""
    import json
    from src import design as D, evaluate, impact
    R = sim.R
    nodes = tuple(("ABS", float(r["T[s]"]), float(r["PHI[deg]"])) for r in csv.DictReader(open(dp.baseline_program, encoding="utf-8")))
    prog = simulate.Program(phi=nodes, tb1=166.19, tcoast=352.13)
    ev = next(e for e in sim.fly(prog, 8214.70, 42.94, dt=0.5, s1_glimit=4.0).events if e["name"] == "级间分离")
    state, mass = np.array(ev["y"][:6], float), float(R.s1_jettison)
    num = impact.describe(impact.Body(R, sim.atm, sim.aero, "vacuum", mass).fly(state), ev["t"], R)
    kep = impact.describe(impact.kepler_impact(state, R), ev["t"], R)
    check("落点: 无气动口径的数值积分与开普勒解析解一致 (< 10 m, < 0.01 s)", impact.separation(num, kep, R.re) < 10.0 and abs(num["t"] - kep["t"]) < 0.01,
          "%.1f m, %.5f s" % (impact.separation(num, kep, R.re), num["t"] - kep["t"]))
    rng, shift = {}, {}
    for mode in impact.MODES:
        body = impact.Body(R, sim.atm, sim.aero, mode, mass)
        info = impact.describe(body.fly(state), ev["t"], R)
        half = impact.describe(body.fly(state, (impact.DT_SPACE / 2, impact.DT_AIR / 2, impact.DT_LOW / 2)), ev["t"], R)
        rng[mode], shift[mode] = info["ground_km"], impact.separation(info, half, R.re)
    check("落点: 阻力只会让落点更近 (无气动 >= 零攻角 >= 攻角 12 度 >= 翻滚等效, 且带气动 < 无气动)",
          rng["vacuum"] >= rng["alpha0"] >= rng["alpha12"] >= rng["tumbling"] and rng["tumbling"] < rng["vacuum"],
          " / ".join("%.1f" % rng[m] for m in impact.MODES) + " km")
    check("落点: 步长减半后落点移动 < 100 m", max(shift.values()) < 100.0, "最大 %.1f m (%s)" % (max(shift.values()), max(shift, key=shift.get)))
    test = impact.land_test(impact.load_land())
    ok = test is not None and test(126.98, 37.57) is True and test(123.0, 35.0) is False and test(140.0, 40.0) is None
    check("海陆: 首尔为陆地、黄海中部为海、海岸线数据范围之外不判定", ok, "" if ok else "海岸线数据缺失或判定有误")
    root = Path(__file__).resolve().parents[1]
    x, _ = evaluate.load_design(root / "design" / "final.json")
    one = json.dumps(impact.monte_carlo(sim, x, n=3, land=test), sort_keys=True)
    two = json.dumps(impact.monte_carlo(sim, x, n=3, land=test), sort_keys=True)
    check("落点: 3 个样本的散布打靶两次结果逐位一致", one == two)
    D.use_layout("P10Y0")


def test_audit():
    """报告数字对照 (人工抽查通道) 的两个工具函数: 按 traj 表列取峰值、在逐页文本里找数."""
    from src import audit, params
    lim = params.Limits(dh=10e3, dv=50.0, dgamma=0.5, dinc=0.5, q_max=40e3, alpha_tr=3.0, alpha_max=8.0, ma_tr=(0.8, 1.4), nx1_max=4.0,
                        nx2_max=12.0, ny_max=2.0, alpha_rate=5.0, max_nodes=12, eta=(0.52, 1.0))
    pk = audit.table_peaks([0.0, 0.5, 1.0, 1.0, 1.5, 2.0], [0.0, 2.0, 3.5, 3.5, 1.0, 0.5], [0.5, 0.9, 1.2, 1.2, 2.0, 2.5], [1.0, 2.0, 3.0, 3.0, 1.0, 0.5],
                           [1.0, 2.0, 3.9, 3.9, 1.0, 6.5], [0.0, -0.2, 0.1, 0.1, 0.0, 0.0], [1, 1, 1, 1, 0, 2], dict(ign=1.5, seco1=5.0, restart=8.0), lim)      # 二级段按时间窗判定: 1.5 s 起的行
    check("对照: 按 traj 表列取峰值 (重复时刻只取一行, 跨声速按马赫数窗口, 过载按发动机状态)",
          (pk["qmax"], pk["t_qmax"], pk["alp_max"], pk["alp_tr"], pk["alp_rate"], pk["t_alp_rate"], pk["nx1"], pk["nx2"], pk["nymax"])
          == (3.0, 1.0, 3.5, 3.5, 5.0, 1.0, 3.9, 6.5, 0.2), str({k: round(v, 3) for k, v in pk.items()}))
    pages = {1: "载荷 9943.42 kg\n飞行程序表共 10\n行", 2: "载荷 9943.4 kg 与 39.7887\n39.7886 1234"}
    check("对照: 在逐页文本里找数 (短语允许折行, 前后不能紧挨别的数字, 相邻两格的数字不粘连)",
          audit.find("共 10 行", pages) == [1] and audit.find("9943.4", pages) == [2] and audit.find("39.7887", pages) == [2]
          and audit.find("234", pages) == [] and audit.find("943.4", pages) == [], str([audit.find(z, pages) for z in ("共 10 行", "9943.4", "39.7887", "234", "943.4")]))


def test_columns():
    """交付表的列说明 (src/columns.py 的 COLUMN_DOC): 列名与单位同四张表的表头逐个一致. 它是单位的唯一出处, 报告附录 B 由它生成."""
    from src import columns, export
    want = dict(traj=columns.TRAJ_HEADER + export.EXTRA_HEADER, orbit=columns.ORBIT_HEADER, events=columns.EVENT_HEADER, program=columns.PROGRAM_HEADER)
    unit = lambda name: name[name.index("[") + 1:-1] if "[" in name else "—"       # noqa: E731  列名方括号里的单位; 无量纲或文字列记 —
    units = columns.header_units()
    root = Path(__file__).resolve().parents[1]
    for tab, head in want.items():
        doc = [c.strip() for n, _, _ in columns.COLUMN_DOC[tab] for c in n.split(",")]
        same = doc == head
        for sub in ("submission", "results/submission"):                        # 开发仓库里有交付文件时, 再与文件的表头比一遍
            p = root / sub / ("%s_XXXX.csv" % tab)
            if p.exists():
                same = same and next(csv.reader(open(p, encoding="utf-8"))) == doc
        check("列说明 %s 表: 列名同表头逐个相同 (共 %d 列)" % (tab, len(head)), same, "、".join(a for a, b in zip(doc, head) if a != b) or "一致")
        check("列说明 %s 表: 单位同列名方括号里的写法逐个相同" % tab, [units[h] for h in head] == [unit(h) for h in head],
              "、".join("%s:%s≠%s" % (h, units[h], unit(h)) for h in head if units[h] != unit(h)) or "一致")


def test_robust():
    """鲁棒设计权衡 (src/robust.py): 所需裕度是风致增量的分位数除以规则限值 (两种口径取大); 越界概率曲线的两个端点; 打靶摘要里的越界概率."""
    from src import robust, wind
    n = 1000
    inc = np.linspace(-500.0, 2500.0, n)                                        # 单调递增的"风致增量", 分位数可以手算
    keys = ("qmax", "alp_tr", "alp_atm", "alp_vac", "alp_max", "nx1", "nx2", "nymax", "alp_rate")
    mc = dict(tolerance=dict(qmax=40000.0, alp_tr=3.0, alp_atm=8.0, alp_vac=8.0, alp_max=8.0, nx1=4.0, nx2=12.0, nymax=2.0, alp_rate=5.0),
              nominal=dict(peaks=dict(qmax=39788.0, alp_tr=2.68, alp_atm=5.0, alp_vac=7.45, alp_max=7.45, nx1=3.97, nx2=6.1, nymax=0.1, alp_rate=0.6),
                           peaks_integrator=dict(qmax=39792.0, alp_tr=2.89, nx1=3.97, nx2=6.1, nymax=0.1)),
              cases={})
    for case in ("random", "full"):
        f = 1.0 if case == "random" else 0.5
        pk = {k: (mc["nominal"]["peaks"][k] + (inc if k == "qmax" else np.zeros(n))) for k in keys}
        pi = {k: (mc["nominal"]["peaks_integrator"][k] + (1.01 * inc if k == "qmax" else np.zeros(n))) for k in wind.INT_KEYS}
        mc["cases"][case] = dict(samples=np.zeros((n, 4)).tolist(), ids=list(range(n)), dispersion=dict(dh=dict(std=4000.0)),
                                 peaks={k: v.tolist() for k, v in pk.items()}, peaks_integrator={k: v.tolist() for k, v in pi.items()},
                                 constraints={k: dict(p_violation=float(np.mean(pk[k] > mc["tolerance"][k]))) for k in keys},
                                 constraints_integrator={k: dict(p_violation=float(np.mean(pi[k] > mc["tolerance"][k]))) for k in pi})
    req = robust.required(mc)
    r = req["peaks"]["qmax"]
    check("裕度: 增量的 95% 分位数与直接算的分位数相同, 裕度 = 分位数 / 规则限值",
          abs(r["delta"]["0.95"] - np.quantile(inc, 0.95)) < 1e-9 and abs(r["frac"]["0.95"] - np.quantile(inc, 0.95) / 40000.0) < 1e-12,
          "%.4f 对 %.4f" % (r["delta"]["0.95"], np.quantile(inc, 0.95)))
    ch = robust.choose(req, 0.95)
    check("裕度: 设计时取两种口径里较大的一个 (这里积分器口径的增量大 1%), 收紧后的限值 = 规则限值 − 增量",
          abs(ch["qmax"]["delta"] - 1.01 * np.quantile(inc, 0.95)) < 1e-9 and abs(ch["qmax"]["limit"] - (40000.0 - 1.01 * np.quantile(inc, 0.95))) < 1e-9,
          "%.4f" % ch["qmax"]["delta"])
    cv = robust.curve(mc)["peaks"]["qmax"]
    check("越界概率曲线: 裕度为 0 时等于 P(增量 > 0), 末端等于 P(增量 > 限值 × 横轴上限)", abs(cv["p"][0] - 100.0 * np.mean(inc > 0.0)) < 1e-9
          and abs(cv["p"][-1] - 100.0 * np.mean(inc > 40000.0 * cv["m_max"] / 100.0)) < 1e-9 and len(cv["p"]) == robust.N_CURVE,
          "起点 %.1f%%, 末端 %.1f%%" % (cv["p"][0], cv["p"][-1]))
    sm = robust.summary(mc)
    check("打靶摘要: 越界概率与逐样本峰值算出的相同, 名义峰值取自无风弹道", abs(sm["cases"]["random"]["table"]["qmax"] - np.mean(39788.0 + inc > 40000.0)) < 1e-12
          and sm["cases"]["random"]["n"] == n and abs(sm["cases"]["random"]["integrator"]["qmax"] - np.mean(39792.0 + 1.01 * inc > 40000.0)) < 1e-12
          and sm["peaks"]["table"]["qmax"] == 39788.0 and sm["peaks"]["integrator"]["alp_tr"] == 2.89,
          "动压 %.3f, 全部不越界 %.3f" % (sm["cases"]["random"]["table"]["qmax"], sm["cases"]["random"]["table"]["all_ok"]))


def test_closure(sim, pkg):
    """制导闭合 (src/wind.py 末尾): 带符号统计量; 复核样本的挑选 (固定种子可复现, 偏差最大的在前); 配平雅可比; 小样本的精确配平与对比; 步进缺陷的探测."""
    from src import evaluate, stages, wind
    x, fin = evaluate.load_design(Path(__file__).resolve().parents[1] / "design" / "final.json")
    trim = tuple(fin["trim_names"])
    rule = dict(stages.rule_limits(pkg), dh=10e3, dv=50.0, dgamma=0.5, dinc=0.5)
    mc = wind.monte_carlo(sim, x, rule, n=12)
    s = wind.signed_stats([-1.0, 0.0, 2.0])
    check("闭合: 带符号统计量 (均值、带符号的分位数, 分位数按线性插值)",
          abs(s["mean"] - 1.0 / 3.0) < 1e-12 and abs(s["p95"] - 1.8) < 1e-12 and abs(s["p05"] + 0.9) < 1e-12 and s["p50"] == 0.0
          and abs(s["p01"] + 0.98) < 1e-12 and abs(s["p99"] - 1.96) < 1e-12 and s["min"] == -1.0 and s["max"] == 2.0, str(s))
    p1, p2 = wind.pick_samples(mc, 2, 3), wind.pick_samples(mc, 2, 3)
    tol = np.array([10e3, 50.0, 0.5, 0.5])
    size = np.max(np.abs(np.array(mc["cases"]["random"]["samples"])) / tol, axis=1)
    check("闭合: 复核样本的挑选两次相同, 偏差最大的 2 个在前 (按大小降序), 随机 3 个从其余样本里抽",
          p1 == p2 and [k for k, _ in p1["random"][:2]] == [int(i) for i in np.argsort(-size)[:2]] and [g for _, g in p1["random"]] == ["最大"] * 2 + ["随机"] * 3,
          str(p1["random"]))
    check("闭合: 同一组里没有重复的样本", len({k for k, _ in p1["full"]}) == 5 and len({k for k, _ in p1["random"]}) == 5)
    J = wind.trim_jacobian(sim, x, trim)
    check("闭合: 配平雅可比是 4×4 的有限矩阵且可逆", J.shape == (4, 4) and np.all(np.isfinite(J)) and abs(np.linalg.det(J)) > 0.0,
          "载荷列 %s" % np.round(J[:, 0], 4))
    fo = wind.first_order(sim, x, trim, mc)
    check("闭合: 一阶闭合的载荷损失标准差为正且有限", all(np.isfinite(fo["cases"][c]["loss"]["std"]) and fo["cases"][c]["loss"]["std"] > 0.0 for c in ("full", "random")),
          "全额风 %.2f kg, 只含随机部分 %.2f kg" % (fo["cases"]["full"]["loss"]["std"], fo["cases"]["random"]["loss"]["std"]))
    ex = wind.exact_retrim(pkg, x, trim, mc, fin["layout"], 1, 1, max_iter=3, workers=1)
    check("闭合: 精确配平对两组各 2 个样本给出逐样本结果 (残差与迭代次数有限)", len(ex["rows"]) == 4 and {r["case"] for r in ex["rows"]} == {"full", "random"}
          and all(np.isfinite(r["trim_res"]) and len(r["dw"]) == 4 and 1 <= r["iters"] <= 3 for r in ex["rows"]), str([(r["case"], r["k"], r["iters"]) for r in ex["rows"]]))
    cp = wind.compare(fo, ex)
    check("闭合: 一阶与精确的对比覆盖两组, 计数等于样本数", set(cp) == {"full", "random"} and all(v["n"] == 2 and v["n_ok"] + v["n_failed"] == 2 for v in cp.values()),
          str({k: (v["n_ok"], v["n_failed"]) for k, v in cp.items()}))
    res = sim.fly(evaluate.design.to_program(x), float(x[0]), float(x[1]), dt=0.5, dt_coast=5.0, record=0.5)
    check("闭合: 正常飞行的二次点火段在积分器里, 不被误判为越过二次点火时刻", not wind.overshot(res))
    evaluate.design.use_layout("P10Y0")


def test_round3(sim, pkg):
    """第三轮新增的流程工具: 灵敏度情形 (末尾三个带限值延续)、情形设置的字段、按设计文件导出并核验、单级求解、对照项随结果文件增减."""
    import tempfile
    from src import audit, evaluate, optimize, robust, stages
    from src.analysis import SerialEval
    rule = stages.rule_limits(pkg)
    first, res, corner = stages.sensitivity_cases(sim.R, rule)
    check("灵敏度情形: 20 个老情形不变, 其后是 3 个限值延续 (ramp = 3) 的裕度代价情形", len(res) == 23 and [c["name"] for c in res[-3:]] == [robust.COST_NAME % k for k in (2, 4, 6)]
          and all(c.get("ramp") == 3 for c in res[-3:]) and not any(c.get("ramp") for c in res[:20]), "%d 个情形" % len(res))
    check("灵敏度情形: 代价情形的限值相对规则限值, 且不比内缩限值松",
          all(abs(c["tight"]["q"] - min(evaluate.TIGHT["q"], rule["qmax"] * (1.0 - k / 100.0))) < 1e-6
              and abs(c["tight"]["alp_tr"] - min(evaluate.TIGHT["alp_tr"], rule["alp_tr"] * (1.0 - k / 100.0))) < 1e-9 for c, k in zip(res[-3:], (2, 4, 6))),
          str([(c["tight"]["q"], round(c["tight"]["alp_tr"], 4)) for c in res[-3:]]))
    s0, s1 = stages.case_setup(res[0]), stages.case_setup(res[-1])
    check("灵敏度情形的设置: 没用到 ramp 的情形不多出字段 (老情形的存档不变), 用到的写上", "ramp" not in s0 and s1["ramp"] == 3)
    root = Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory() as tmp:
        b = stages.backup_export(pkg, root / "design" / "candidates", Path(tmp) / "alt")
        check("按设计文件导出: 同时长备选方案的四份 CSV 过独立校验器 32 项, 并带 traj 表列峰值",
              b["available"] and b["checks"] == 32 and not b["failed"] and "met_table" in b and len(b["files"]) == 5,
              "载荷 %.3f kg, %d 项, 未通过 %d 项" % (b.get("payload_fine", float("nan")), b.get("checks", 0), len(b.get("failed", []))))
        A = Path(tmp) / "analysis"
        A.mkdir()
        W = dict(cases=dict(random=dict(samples=[[0.0, 0.0, 0.0, 0.0]])))
        check("数字对照: 新增的结果文件不在时, 新增的对照项一项都不列 (报告里相应地如实说明)", audit.extension_items(tmp, A, W, sim.R, 1.0, lambda k: 1) == [])
    x, fin = evaluate.load_design(root / "design" / "final.json")
    xs, info = optimize.solve_level(SerialEval(sim), x, dict(evaluate.TIGHT), tuple(fin["trim_names"]), fixed=("tb1",), maxiter=1)
    check("限值延续: 单级求解在内缩限值上从定稿设计出发能跑通 (起点已可行, 载荷几乎不变)", len(xs) == len(x) and np.all(np.isfinite(xs)) and abs(xs[0] - x[0]) < 5.0,
          "载荷 %.3f 对 %.3f, %d 次迭代" % (xs[0], x[0], info["nit"]))
    evaluate.design.use_layout("P10Y0")


def main(pkg):
    for _s in (sys.stdout, sys.stderr):           # 控制台编码 (如 Windows 的 GBK) 里没有的字符用问号代替, 不让一行打印中断整个流程
        if hasattr(_s, "reconfigure"):
            _s.reconfigure(errors="replace")
    if not (Path(pkg) / "rocket_params.txt").is_file():     # 数据包目录给错时说清楚, 不给用户看 Traceback
        raise SystemExit("数据包目录 %s 里没有 rocket_params.txt. 用法: python tests/test_units.py <数据包目录> [--slow]" % pkg)
    dp = params.DataPack(Path(pkg))
    R, lim = dp.load()
    tab = aero.AeroTable.load(dp.aero_table)
    sim = simulate.Simulator(R, tab)
    test_atmosphere(sim.atm)
    test_aero(tab)
    test_geometry(R, dp)
    test_program()
    test_design(dp)
    test_stages()
    test_package()
    test_id()
    test_table_widths()
    test_compare_timing()
    test_clear_figures()
    test_reproducibility()
    test_simulator(sim, dp)
    test_counts(sim, dp)
    test_wind(sim, dp, pkg)
    test_impact(sim, dp, pkg)
    test_audit()
    test_columns()
    test_robust()
    test_closure(sim, pkg)
    test_round3(sim, pkg)
    if "--slow" in sys.argv:
        test_optimize(sim, dp)
    print("约束限值 (来自 constraints.txt): 终端 dh=%.0f m dV=%.0f m/s dgam=%.1f° dinc=%.1f°; 过程 q=%.0f Pa alpha=%.0f/%.0f° "
          "nx=%.0f/%.0f g ny=%.0f g; 控制 rate=%.1f°/s 节点<=%d 节流 %s" % (
              lim.dh, lim.dv, lim.dgamma, lim.dinc, lim.q_max, lim.alpha_tr, lim.alpha_max, lim.nx1_max, lim.nx2_max, lim.ny_max,
              lim.alpha_rate, lim.max_nodes, lim.eta))
    n_fail = 0
    for name, ok, detail in CHECKS:
        n_fail += not ok
        print("  [%s] %s%s" % ("通过" if ok else "失败", name, ("  (" + detail + ")") if detail else ""))
    print("合计 %d 项, 失败 %d 项" % (len(CHECKS), n_fail))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "../千亿航天/数据包"))
