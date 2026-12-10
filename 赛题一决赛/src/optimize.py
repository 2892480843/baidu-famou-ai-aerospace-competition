"""弹道优化器: 两层结构 —— 内层牛顿配平终端条件, 外层 SLSQP (中心差分梯度, 多进程并行求值).

问题列式
--------
  max   m_pl(x)
  s.t.  终端  h_f = 500 km, V_f = 7612.6 m/s, gamma_f = 0, i_f = 55 度      (等式, 按规则容差的 1% 归一)
        过程  q, alpha (跨声速/其他段), n_x (一级/二级), n_y, dalpha/dt       (不等式, 按内缩限值归一)
        结构  一级最后一个自由俯仰节点须早于一级关机

两层结构 (赛题说明 7.1 节推荐的 "外层优化、内层配平"):
  内层  恰好取 4 个设计分量 (载荷、方位角必选, 另两个从候选池按雅可比条件数自动选出), 用阻尼牛顿使
        四项终端残差归零. 恰定方程组的解局部唯一, 降维目标才是 z 的确定的光滑函数, 隐函数梯度才精确;
        载荷因此是配平出来的结果, 而不是一步步挪出来的优化变量.
  外层  只对其余 "形状" 分量做不等式约束优化, 每个迭代点的终端条件都严格成立.
        目标与约束对形状分量的梯度用隐函数定理: dx_w/dz = -(dR/dw)^+ dR/dz, 与内层雅可比取自同一批差分.

过程约束不是全程取一个最大值, 而是 "每个节点区间各一分量": 最优点处往往是几个局部峰同时到限
(例如一级轴向过载在节流起点与关机点同时到 4 g), 全程取最大会把它们的梯度混在一起.

设计向量的定义见 design.py.
"""
import itertools
import time

import numpy as np
from scipy.optimize import minimize

from . import design
from .evaluate import INK, TARGET, TIGHT

BIG = 50.0                                               # 不完整弹道的罚量 (归一化单位)
EQ_SCALE = np.array([100.0, 0.5, 0.005, 0.005])          # = 规则终端容差的 1%: m, m/s, deg, deg
SEG_KEYS = ("q", "alp", "alp_tr", "rate", "ny", "nx", "nx")            # 每个节点区间的 7 个不等式分量
SEG_LIMITS = ("q", "alp", "alp_tr", "rate", "ny", "nx1", "nx2")
N_EQ = 4
TRIM_POOL = ("tcoast", "tb1", "p_end1", "p_r", "p_f")      # 内层配平分量的候选池 (载荷、方位角必选, 再从中选两个)
MAX_TIGHTEN_STEPS = 4          # 过程约束限值从 "起点可行" 收紧到内缩限值所用的级数 (最多)
# 回退量: 最后把各内缩限值再收紧这个比例做一轮短迭代, 使求解器的数值残差和粗细步长之间的峰值估计残差
# (动压 ~1e-5, 跨声速攻角 ~1e-3) 都落在内缩限值以内
BACKOFF = dict(q=2e-4, alp=2e-4, alp_tr=1.5e-3, rate=1e-3, nx1=2e-4, nx2=1e-3, ny=1e-3)
RADIUS = 0.3          # 信赖域初始半径: 外层变量一轮最多走多少 (归一化单位, 约合点火时长 3 s / 程序角 3 度)
RADIUS_MAX = 2.5      # 信赖域半径上限 (再大就不构成限制: 各分量的取值范围一般为 3 ~ 4 个归一化单位)
EPOCH_ITER, EPOCH_MAX = 6, 60     # 每轮 SLSQP 的迭代上限: 初始值与上限 (没碰到信赖域边界时逐轮加倍)
LOST_ITER = 5         # 连续多少次迭代内层配平都失败就放弃本轮, 退回迭代历史里最好的可行点
STALL, STALL_TOL = 10, 0.15      # 停滞判据: 连续 STALL 轮载荷极差小于 STALL_TOL (kg) 且可行时提前结束


def residuals(endpoint, target):
    """四项终端残差 (规则容差的 1% 为 1)."""
    h, v, g, i = endpoint
    return np.array([(h - target["h"]) / EQ_SCALE[0], (v - target["v"]) / EQ_SCALE[1],
                     (g - target["gamma"]) / EQ_SCALE[2], (i - target["inc"]) / EQ_SCALE[3]])


class Problem:
    """原问题 (含等式约束) 的评估包装: 给定设计向量 -> (f, 等式残差, 不等式裕度) 及其差分雅可比.

    fixed 中的设计分量不参与优化. 相同的设计点只评估一次 (缓存).
    """

    def __init__(self, evaluator, fixed=(), dt=0.5, dt_coast=5.0, target=None, tight=None):
        self.ev = evaluator
        self.dt, self.dt_coast = dt, dt_coast
        self.target = dict(TARGET if target is None else target)
        self.lim = dict(TIGHT if tight is None else tight)
        self.free = design.free_mask(fixed)
        self.step = design.fd_steps(fixed)
        self.scale = design.scales()                  # 优化在 x / scale 的归一化空间里进行
        lay = design.LAYOUT
        self.n_seg = (8 + lay["s1"] + len(lay["b1"]) + len(lay["c2"]) + len(lay["b2"])   # 节点区间数
                      + (3 if lay.get("tq") else 0))                                  # 节流斗再加 3 个节点
        self.n_in = self.n_seg * len(SEG_KEYS) + 1
        self.cache = {}
        self.n_runs = 0

    def expand(self, z, x_ref):
        """归一化的自由分量 z -> 完整设计向量 (其余分量取 x_ref)."""
        x = np.array(x_ref, float)
        x[self.free] = np.asarray(z, float) * self.scale[self.free]
        return x

    def reduce(self, x):
        return np.asarray(x, float)[self.free] / self.scale[self.free]

    def margins(self, segs, x, tl, cap=None):
        """不等式裕度: 每个节点区间的 q / alpha / 跨声速 alpha / 攻角变化率 / n_y / n_x (一级限值) / n_x (二级限值),
        再加结构约束. 按内缩限值归一, >= 0 为满足. cap 给出时把裕度截断到不超过 cap."""
        lim = self.lim
        g = []
        for s in segs[:self.n_seg]:
            for c, k in zip(SEG_KEYS, SEG_LIMITS):
                if k == "nx1" and s["eng"] != 1:
                    m = 1.0                             # 一级轴向过载限值只管一级燃烧区间
                elif k == "nx2" and s["eng"] != 2:
                    m = 1.0                             # 二级限值只管二级点火区间
                else:
                    m = (lim[k] - s[c]) / lim[k]
                g.append(min(m, cap) if cap is not None else m)
        g += [1.0] * (self.n_in - 1 - len(g))         # 区间个数不足时补齐 (节点重合会使区间变少)
        last = (tl["meco"] - 1.0 - design.stage1_last_node(x)) / 10.0 if "meco" in tl else -BIG
        g.append(min(last, cap) if cap is not None else last)
        return np.array(g)

    def _out(self, d, x):
        if not d.get("ok"):
            if "endpoint" not in d:
                return -d["mpl"] / 1000.0 + BIG, np.full(N_EQ, BIG), np.full(self.n_in, -BIG)
            return (-d["mpl"] / 1000.0 + BIG, residuals(d["endpoint"], self.target) + BIG,
                    self.margins(d.get("segs", []), x, d.get("tl", {}), cap=-BIG))
        return -d["payload"] / 1000.0, residuals(d["endpoint"], self.target), self.margins(d["segs"], x, d["tl"])

    def evaluate(self, xs):
        keys = [tuple(np.round(x, 10)) for x in xs]
        todo = [i for i, k in enumerate(keys) if k not in self.cache]
        if todo:
            self.n_runs += len(todo)
            for i, d in zip(todo, self.ev.run([xs[i] for i in todo], dt=self.dt, dt_coast=self.dt_coast)):
                self.cache[keys[i]] = self._out(d, xs[i])
        return [self.cache[k] for k in keys]

    def at(self, x):
        x = np.asarray(x, float)
        return self.evaluate([x])[0]

    def jac_all(self, x):
        """在 x 处对全部自由分量做中心差分 -> (目标梯度, 等式雅可比, 不等式雅可比), 均对归一化变量."""
        x = np.asarray(x, float)
        idx = np.where(self.free)[0]
        pts = [x]
        for i in idx:
            xp, xm = x.copy(), x.copy()
            xp[i] += self.step[i]
            xm[i] -= self.step[i]
            pts += [xp, xm]
        f, eq, ineq = (np.array(v) for v in zip(*self.evaluate(pts)))
        den = 2.0 * self.step[idx]
        return ((f[1::2] - f[2::2]) / den * self.scale[idx],
                (eq[1::2] - eq[2::2]).T / den * self.scale[idx],
                (ineq[1::2] - ineq[2::2]).T / den * self.scale[idx])


def trim(ev, x, names=("mpl", "az", "tcoast", "p_end1"), dt=0.1, dt_coast=0.1, tol=1e-3, max_iter=15, target=None,
         trace=None):
    """内层配平 (带 LM 阻尼的牛顿法): 只动 names 指出的 4 个设计分量 (不越界), 把四项终端残差压到 tol 以内.

    雅可比为中心差分, 在同一批并行评估里算完. 返回 (x, 最大残差, 迭代次数).
    trace 传入列表时, 每次试探步都记一笔 (试探点, 残差, 阻尼系数), 供诊断配平为什么发散.
    """
    x = np.asarray(x, float)
    tgt = dict(TARGET if target is None else target)
    idx = [design.INDEX[n] for n in names]
    steps = np.array([design.SPEC[i][3] for i in idx]) * 5.0
    sc = np.array([design.SCALE[i] for i in idx])
    lo = np.array([design.SPEC[i][1] for i in idx])
    hi = np.array([design.SPEC[i][2] for i in idx])

    def resid_batch(z_list):
        xs = []
        for z in z_list:
            xx = x.copy()
            xx[idx] = z
            xs.append(xx)
        return np.array([residuals(d["endpoint"], tgt) if d.get("ok") else np.full(N_EQ, 1e3)
                         for d in ev.run(xs, dt=dt, dt_coast=dt_coast)])

    z = np.clip(x[idx].copy(), lo, hi)
    r = resid_batch([z])[0]
    best = (float(np.max(np.abs(r))), z.copy())
    mu = 1e-3
    for k in range(max_iter):
        if np.max(np.abs(r)) < tol:
            break
        pts = []
        for i in range(len(idx)):
            zp, zm = z.copy(), z.copy()
            zp[i] += steps[i]
            zm[i] -= steps[i]
            pts += [zp, zm]
        jr = resid_batch(pts)
        js = np.array([(jr[2 * i] - jr[2 * i + 1]) / (2.0 * steps[i]) for i in range(len(idx))]).T * sc
        a, g = js.T @ js, js.T @ r
        while True:
            dz = -np.linalg.solve(a + mu * np.diag(np.diag(a)) + 1e-12 * np.eye(len(idx)), g)
            z_new = np.clip(z + dz * sc, lo, hi)
            r_new = resid_batch([z_new])[0]
            if trace is not None:
                trace.append((z.copy(), r.copy(), z_new.copy(), r_new.copy(), mu, jac_cond(js)))
            if np.max(np.abs(r_new)) < np.max(np.abs(r)):
                mu = max(mu / 3.0, 1e-9)
                break
            mu *= 10.0
            if mu > 1e8:
                break
        z, r = z_new, r_new
        if np.max(np.abs(r)) < best[0]:
            best = (float(np.max(np.abs(r))), z.copy())
        if mu > 1e8:
            break
    x = x.copy()
    x[idx] = best[1]
    return x, best[0], k + 1


def jac_cond(js):
    """残差雅可比按列尺度归一后的条件数 (诊断用)."""
    j = js / np.maximum(np.linalg.norm(js, axis=0), 1e-300)
    return float(np.linalg.cond(j))


def choose_trim(ev, x, fixed=(), dt=0.5, dt_coast=5.0, pool=TRIM_POOL, target=None):
    """选出内层配平用的 4 个设计分量: 载荷、方位角必选, 再从候选池 (未被固定的) 里选两个,
    使终端残差对这 4 个分量的雅可比在尺度归一后条件数最小. 返回 (分量名元组, 条件数)."""
    x = np.asarray(x, float)
    tgt = TARGET if target is None else target
    cand = ["mpl", "az"] + [n for n in pool if n not in fixed]
    idx = [design.INDEX[n] for n in cand]
    steps = np.array([design.SPEC[i][3] for i in idx]) * 5.0
    pts = []
    for i, h in zip(idx, steps):
        xp, xm = x.copy(), x.copy()
        xp[i] += h
        xm[i] -= h
        pts += [xp, xm]
    rr = np.array([residuals(d["endpoint"], tgt) if d.get("ok") else np.full(N_EQ, 1e3)
                   for d in ev.run(pts, dt=dt, dt_coast=dt_coast)])
    jac = np.array([(rr[2 * k] - rr[2 * k + 1]) / (2.0 * steps[k]) for k in range(len(cand))]).T
    sc = np.array([design.SCALE[i] for i in idx])
    best = None
    for pair in itertools.combinations(range(2, len(cand)), 2):
        cols = [0, 1, *pair]
        cond = float(np.linalg.cond(jac[:, cols] * sc[cols]))
        if best is None or cond < best[1]:
            best = (tuple(cand[c] for c in cols), cond)
    return best


class ReducedProblem:
    """外层问题: 自变量 z 是除配平分量以外的自由设计分量 (归一化), 终端等式由内层配平吸收.

    eval(z) 先配平再评估; jac(z) 在配平后的点上对全部自由分量做一批差分, 再用隐函数定理折算到 z.
    相同的 z 只评估一次 (缓存), 所以配平分量取最近一次配平结果作热启动不影响可复现性: 求解路径确定.
    """

    def __init__(self, evaluator, fixed=(), tight=None, dt=0.5, dt_coast=5.0, trim_names=("mpl", "az", "tcoast", "p_end1"),
                 target=None):
        self.ev, self.trim_names = evaluator, tuple(trim_names)
        self.prob = Problem(evaluator, fixed=fixed, tight=tight, dt=dt, dt_coast=dt_coast, target=target)
        free_idx = np.where(self.prob.free)[0]
        pos = {int(i): k for k, i in enumerate(free_idx)}
        self.w_idx = np.array([design.INDEX[n] for n in self.trim_names])
        self.w_pos = np.array([pos[i] for i in self.w_idx])
        self.z_pos = np.array([k for k in range(len(free_idx)) if k not in self.w_pos])
        self.mpl_pos = pos[design.INDEX["mpl"]]
        self.cache, self.jac_cache = {}, {}
        self.x_last = None                           # 最近一次配平结果 (用于热启动)

    def full(self, z, x_ref):
        """外层变量 z -> 完整设计向量 (配平分量先取 x_ref 的值, 再由内层配平决定)."""
        x = np.array(x_ref, float)
        zfull = x[self.prob.free] / self.prob.scale[self.prob.free]
        zfull[self.z_pos] = z
        x[self.prob.free] = zfull * self.prob.scale[self.prob.free]
        return x

    def eval(self, z, x_ref):
        key = tuple(np.round(z, 10))
        if key not in self.cache:
            x = self.full(z, x_ref)
            if self.x_last is not None:                  # 配平分量从上一次的配平结果出发
                x[self.w_idx] = self.x_last[self.w_idx]
            x, res, _ = trim(self.ev, x, names=self.trim_names, dt=self.prob.dt,
                             dt_coast=self.prob.dt_coast, tol=1e-5, max_iter=8, target=self.prob.target)   # 收敛足够紧, 目标才光滑
            self.x_last = x
            f, eq, g = self.prob.at(x)
            self.cache[key] = (f + 100.0 * max(0.0, res - 1e-4), g, x, res)           # 配平不到位时加罚
        return self.cache[key]

    def jac(self, z, x_ref):
        key = tuple(np.round(z, 10))
        if key not in self.jac_cache:
            x = self.eval(z, x_ref)[2]
            jf, je, ji = self.prob.jac_all(x)
            a = -np.linalg.pinv(je[:, self.w_pos]) @ je[:, self.z_pos]     # dx_w/dz (配平失败时雅可比退化, 用伪逆)
            self.jac_cache[key] = (jf[self.z_pos] + jf[self.w_pos] @ a, ji[:, self.z_pos] + ji[:, self.w_pos] @ a)
        return self.jac_cache[key]


class _Stagnant(Exception):
    """提前结束 SLSQP 的两种情形: 载荷停滞 (可行且不再变化) / 内层配平连续失败 (迭代点已无意义)."""


def solve_reduced(rp, x0, maxiter=150, ftol=1e-10, verbose=False, label="", stall=STALL, stall_tol=STALL_TOL):
    """在降维问题上从 x0 出发做外层优化. 返回 (x, 诊断字典).

    SLSQP 分轮调用: 每一轮的变量界是以最近一个好点为中心的信赖域 (每个外层变量最多走 RADIUS), 轮末把中心挪到
    最后一个好点再来一轮. SLSQP 对变量界是严格满足的, 迭代点因此不会一步跨到内层配平失效的区域; 某一轮没有碰到
    信赖域边界, 说明步长不是瓶颈, 下一轮把半径和轮长加倍 (SLSQP 自己的线搜索在后期能起作用).
    载荷连续 stall 轮的极差小于 stall_tol (kg) 且过程约束越界不超过 0.1% 时提前结束:
    SLSQP 在最优点附近只是在一个很窄的范围内来回振荡 (实测 ±0.06 kg), 跑满迭代上限不会更好.
    内层配平连续 LOST_ITER 轮失败时也提前结束 (终点不是可行点, 由调用方从迭代历史里取最好的可行点).
    """
    x0 = np.asarray(x0, float)
    t0 = time.perf_counter()
    hist = []
    keep = set(np.where(rp.prob.free)[0][rp.z_pos].tolist())          # 外层变量在完整设计向量里的位置
    box = [(b[0] / sc, b[1] / sc) for k, (b, sc) in enumerate(zip(design.bounds(), rp.prob.scale)) if k in keep]
    lo0, hi0 = np.array([b[0] for b in box]), np.array([b[1] for b in box])
    state = dict(k=0, lost=0, stopped="", z=np.clip(rp.prob.reduce(x0)[rp.z_pos], lo0, hi0))     # 起点先夹进变量界
    z_start = state["z"].copy()

    def cb(z):
        state["k"] += 1
        f, g, x, res = rp.eval(z, x0)
        hist.append([state["k"], x[0], min(g), res, x.tolist()])
        if verbose and (state["k"] % 10 == 0 or state["k"] == 1 or verbose > 1):
            print("  [%s] it=%3d 载荷=%9.3f 最小裕度=%+.4f 配平残差=%.1e 距起点=%.3f 累计 %.0fs" % (
                label, state["k"], x[0], min(g), res, float(np.max(np.abs(z - z_start))), time.perf_counter() - t0), flush=True)
        if res >= 1e-2:                              # 配平失败的迭代点不作为下一轮的中心
            state["lost"] += 1
            if state["lost"] >= LOST_ITER:
                state["stopped"] = "配平连续失败"
                raise _Stagnant
            return
        state["lost"], state["z"] = 0, np.array(z, float)
        if len(hist) >= stall:
            recent = hist[-stall:]
            if (max(r[1] for r in recent) - min(r[1] for r in recent) < stall_tol
                    and min(r[2] for r in recent) > -1e-3 and max(r[3] for r in recent) < 1e-2):
                state["stopped"] = "载荷停滞"
                raise _Stagnant

    radius, epoch = RADIUS, EPOCH_ITER
    message, success, calls = "迭代上限", False, 0
    try:
        while state["k"] < maxiter:
            center = np.clip(state["z"], lo0, hi0)
            bounds = [(max(lo, c - radius), min(hi, c + radius)) for (lo, hi), c in zip(box, center)]
            k0 = state["k"]
            r = minimize(lambda z: rp.eval(z, x0)[0], center, jac=lambda z: rp.jac(z, x0)[0],
                         bounds=bounds, method="SLSQP",
                         constraints=[dict(type="ineq", fun=lambda z: rp.eval(z, x0)[1], jac=lambda z: rp.jac(z, x0)[1])],
                         options=dict(maxiter=min(epoch, maxiter - state["k"]), ftol=ftol), callback=cb)
            calls += 1
            message, success = str(r.message), bool(r.success)
            if state["k"] == k0 or np.max(np.abs(state["z"] - center)) < 1e-12:   # 这一轮没有产生新的好点
                break
            at_edge = any(abs(state["z"][i] - lo) < 1e-6 or abs(state["z"][i] - hi) < 1e-6 for i, (lo, hi) in enumerate(bounds))
            if not at_edge:                          # 没碰到信赖域边界: 步长不是瓶颈, 放宽
                radius, epoch = min(radius * 2.0, RADIUS_MAX), min(epoch * 2, EPOCH_MAX)
    except _Stagnant:
        message, success = state["stopped"] + ", 提前结束", state["stopped"] == "载荷停滞"
    x = rp.eval(state["z"], x0)[2]
    f, g, _, res = rp.eval(state["z"], x0)
    info = dict(success=success, message=message, nit=len(hist), seconds=time.perf_counter() - t0, calls=calls,
                payload=float(x[0]), min_ineq=float(min(g)), trim_res=float(res), hist=hist)
    return x, info


def _best_feasible(info, tol_res=1e-2, tol_in=2e-3):
    """迭代历史里 (当前限值下) 可行的载荷最大的设计; 没有则返回 None."""
    best = None
    for row in info["hist"]:
        if row[3] < tol_res and row[2] > -tol_in and (best is None or row[1] > best[1]):
            best = row
    return np.array(best[4]) if best else None


def stage_factors(digest, n_max=MAX_TIGHTEN_STEPS):
    """过程约束限值的收紧序列: 从 "刚好让当前设计可行" 的放大倍数收到 1.0 (内缩限值). 起点已可行时只有 1.0 一级."""
    if not digest.get("ok"):
        return [1.0]
    over = max(digest["met"][k] / TIGHT[lim] for k, lim in INK.items())
    f0 = over * 1.03
    if f0 <= 1.06:                                  # 起点只有百分之几的越界: 直接在内缩限值上求解
        return [1.0]
    n = min(n_max, 2 + int(np.ceil(np.log(f0) / np.log(1.5))))     # 每级把越界幅度收到约三分之二
    return [float(v) for v in np.geomspace(f0, 1.0, n)]            # geomspace(f0, 1.0) 本身递减: 先松后紧, 末级为内缩限值


def violation(ev, x, tight=None, fixed=(), dt=0.5, dt_coast=5.0):
    """设计点对 (给内缩限值的) 过程约束的最大相对越界 (满足时为 0) 与评估摘要."""
    prob = Problem(ev, fixed=fixed, tight=tight, dt=dt, dt_coast=dt_coast)
    d = ev.run([np.asarray(x, float)], dt=dt, dt_coast=dt_coast)[0]
    if not d.get("ok"):
        return BIG, d
    return float(max(0.0, -min(prob.margins(d["segs"], x, d["tl"])))), d


def _best_iterate(ev, info, tight, fixed, dt, dt_coast, look=25):
    """某一阶段迭代历史里满足给定限值的载荷最大的迭代点 (没有则返回 None)."""
    for row in sorted(info["hist"], key=lambda r: -r[1])[:look]:
        if row[3] < 1e-2 and violation(ev, np.array(row[4]), tight=tight, fixed=fixed, dt=dt, dt_coast=dt_coast)[0] <= 1e-6:
            return np.array(row[4])
    return None


def solve(ev, x0, fixed=(), dt=0.5, dt_coast=5.0, maxiter=120, backoff=BACKOFF, backoff_iter=30, verbose=False, label="",
          trim_names=None, target=None, backoff_if_settled=False):
    """求解一个设计点: 选配平分量 -> 牛顿配平 -> 过程约束限值逐级收紧的外层 SLSQP -> 回退 -> 终态配平.

    每一级都从上一级的解出发; 起点配平失败 (残差远大于收敛阈值) 时直接返回, 不做外层优化 (调用方据此缩短延续步长).
    回退: 最后把限值再收紧 backoff 做一轮短迭代, 使数值残差 (1e-5 量级) 也落在内缩限值以内; 回退的终点不满足
    回退限值时, 在回退阶段 (其次主阶段) 的迭代历史里取满足限值的载荷最大的迭代点.
    target 给定时按它配平与判终端残差 (缺省为名义入轨点), 用于目标高度 / 倾角、容差角点的敏感性分析.
    backoff_if_settled: 主阶段终点还没收敛时不收紧限值, 改为按内缩限值再解一轮 (敏感性分析用, 起点离改动后的可行域远).
    缺省一律回退 —— 主流程的候选设计是按这条路径算出来的, 改它会让存档不再逐位可复现.
    返回 (x, 汇总字典: 配平分量及其条件数, 各阶段记录, 评估摘要).
    """
    lo, hi = np.array(design.bounds()).T
    x = np.clip(np.asarray(x0, float), lo, hi)             # 起点先夹进变量界
    cond = float("nan")
    if trim_names is None:
        trim_names, cond = choose_trim(ev, x, fixed, dt, dt_coast, target=target)
        if verbose:
            print("  [%s] 配平分量 %s, 雅可比条件数 %.1f" % (label, trim_names, cond), flush=True)
    x, res0, _ = trim(ev, x, names=trim_names, dt=dt, dt_coast=dt_coast, target=target)
    log = []
    tight_b = {k: v * (1.0 - backoff[k]) for k, v in TIGHT.items()} if backoff else TIGHT
    if res0 > 1.0:                                   # 起点配平失败: 外层优化没有意义
        return x, dict(trim_names=list(trim_names), trim_cond=cond, stages=log, trim_res0=res0, trim_res1=res0,
                       violation=BIG, digest=ev.run([x], dt=dt, dt_coast=dt_coast)[0], failed_start=True)

    def run(fac, maxiter_i, x_start, name):
        """fac 为限值放大倍数 (标量) 或各分量的回退比例 (字典)."""
        tight = {k: v * fac for k, v in TIGHT.items()} if np.isscalar(fac) else {k: v * (1.0 - fac[k]) for k, v in TIGHT.items()}
        rp = ReducedProblem(ev, fixed=fixed, tight=tight, dt=dt, dt_coast=dt_coast, trim_names=trim_names, target=target)
        x_out, info = solve_reduced(rp, x_start, maxiter=maxiter_i, verbose=verbose, label="%s %s" % (label, name))
        log.append(dict(stage=name, factor=(fac if np.isscalar(fac) else float(np.mean(list(fac.values())))),
                        success=info["success"], message=info["message"], nit=info["nit"], calls=info["calls"],
                        seconds=info["seconds"], payload=info["payload"], min_ineq=info["min_ineq"], trim_res=info["trim_res"]))
        if verbose:
            print("  [%s %s] 载荷=%.3f nit=%d %.1fs 终点: 配平残差 %.1e 最小裕度 %+.5f  %s" % (
                label, name, info["payload"], info["nit"], info["seconds"], info["trim_res"], info["min_ineq"],
                info["message"][:40]), flush=True)
        feas = _best_feasible(info)
        return x_out, info, (feas if feas is not None and (info["trim_res"] > 1e-2 or info["min_ineq"] < -2e-3) else None)

    info_main = None
    for fac in stage_factors(ev.run([x], dt=dt, dt_coast=dt_coast)[0]):
        x_new, info_main, feas = run(fac, maxiter, x, "限值x%.3f" % fac)
        x = feas if feas is not None else x_new
    if backoff:
        # backoff_if_settled: 主阶段终点还不可行时不收紧限值, 再按内缩限值续解一轮; 可行时才回退
        settled = (not backoff_if_settled) or (info_main is not None and info_main["trim_res"] < 1e-2
                                               and info_main["min_ineq"] >= -2e-3)
        x_b, info_b, _ = run(backoff if settled else 1.0, backoff_iter, x, "回退" if settled else "续解")
        tight_b = {k: v * (1.0 - backoff[k]) for k, v in TIGHT.items()} if settled else TIGHT
        if violation(ev, x_b, tight=tight_b, fixed=fixed, dt=dt, dt_coast=dt_coast)[0] <= 1e-6:
            x = x_b                               # 回退结果满足回退限值: 采用
        else:                                     # 回退没成功: 取迭代历史里满足限值的最好点, 再按越界量 / 载荷择优
            pick = None
            for info, lim in ((info_b, tight_b), (info_b, TIGHT), (info_main, TIGHT)):
                if info is not None:
                    pick = _best_iterate(ev, info, lim, fixed, dt, dt_coast)
                    if pick is not None:
                        break
            cands = [x, x_b] + ([pick] if pick is not None else [])
            scored = [(violation(ev, c, fixed=fixed, dt=dt, dt_coast=dt_coast)[0], -float(c[0]), k) for k, c in enumerate(cands)]
            x = cands[min(scored)[2]]
    x, res1, _ = trim(ev, x, names=trim_names, dt=dt, dt_coast=dt_coast, target=target)
    v_end, d_end = violation(ev, x, tight=tight_b, fixed=fixed, dt=dt, dt_coast=dt_coast)
    return x, dict(trim_names=list(trim_names), trim_cond=cond, stages=log, trim_res0=res0, trim_res1=res1,
                   violation=v_end, digest=d_end)


def solve_level(ev, x, tight, trim_names, fixed=(), maxiter=25, dt=0.5, dt_coast=5.0, target=None, verbose=False, label=""):
    """在给定的过程约束限值下从 x 出发做一轮外层优化 (内层配平), 不做起点的限值放宽, 也不做回退.

    限值延续 (analysis.resolved 的 ramp) 的中间各级用它: 起点只比这一级的限值略差, 直接在这一级限值上求解, 比先放宽再收紧稳
    (solve 对不满足限值的起点把全部限值按同一倍数放宽, 放宽后的外层优化会跑向另一族弹道, 后面收不回来).
    终点不可行时取迭代历史里满足这一级限值的载荷最大的点. 返回 (设计向量, 诊断字典).
    """
    rp = ReducedProblem(ev, fixed=fixed, tight=tight, dt=dt, dt_coast=dt_coast, trim_names=trim_names, target=target)
    x_out, info = solve_reduced(rp, np.asarray(x, float), maxiter=maxiter, verbose=verbose, label=label)
    feas = _best_feasible(info)
    return (feas if feas is not None else x_out), info


def residuals_of(digests, target=None):
    """一批评估摘要 -> 终端残差矩阵 (P, 4); 不完整的弹道记大数."""
    target = TARGET if target is None else target
    return np.array([residuals(d["endpoint"], target) if d.get("ok") else np.full(N_EQ, 1e3) for d in digests])


def batch_trim(ev, X, names, dt=0.5, dt_coast=5.0, tol=1e-4, max_iter=6, target=None):
    """对一批设计向量 (P × N) 同时做阻尼牛顿配平 (算法同 trim, 整批一起评估). 返回 (配平后的 X, 最大残差 (P,))."""
    X = np.array(X, float)
    idx = np.array([design.INDEX[n] for n in names])
    k = len(idx)
    h = np.array([design.SPEC[i][3] for i in idx]) * 5.0
    lo = np.array([design.SPEC[i][1] for i in idx])
    hi = np.array([design.SPEC[i][2] for i in idx])
    sc = np.array([design.SCALE[i] for i in idx])
    z = np.clip(X[:, idx], lo, hi)

    def resid(zz, rows):
        xs = []
        for row, zv in zip(rows, zz):
            x = X[row].copy()
            x[idx] = zv
            xs.append(x)
        return residuals_of(ev.run(xs, dt=dt, dt_coast=dt_coast), target)

    r = resid(z, np.arange(len(X)))
    best_z, best_r = z.copy(), np.max(np.abs(r), axis=1)
    mu, stall = np.full(len(X), 1e-3), np.zeros(len(X), int)
    for _ in range(max_iter):
        cur = np.max(np.abs(r), axis=1)
        act = np.where((cur > tol) & (stall < 2))[0]             # 已收敛、或连续两轮没有明显下降的个体退出
        if not len(act):
            break
        zz = np.repeat(z[act], 2 * k, axis=0)                          # 每个待配平个体 2k 个中心差分扰动
        jj = np.tile(np.repeat(np.arange(k), 2), len(act))
        zz[np.arange(len(zz)), jj] += np.tile([1.0, -1.0], k * len(act)) * h[jj]
        dev = resid(zz, np.repeat(act, 2 * k)).reshape(len(act), k, 2, 4)
        jac = ((dev[:, :, 0, :] - dev[:, :, 1, :]) / (2.0 * h)[None, :, None]).transpose(0, 2, 1) * sc[None, None, :]
        ra = r[act]
        jtj = jac.transpose(0, 2, 1) @ jac
        a = jtj + np.einsum("pi,ij->pij", mu[act][:, None] * np.diagonal(jtj, axis1=1, axis2=2) + 1e-12, np.eye(k))
        dz = np.linalg.solve(a, -(jac.transpose(0, 2, 1) @ ra[:, :, None]))[:, :, 0]
        lam = np.ones(len(act))
        for _try in range(5):                                            # 阻尼: 最大残差下降才接受, 否则步长减半
            zt = np.clip(z[act] + lam[:, None] * dz * sc, lo, hi)
            rt = resid(zt, act)
            better = np.max(np.abs(rt), axis=1) < np.max(np.abs(ra), axis=1)
            z[act[better]], r[act[better]] = zt[better], rt[better]
            act, ra, dz, lam = act[~better], ra[~better], dz[~better], lam[~better] * 0.5
            if not len(act):
                break
        new = np.max(np.abs(r), axis=1)
        stall = np.where(new > 0.99 * cur, stall + 1, 0)
        cur = new
        mu = np.where(cur <= best_r, np.maximum(mu / 3.0, 1e-9), np.minimum(mu * 10.0, 1e8))
        upd = cur < best_r
        best_z[upd], best_r[upd] = z[upd], cur[upd]
    out = X.copy()
    out[:, idx] = best_z
    return out, best_r


def differential_evolution(ev, x0, fixed=(), pop=30, gens=40, seed=42, verbose=False, trim_names=None):
    """差分进化交叉验证: 在 "内层配平 + 罚函数" 的适应度上做无梯度全局搜索, 检查延续求解得到的解是不是更好的弹道族.

    适应度 = -载荷/1000 + 100 * max(0, 配平残差 - 1e-3) + 10 * 越界裕度之和, 种群可以穿过不可行区.
    每一代的配平对整个种群批量进行. 随机种子固定, 结果可复现. 返回字典 (最优个体在细步长上重新配平并评估).
    """
    x0 = np.array(x0, float)
    if trim_names is None:                              # 缺省与单点求解一致: 按雅可比条件数自动选
        trim_names, cond = choose_trim(ev, x0, fixed)
    else:
        trim_names, cond = tuple(trim_names), float("nan")
    prob = Problem(ev, fixed=fixed, tight=TIGHT)
    outer = np.array([k for k in np.where(prob.free)[0] if design.NAMES[k] not in trim_names])
    lo = np.array([design.SPEC[i][1] for i in outer])
    hi = np.array([design.SPEC[i][2] for i in outer])
    z0 = x0[outer].copy()

    def fitness_pop(z):
        xx = np.tile(x0, (len(z), 1))
        xx[:, outer] = z
        xt, res = batch_trim(ev, xx, trim_names)
        d = ev.run([xt[i] for i in range(len(z))], dt=prob.dt, dt_coast=prob.dt_coast)
        return np.array([50.0 if not d[i].get("ok") else (
            -d[i]["payload"] / 1000.0 + 100.0 * max(0.0, res[i] - 1e-3)
            + 10.0 * float(np.sum(np.maximum(0.0, -prob.margins(d[i]["segs"], xt[i], d[i]["tl"]))))) for i in range(len(z))]), xt

    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    p = np.empty((pop, len(outer)))                                     # 六成起点附近 (0.05 倍量程), 四分之一中等 (0.15 倍), 其余全域
    for k in range(pop):
        if k % 5 < 3:
            p[k] = z0 + rng.normal(0.0, 0.05, len(z0)) * (hi - lo)
        elif k % 20 < 18:
            p[k] = z0 + rng.normal(0.0, 0.15, len(z0)) * (hi - lo)
        else:
            p[k] = rng.uniform(lo, hi)
    p = np.clip(p, lo, hi)
    p[0] = z0
    f, xt = fitness_pop(p)
    f0 = float(f[0])
    hist = []
    for gen in range(gens):
        trial = np.empty_like(p)
        for i in range(pop):
            a, b, c = rng.choice([j for j in range(pop) if j != i], 3, replace=False)
            mutant = np.clip(p[a] + rng.uniform(0.5, 1.0) * (p[b] - p[c]), lo, hi)
            mask = rng.random(len(outer)) < 0.9
            mask[rng.integers(len(outer))] = True
            trial[i] = np.where(mask, mutant, p[i])
        ft, xtt = fitness_pop(trial)
        better = ft <= f
        p[better], f[better], xt[better] = trial[better], ft[better], xtt[better]
        hist.append([gen + 1, float(f.min()), float(np.median(f)), int(np.sum(f < 0.0))])
        if verbose and (gen % 5 == 4 or gen == 0):
            print("  [差分进化]     第 %2d 代: 最优适应度 %.4f 中位 %.2f, 可行且配平收敛的个体 %d/%d, 累计 %.0fs" % (
                gen + 1, f.min(), np.median(f), int(np.sum(f < 0.0)), pop, time.perf_counter() - t0), flush=True)
    k = int(np.argmin(f))
    x, d = polish(ev, xt[k], trim_names, dt=0.1)
    from .evaluate import check
    ok, dev, viol = check(d)
    return dict(payload_fine=float(x[0]), feasible=bool(ok), violations=viol, seed_payload=float(x0[0]), seed_fitness=f0,
                best_fitness=float(f[k]), pop=pop, gens=gens, seconds=time.perf_counter() - t0, seed=seed,
                vector={n: float(x[i]) for n, i in design.INDEX.items()}, trim_names=list(trim_names), trim_cond=cond,
                met=d.get("met"), tl=d.get("tl"), hist=hist)


def polish(ev, x, trim_names, dt=0.1, target=None):
    """细步长定稿: 在 dt 上用同一组配平分量重新配平并评估, 返回 (x, 评估摘要)."""
    x, res, _ = trim(ev, x, names=trim_names, dt=dt, dt_coast=dt, tol=1e-4, target=target)
    return x, ev.run([x], dt=dt, dt_coast=dt)[0]


def describe(x, d, label=""):
    """打印摘要: 载荷、可行性、时序、峰值."""
    from .evaluate import check
    ok, dev, viol = check(d)
    tl, m = d.get("tl", {}), d.get("met", {})
    print("[%s] 载荷=%.3f kg 可行=%s%s t_f=%.2f 滑行=%.2f tb1=%.3f A0=%.4f" % (
        label, x[0], ok, "" if ok else " 越界:" + ",".join(viol), tl.get("tf", float("nan")), x[design.INDEX["tcoast"]],
        x[design.INDEX["tb1"]], x[design.INDEX["az"]]), flush=True)
    if d.get("ok"):
        print("     终端偏差 dh=%+.3f m dv=%+.5f m/s dgam=%+.6f deg dinc=%+.6f deg" % (
            dev["dh"], dev["dv"], dev["dgamma"], dev["dinc"]))
        print("     峰值 q=%.3f kPa alp=%.3f alp_tr=%.3f nx1=%.4f nx2=%.3f ny=%.4f rate=%.3f" % (
            m["qmax"] / 1e3, m["alp_max"], m["alp_tr"], m["nx1"], m["nx2"], m["nymax"], m["alp_rate"]))
        print("     事件 " + " ".join("%s=%.1fs/%.0fkm/%.0f" % (e[0][:4], e[1], e[2] / 1e3, e[3]) for e in d["events"][1:]))
    else:
        print("     不完整:", d.get("reason"))
