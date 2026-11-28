"""风扰动鲁棒性 (赛题说明 2.2 节拓展模块 2): 三维风场剖面 (含切变与阵风) 与蒙特卡洛打靶.

数据包里没有风的数据. 这里的风场是申报的工程近似, 参数是模块顶部的常量, 不来自数据包, 也不是官方数据.

风剖面
------
把大气看成相对地球固连系流动的空气, 风速只随高度变化 (水平均匀、定常). 箭体沿弹道依次穿过各高度, 沿弹道看到的风就是 W(h(t)).
在当地东、北、天三个方向上
    W(h) = Ŵ(h) + W'(h) + W_g(h)
  Ŵ    分层平均风 (MEAN_PROFILE): 水平风速与吹向的方位角随高度, 垂直分量为 0. 取的是中纬度场风的气候平均量级.
  W'   随机扰动: 每 KNOT_STEP 一个节点, 水平两个分量独立正态, 标准差 sigma(h) = SIG_FRAC * 平均风速 + SIG_FLOOR;
       相邻节点之间的斜率就是随机切变. 垂直分量的标准差 SIG_W.
  W_g  阵风: N_SLOT 个候选的 "1-cos" 离散阵风, 各以概率 P_GUST 出现, 中心高度、幅值、方向、全波长分别抽样.
  随机扰动与阵风自 TAPER_TOP 起线性收到 0 (86 km 处为 0): 那里气动关闭, 收到 0 是为了让攻角不出现人为的跳变.
风只在有大气的高度进入相对气流 (v_rel = v - omega_E x r - W), 进而改变动压、马赫数、攻角与气动力.

打靶
----
设计不变 (提交的程序表、时序与方位角), 每个样本抽一条风剖面, 用粗步长积分, 统计入轨偏差与约束越界. 第 k 个样本的随机数来自
np.random.default_rng([SEED, k]), 是与优化器无关的独立通道, 任何一个样本都可以单独重放. 约束峰值按 0.5 s 采样的弹道逐点取
(与独立校验器按 traj 表列核验的口径相同).

低速段的攻角: 箭体速度还小的时候, 几米每秒的风就对应很大的攻角 (上升速度 30 m/s 时 5 m/s 的横风是 9.5 度), 而那里的动压不到
限值的 1%, 攻角没有工程意义. 所以攻角与攻角变化率从空速 (不计风) 达到 V_GATE 起统计; 不设起算速度的全程口径也一并给出.

两组样本: "全额风" (平均风 + 随机扰动 + 阵风) 与 "只含随机部分" (去掉平均风). 后者相当于发射前按平均风做了风修正之后剩下的散布
(一阶近似: 没有重新设计带风的程序, 只是把可预测的平均风从扰动里去掉).
"""
import math

import numpy as np

from . import design
from .atmosphere import H_CUT
from .simulate import A_ALP, A_H, A_MA, A_NX, A_NY, A_Q

# ---------------- 申报的风场参数 (工程近似; 数据包里没有风的数据) ----------------
MEAN_PROFILE = (            # (高度 km, 水平平均风速 m/s, 吹向的方位角 deg): 对流层顶急流为主峰, 平流层中上部为次峰
    (0.0, 4.0, 110.0), (2.0, 7.0, 105.0), (5.0, 14.0, 95.0), (8.0, 24.0, 90.0), (11.0, 30.0, 90.0), (14.0, 26.0, 90.0),
    (18.0, 20.0, 88.0), (22.0, 16.0, 86.0), (26.0, 16.0, 85.0), (30.0, 19.0, 85.0), (34.0, 20.0, 85.0), (40.0, 15.0, 85.0),
    (50.0, 10.0, 85.0), (60.0, 7.0, 85.0), (70.0, 5.0, 85.0), (80.0, 3.0, 85.0), (H_CUT / 1e3, 0.0, 85.0))
KNOT_STEP = 4.0                     # km, 随机扰动的节点间距 (相邻节点之间的斜率就是随机切变)
SIG_FRAC, SIG_FLOOR = 0.35, 2.0     # 水平随机分量的标准差 sigma(h) = SIG_FRAC * 平均风速 + SIG_FLOOR (m/s)
SIG_W = 0.8                        # m/s, 垂直随机分量的标准差
N_SLOT, P_GUST = 16, 0.75          # 阵风: N_SLOT 个候选, 各以概率 P_GUST 出现 (平均 12 个)
GUST_TOP = 70.0                    # km, 阵风中心高度的抽样上限
GUST_SIGMA, GUST_W_SIGMA = 5.0, 1.5    # m/s, 阵风水平幅值 (半正态) 与垂直幅值 (正态) 的尺度
GUST_LEN = (0.4, 1.0)              # km, 阵风全波长 (1-cos 形) 的抽样范围
TAPER_TOP = 60.0                   # km, 随机扰动与阵风从这里起线性收到 0 (86 km 处为 0)
GRID_STEP = 10.0                   # m, 风剖面的离散间隔

# ---------------- 打靶设置 ----------------
SEED, N_MC = 42, 1000              # 种子与样本数; 第 k 个样本用 default_rng([SEED, k])
DT, DT_COAST, RECORD = 0.5, 5.0, 0.5   # 积分步长 s (与优化阶段相同), 采样间隔 s (与交付的 traj 表相同)
V_GATE = 100.0                     # m/s, 攻角与攻角变化率从这个空速 (不计风) 起统计
DT_RECHECK = 0.25                  # s, 对入轨高度偏差最大的 1% 样本再用这个步长复核
STAT_H = (0.0, 2.0, 5.0, 10.0, 11.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 80.0)     # km, 风速统计的高度
N_EXAMPLE = 5                      # 存下前几个样本的剖面, 画图用
KEYS = ("dh", "dv", "dgamma", "dinc")
CONS = ("qmax", "alp_tr", "alp_atm", "alp_vac", "alp_max", "nx1", "nx2", "nymax", "alp_rate")     # 约束峰值 (攻角类自空速 V_GATE 起统计)
LIMIT_OF = dict(qmax="qmax", alp_tr="alp_tr", alp_atm="alp_max", alp_vac="alp_max", alp_max="alp_max", nx1="nx1", nx2="nx2",
                nymax="nymax", alp_rate="alp_rate", alp_all="alp_max", alp_rate_all="alp_rate")     # 各峰值对应的限值 (攻角拆成大气段、真空段)


def _taper(h):
    """随机扰动与阵风在 60 km 以上的收缩因子."""
    return np.clip((H_CUT - np.asarray(h, float)) / (H_CUT - TAPER_TOP * 1e3), 0.0, 1.0)


class WindProfile:
    """一条三维风剖面: 当地东 (u)、北 (v)、天 (w) 三个分量在等间隔高度网格上的取值 (m/s). 可调用: wind(t, x, y, z) -> 惯性系分量."""

    def __init__(self, re, h, u, v, w):
        self._re, self._step, self._n, self._top = float(re), float(h[1] - h[0]), len(h), float(h[-1])
        self._u, self._v, self._w = u.tolist(), v.tolist(), w.tolist()      # 积分器里逐次查表用列表
        self.h, self.u, self.v, self.w = h, u, v, w                          # 数组: 画图与统计用

    @staticmethod
    def grid():
        return np.linspace(0.0, H_CUT, int(round(H_CUT / GRID_STEP)) + 1)

    @staticmethod
    def mean_parts(h):
        """分层平均风在高度 h 上的 (东, 北) 分量."""
        tab = np.array(MEAN_PROFILE)
        hm = tab[:, 0] * 1e3
        speed, az = np.interp(h, hm, tab[:, 1]), np.radians(np.interp(h, hm, tab[:, 2]))
        return speed * np.sin(az), speed * np.cos(az)

    @classmethod
    def mean(cls, re):
        """只有平均风的剖面 (确定性)."""
        h = cls.grid()
        u, v = cls.mean_parts(h)
        return cls(re, h, u, v, np.zeros_like(h))

    def without_mean(self):
        """同一条剖面的随机部分 (去掉平均风)."""
        um, vm = self.mean_parts(self.h)
        return WindProfile(self._re, self.h, self.u - um, self.v - vm, self.w)

    @classmethod
    def sample(cls, rng, re):
        """抽一条风剖面: 平均风 + 随机扰动 + 阵风."""
        h = cls.grid()
        um, vm = cls.mean_parts(h)
        tab = np.array(MEAN_PROFILE)
        knots = np.arange(0.0, H_CUT, KNOT_STEP * 1e3)
        sig = SIG_FRAC * np.interp(knots, tab[:, 0] * 1e3, tab[:, 1]) + SIG_FLOOR     # 节点处水平分量的标准差
        tp = _taper(h)
        u = um + np.interp(h, knots, rng.normal(0.0, sig)) * tp
        v = vm + np.interp(h, knots, rng.normal(0.0, sig)) * tp
        w = np.interp(h, knots, rng.normal(0.0, SIG_W, len(knots))) * tp
        for _ in range(N_SLOT):                           # 阵风: 中心高度在 [0, GUST_TOP] 内均匀, "1-cos" 形
            if rng.random() >= P_GUST:
                continue
            hc, length = rng.uniform(0.0, GUST_TOP * 1e3), rng.uniform(GUST_LEN[0], GUST_LEN[1]) * 1e3
            amp, ang, amp_w = abs(rng.normal(0.0, GUST_SIGMA)), rng.uniform(0.0, 2.0 * math.pi), rng.normal(0.0, GUST_W_SIGMA)
            s = (h - (hc - 0.5 * length)) / length
            shape = np.where((s >= 0.0) & (s <= 1.0), 0.5 * (1.0 - np.cos(2.0 * math.pi * s)), 0.0)
            u = u + (amp * math.sin(ang)) * shape * tp
            v = v + (amp * math.cos(ang)) * shape * tp
            w = w + amp_w * shape * tp
        return cls(re, h, u, v, w)

    def at(self, h):
        """高度 h (m) 处的 (东, 北, 天) 分量."""
        if h >= self._top:
            return 0.0, 0.0, 0.0
        s = (h if h > 0.0 else 0.0) / self._step
        i = int(s)
        if i >= self._n - 1:
            i, s = self._n - 2, float(self._n - 1)
        f = s - i
        return (self._u[i] + f * (self._u[i + 1] - self._u[i]), self._v[i] + f * (self._v[i + 1] - self._v[i]),
                self._w[i] + f * (self._w[i + 1] - self._w[i]))

    def __call__(self, t, x, y, z):
        """积分器的风回调: 位置 (x, y, z) 处的风速在惯性系中的分量."""
        rn = math.sqrt(x * x + y * y + z * z)
        u, v, w = self.at(rn - self._re)
        ux, uy, uz = x / rn, y / rn, z / rn                 # 当地天顶方向
        en = math.sqrt(ux * ux + uy * uy)
        ex, ey = -uy / en, ux / en                          # 当地正东 = 自转轴 x 天顶
        nx, ny, nz = -uz * ey, uz * ex, ux * ey - uy * ex    # 当地正北 = 天顶 x 正东
        return u * ex + v * nx + w * ux, u * ey + v * ny + w * uy, v * nz + w * uz

    def eci(self, r):
        """位置数组 r (..., 3) 处的风速在惯性系中的分量 (..., 3), 向量化."""
        r = np.asarray(r, float)
        up = r / np.linalg.norm(r, axis=-1, keepdims=True)
        east = np.cross([0.0, 0.0, 1.0], up)
        east = east / np.linalg.norm(east, axis=-1, keepdims=True)
        north = np.cross(up, east)
        h = np.linalg.norm(r, axis=-1) - self._re
        u, v, w = (np.interp(h, self.h, a, right=0.0) for a in (self.u, self.v, self.w))
        return u[..., None] * east + v[..., None] * north + w[..., None] * up

    def max_shear(self):
        """水平风随高度的最大变化率 (m/s 每 km)."""
        return float(np.max(np.abs(np.diff(np.hypot(self.u, self.v)))) * 1e3 / GRID_STEP)


def track_frame(r, v, omega):
    """弹道在状态 (r, v) 处的顺航向与侧向单位矢 (惯性系, 可向量化): 顺航向取相对速度 (不计风) 的水平投影, 侧向 = 天顶 x 顺航向 (航向左侧)."""
    r, v = np.asarray(r, float), np.asarray(v, float)
    up = r / np.linalg.norm(r, axis=-1, keepdims=True)
    a = v - np.cross([0.0, 0.0, omega], r)
    a = a - np.sum(a * up, axis=-1, keepdims=True) * up
    nrm = np.linalg.norm(a, axis=-1, keepdims=True)
    has = nrm > 1e-9
    a = np.where(has, a / np.where(has, nrm, 1.0), 0.0)     # 起飞瞬间速度为零, 航向无定义: 取零矢 (分解出的风分量为 0)
    return a, np.cross(up, a)


def flight_peaks(res, R, rule, gate):
    """一条弹道的约束峰值与几个时刻: 按 0.5 s 采样的逐点取 (与独立校验器按 traj 表列核验的口径相同).

    攻角与攻角变化率各给两个口径: 自空速 (不计风) 达到 gate 起统计的 (alp_*, alp_rate) 与全程的 (alp_all, alp_rate_all).
    攻角还按高度拆成大气段 (alp_atm, 86 km 以下) 与真空段 (alp_vac): 限值同为 8 度, 但前者是气动载荷, 后者只是推力方向与速度的夹角.
    """
    t, y, aux, eng = res.t, res.y, res.aux, np.array(res.eng)
    uniq = np.concatenate([[True], np.diff(t) > 0.0])        # 抛离质量的事件处同一时刻两行, 只取一行
    ma, alp, q = aux[:, A_MA], aux[:, A_ALP], aux[:, A_Q]
    v_own = np.linalg.norm(y[:, 3:6] - np.cross([0.0, 0.0, R.omega], y[:, :3]), axis=1)    # 空速 (不计风)
    fast, atm = v_own >= gate, aux[:, A_H] < H_CUT
    tr = (ma >= rule["ma_tr"][0]) & (ma <= rule["ma_tr"][1])
    rate = np.abs(np.diff(alp[uniq])) / np.diff(t[uniq])
    rate_fast = rate[fast[uniq][1:]]

    def peak(mask):
        return (int(np.argmax(np.where(mask, alp, -1.0))) if mask.any() else None)

    k_q, k_tr, k_atm, k_vac, k_all = int(np.argmax(q)), peak(tr), peak(fast & atm), peak(~atm), int(np.argmax(alp))

    def val(k):
        return float(alp[k]) if k is not None else 0.0

    return dict(qmax=float(q[k_q]), alp_tr=val(k_tr), alp_atm=val(k_atm), alp_vac=val(k_vac),
                alp_max=max(val(k_atm), val(k_vac)), nx1=float(aux[eng == 1, A_NX].max()), nx2=float(aux[eng == 2, A_NX].max()),
                nymax=float(np.abs(aux[:, A_NY]).max()), alp_rate=float(rate_fast.max()) if len(rate_fast) else 0.0,
                alp_all=float(alp[k_all]), alp_rate_all=float(rate.max()),
                t_qmax=float(t[k_q]), t_alp_tr=float(t[k_tr]) if k_tr is not None else 0.0, t_alp_atm=float(t[k_atm]) if k_atm is not None else 0.0,
                t_alp_vac=float(t[k_vac]) if k_vac is not None else 0.0, t_alp_all=float(t[k_all]), h_alp_tr=float(aux[k_tr, A_H]) if k_tr is not None else 0.0)


def _dev(a):
    """偏差样本 -> 均值、标准差、绝对值的 95% / 99% 分位与最大值."""
    a = np.asarray(a, float)
    ab = np.abs(a)
    return dict(mean=float(a.mean()), std=float(a.std(ddof=1)), min=float(a.min()), max=float(a.max()),
                p95=float(np.quantile(ab, 0.95)), p99=float(np.quantile(ab, 0.99)), max_abs=float(ab.max()))


def _viol(v, limit, nominal):
    """各样本的峰值 -> 越界概率、最大越界量、峰值的分位数."""
    v = np.asarray(v, float)
    over = v > limit
    return dict(limit=float(limit), nominal=float(nominal), p_violation=float(over.mean()), n_violation=int(over.sum()),
                min=float(v.min()), p01=float(np.quantile(v, 0.01)), p50=float(np.quantile(v, 0.5)), p95=float(np.quantile(v, 0.95)),
                p99=float(np.quantile(v, 0.99)), max=float(v.max()),
                max_excess=float((v - limit).max()), max_excess_pct=float(100.0 * (v.max() / limit - 1.0)))


def monte_carlo(sim, x, rule, n=N_MC, seed=SEED, dt=DT, dt_coast=DT_COAST, record=RECORD, gate=V_GATE, recheck_dt=DT_RECHECK):
    """蒙特卡洛打靶 (设计不变) -> 可写成 JSON 的统计字典.

    rule: 过程约束限值 (键同评估摘要的 met) 加终端容差 dh / dv / dgamma / dinc, 取自数据包的 constraints.txt.
    """
    R = sim.R
    x = np.asarray(x, float)
    prog, mpl, az = design.to_program(x), float(x[0]), float(x[1])

    def fly(wind=None, step=dt, coast=dt_coast):
        return sim.fly(prog, mpl, az, dt=step, dt_coast=coast, record=record, wind=wind)

    nom = fly()
    e0 = np.array(nom.endpoint())
    p0 = flight_peaks(nom, R, rule, gate)
    res_m = fly(WindProfile.mean(R.re))                     # 只有平均风 (确定性)
    pm = flight_peaks(res_m, R, rule, gate)

    # 名义弹道上动压峰与跨声速攻角峰两个时刻: 把各样本在该处的风分解成顺航向 (正 = 顺风) 与侧向分量
    tr = (nom.aux[:, A_MA] >= rule["ma_tr"][0]) & (nom.aux[:, A_MA] <= rule["ma_tr"][1])
    key = {}
    for name, j in (("qmax", int(np.argmax(nom.aux[:, A_Q]))), ("alp_tr", int(np.argmax(np.where(tr, nom.aux[:, A_ALP], -1.0))))):
        along, cross = track_frame(nom.y[j, :3], nom.y[j, 3:6], R.omega)
        key[name] = dict(j=j, t=float(nom.t[j]), h=float(nom.aux[j, A_H]), ma=float(nom.aux[j, A_MA]),
                         v_air=float(np.linalg.norm(nom.y[j, 3:6] - np.cross([0.0, 0.0, R.omega], nom.y[j, :3]))), along=along, cross=cross)
    in_atm = nom.aux[:, A_H] < H_CUT                         # 沿程风的统计只做有大气的一段
    along_rows, cross_rows = track_frame(nom.y[in_atm, :3], nom.y[in_atm, 3:6], R.omega)
    grid = WindProfile.grid()
    g1, g2, gmax = np.zeros_like(grid), np.zeros_like(grid), np.zeros_like(grid)     # 网格上水平风速的和、平方和、最大值
    jh = [int(np.argmin(np.abs(grid - h))) for h in np.array(STAT_H) * 1e3]
    s1, s2 = np.zeros((int(in_atm.sum()), 2)), np.zeros((int(in_atm.sum()), 2))       # 沿程风的顺航向、侧向分量
    wspd, wvert, shear = [], [], []
    along_k, cross_k = {k: [] for k in key}, {k: [] for k in key}
    dev, pk, sid = dict(full=[], random=[]), dict(full=[], random=[]), dict(full=[], random=[])     # 偏差、峰值、样本序号
    examples, failed = [], []
    prof_mean = WindProfile.mean(R.re)
    for k in range(n):
        prof = WindProfile.sample(np.random.default_rng([seed, k]), R.re)
        if k < N_EXAMPLE:
            examples.append(np.stack([prof.u[::10], prof.v[::10], prof.w[::10]]))
        spd = np.hypot(prof.u, prof.v)
        g1, g2, gmax = g1 + spd, g2 + spd * spd, np.maximum(gmax, spd)
        wspd.append(spd[jh])
        wvert.append(prof.w[jh])
        shear.append(prof.max_shear())
        wv = prof.eci(nom.y[in_atm, :3])
        a1, c1 = np.sum(wv * along_rows, axis=1), np.sum(wv * cross_rows, axis=1)
        s1[:, 0], s1[:, 1], s2[:, 0], s2[:, 1] = s1[:, 0] + a1, s1[:, 1] + c1, s2[:, 0] + a1 * a1, s2[:, 1] + c1 * c1
        for name, kk in key.items():
            along_k[name].append(a1[kk["j"]])
            cross_k[name].append(c1[kk["j"]])
        for case, p in (("full", prof), ("random", prof.without_mean())):
            r = fly(p)
            if not r.ok:
                failed.append([case, k, r.reason])
                continue
            dev[case].append([float(z) for z in np.array(r.endpoint()) - e0])
            pk[case].append(flight_peaks(r, R, rule, gate))
            sid[case].append(k)

    tol = np.array([rule["dh"], rule["dv"], rule["dgamma"], rule["dinc"]])

    def case_stats(case):
        d = np.array(dev[case]) if dev[case] else np.zeros((0, 4))
        P = {c: np.array([p[c] for p in pk[case]]) for c in pk[case][0]} if pk[case] else {}
        inside = np.all(np.abs(d) <= tol, axis=1) if len(d) else np.zeros(0, bool)
        return dict(n=len(d), dispersion={k: _dev(d[:, i]) for i, k in enumerate(KEYS)},
                    constraints={c: _viol(P[c], rule[LIMIT_OF[c]], p0[c]) for c in CONS},
                    all_flight={c: _viol(P[c], rule[LIMIT_OF[c]], p0[c]) for c in ("alp_all", "alp_rate_all")},
                    peak_time={k: (_dev([p["t_" + k] for p in pk[case]]) if pk[case] else None) for k in ("alp_tr", "alp_atm", "alp_vac", "alp_all")},
                    within_box=float(inside.mean()) if len(d) else None, n_within=int(inside.sum()), samples=dev[case])

    # 步长复核: 入轨高度偏差最大的 1% 样本 (全额风) 用更小的步长重算, 看偏差改变了多少
    dh = np.array([s[0] for s in dev["full"]])
    idx = [sid["full"][int(i)] for i in np.where(np.abs(dh) >= np.quantile(np.abs(dh), 0.99))[0]] if len(dh) else []
    pos = {k: i for i, k in enumerate(sid["full"])}
    shift = np.array(fly(step=recheck_dt, coast=recheck_dt).endpoint()) - e0     # 名义弹道自身随步长的变化 (从偏差里扣掉)
    change = np.zeros((len(idx), 4))
    for row, i in enumerate(idx):
        r1 = fly(WindProfile.sample(np.random.default_rng([seed, i]), R.re), step=recheck_dt, coast=recheck_dt)
        change[row] = (np.array(r1.endpoint()) - e0 - shift) - np.array(dev["full"][pos[i]])
    std_full = np.std(np.array(dev["full"]), axis=0, ddof=1) if len(dh) else np.zeros(4)
    fine_m = np.array(fly(prof_mean, step=recheck_dt, coast=recheck_dt).endpoint()) - e0 - shift

    wm = prof_mean.eci(nom.y[in_atm, :3])
    am, cm = np.sum(wm * along_rows, axis=1), np.sum(wm * cross_rows, axis=1)
    wm_k = prof_mean.eci(nom.y[[kk["j"] for kk in key.values()], :3])

    def band(s_1, s_2):
        mean = s_1 / n
        return mean, np.sqrt(np.maximum(s_2 / n - mean * mean, 0.0))

    along_mean, along_std = band(s1[:, 0], s2[:, 0])
    cross_mean, cross_std = band(s1[:, 1], s2[:, 1])
    spd_mean, spd_std = band(g1, g2)
    return dict(
        design=dict(payload_fine=mpl, az=az, tf=float(nom.tl["tf"])),
        model=dict(seed=seed, n=n, dt=dt, dt_coast=dt_coast, record=record, gate_vair=gate, dt_recheck=recheck_dt,
                   mean_profile=[list(r) for r in MEAN_PROFILE], knot_step_km=KNOT_STEP, sig_frac=SIG_FRAC, sig_floor=SIG_FLOOR, sig_w=SIG_W,
                   n_slot=N_SLOT, p_gust=P_GUST, gust_top_km=GUST_TOP, gust_sigma=GUST_SIGMA, gust_w_sigma=GUST_W_SIGMA,
                   gust_len_km=list(GUST_LEN), taper_top_km=TAPER_TOP, grid_step_m=GRID_STEP),
        tolerance=dict(dh=rule["dh"], dv=rule["dv"], dgamma=rule["dgamma"], dinc=rule["dinc"], **{c: rule[LIMIT_OF[c]] for c in CONS}),
        nominal=dict(endpoint=[float(z) for z in e0], peaks=p0),
        mean_only=dict(dev={k: float(v) for k, v in zip(KEYS, np.array(res_m.endpoint()) - e0)},
                       dev_fine={k: float(v) for k, v in zip(KEYS, fine_m)}, peaks=pm),
        cases=dict(full=case_stats("full"), random=case_stats("random")),
        wind=dict(stat_h_km=list(STAT_H), speed=_table(np.array(wspd)), vertical=_table(np.array(wvert)), max_shear=_dev(shear),
                  profile_grid_km=(grid[::10] / 1e3).tolist(), speed_mean=spd_mean[::10].tolist(), speed_std=spd_std[::10].tolist(),
                  speed_max=gmax[::10].tolist(), examples=[[a.tolist() for a in e] for e in examples],
                  track_t=nom.t[in_atm].tolist(), track_h=nom.aux[in_atm, A_H].tolist(),
                  along_mean=along_mean.tolist(), along_std=along_std.tolist(), along_mean_only=am.tolist(),
                  cross_mean=cross_mean.tolist(), cross_std=cross_std.tolist(), cross_mean_only=cm.tolist(),
                  key_times={name: dict(t=kk["t"], h=kk["h"], ma=kk["ma"], v_air=kk["v_air"], along=_dev(along_k[name]), cross=_dev(cross_k[name]),
                                        along_mean_only=float(np.dot(wm_k[i], kk["along"])), cross_mean_only=float(np.dot(wm_k[i], kk["cross"])))
                              for i, (name, kk) in enumerate(key.items())}),
        step_check=dict(n=len(idx), dt=recheck_dt, nominal_shift={k: float(v) for k, v in zip(KEYS, shift)},
                        max_change={k: float(v) for k, v in zip(KEYS, np.max(np.abs(change), axis=0) if len(idx) else np.zeros(4))},
                        max_change_over_std={k: float(v) for k, v in zip(KEYS, np.max(np.abs(change), axis=0) / std_full if len(idx) else np.zeros(4))}),
        failed=failed)


def _table(a):
    """各高度上的样本 -> 均值、标准差、95% 分位、最大值 (每个高度一项)."""
    a = np.asarray(a, float)
    if not len(a):
        return dict(mean=[], std=[], p95=[], max=[])
    return dict(mean=a.mean(axis=0).tolist(), std=a.std(axis=0, ddof=1).tolist(), p95=np.quantile(a, 0.95, axis=0).tolist(), max=a.max(axis=0).tolist())
