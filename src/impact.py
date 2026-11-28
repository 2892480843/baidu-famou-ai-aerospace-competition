"""分离体落点 (赛题说明 2.2 节拓展模块 4): 一子级分离后的弹道、落点位置与散布.

一子级在级间分离时刻 (一级关机后 4 s) 被抛离, 之后是无动力的自由飞行体: 出了大气只有引力, 再入后受阻力. 起始状态取自交付弹道的
分离事件 (位置、速度与 traj 表同一行), 质量取数据包的一级分离抛离质量.

气动口径 (申报)
----------------
数据包只给了全箭 (带整流罩) 的气动表, 没有分离后一级的升阻特性. 这里给出四种口径, 把落点夹在一个区间里:
  无气动 (vacuum)       只有引力. 这是落点距离的严格上界: 阻力只会让箭体减速.
  零攻角 (alpha0)       阻力系数取全箭表的 c_x(Ma, 0), 参考面积取全箭的 S_ref: 全箭表能给出的最小阻力.
  攻角 12 度 (alpha12)  阻力系数取全箭表的 c_x(Ma, 12 度) (表的钳位值): 全箭表能给出的最大阻力, 近似大攻角飞行.
  翻滚等效 (tumbling)   一级离体后翻滚, 平均迎风面积取凸体在随机取向下的投影面积 (总表面积的四分之一), 阻力系数取常数 C_D_ROLL.
                        级长 L_STAGE 数据包没有给, 是按可用推进剂的体积与箭体直径估的.
四种口径都不计升力 (轴对称箭体翻滚时平均升力为零, 零攻角时没有升力), 阻力沿相对气流速度的反方向, 不计风.

数值
----
RK4 定步长积分 (引力为中心引力, 大气与气动表用正式模型的同一个模块): 86 km 以上 2 s, 30~86 km 0.25 s, 30 km 以下 0.05 s
(减速最剧烈的一段), 落地点 (高度为 0) 在步内二分定位. 86 km 以上是无摄动的开普勒运动, kepler_impact 给出无气动落点的解析解,
用来核对积分器 (单元测试), 结果里也报告两者的差.

散布: 对分离时刻的位置、速度加申报的高斯误差 (每个惯性系分量的 3σ 分别为 SIGMA_POS_3S 米、SIGMA_VEL_3S 米每秒), 每种口径打
N_MC 个样本, 在标称落点处的地面坐标系 (落地速度的水平投影方向为纵向) 里统计. 第 k 个样本的随机数来自
np.random.default_rng([SEED, k]), 与风扰动打靶、优化器都无关.

海陆: 给出 load_land / is_land, 用随代码附带的海岸线数据 (Natural Earth, 公有领域) 判断经纬度是否在陆地上; 没有数据时不报海陆.
"""
import csv
import math
from pathlib import Path

import numpy as np

from . import design
from . import geometry as geo
from .atmosphere import H_CUT

# ---------------- 申报的参数 (数据包里没有分离后一级的气动与几何数据) ----------------
L_STAGE = 25.0                     # m, 一级级长: 按可用推进剂 340 t、混合推进剂密度约 830 kg/m^3 (液氧甲烷) 与箭体直径估的
C_D_ROLL = 1.1                     # 翻滚箭体的平均阻力系数
SIGMA_POS_3S, SIGMA_VEL_3S = 100.0, 1.0    # m, m/s: 分离时刻位置、速度的 3σ 误差 (每个惯性系分量独立正态)
N_MC, SEED = 500, 42
DT_SPACE, DT_AIR, DT_LOW, H_LOW = 2.0, 0.25, 0.05, 30e3   # 积分步长 s: 86 km 以上 / 30~86 km / 30 km 以下
T_MAX = 20000.0                    # s, 落地之前的积分时限 (超过即报错)
WGS84_A, WGS84_F = 6378137.0, 1.0 / 298.257223563
MODES = ("vacuum", "alpha0", "alpha12", "tumbling")
MODE_CN = dict(vacuum="无气动", alpha0="零攻角", alpha12="攻角 12 度", tumbling="翻滚等效")
COASTLINE = Path(__file__).resolve().parents[1] / "assets" / "coastline_east_asia.csv"
COVERAGE = (115.0, 133.0, 33.0, 46.0)          # 海岸线数据覆盖的经纬度范围 (东经下限、上限, 北纬下限、上限), 须与 scripts/fetch_coastline.py 一致


def drag_area(mode, R, aero):
    """各口径的阻力系数 x 参考面积 (m^2), 写成马赫数的函数."""
    if mode == "vacuum":
        return lambda ma: 0.0
    if mode == "alpha0":
        return lambda ma: aero(ma, 0.0)[0] * R.sref
    if mode == "alpha12":
        return lambda ma: aero(ma, aero.al[-1])[0] * R.sref
    if mode == "tumbling":                                # 圆柱: 侧面积 π D L 加两个端面, 直径由参考面积反推
        d = math.sqrt(4.0 * R.sref / math.pi)
        return lambda ma: C_D_ROLL * (math.pi * d * L_STAGE + 2.0 * R.sref) / 4.0
    raise ValueError("未知的气动口径: %r" % mode)


def geodetic(r, t, omega):
    """地心惯性系位置 -> (地理经度, 地心纬度, 大地纬度), 单位度. 经纬度在地球固连系里 (式 D-6); 大地纬度按 WGS84 椭球由地心纬度换算."""
    lon, lat = (float(a[0]) for a in geo.subpoint(np.asarray(r, float)[None, :], np.array([t]), omega))
    x, y, z = (float(a) for a in r)
    p, a, f = math.hypot(x, y), WGS84_A, WGS84_F
    e2, b = f * (2.0 - f), a * (1.0 - f)
    th = math.atan2(z * a, p * b)
    return lon, lat, math.degrees(math.atan2(z + e2 / (1.0 - e2) * b * math.sin(th) ** 3, p - e2 * a * math.cos(th) ** 3))


def bearing(lat0, lon0, lat, lon):
    """从 (lat0, lon0) 到 (lat, lon) 的初始航向 (自正北顺时针, 度)."""
    p0, p1, dl = map(math.radians, (lat0, lat, lon - lon0))
    return math.degrees(math.atan2(math.sin(dl) * math.cos(p1), math.cos(p0) * math.sin(p1) - math.sin(p0) * math.cos(p1) * math.cos(dl))) % 360.0


class Body:
    """分离后的一子级: 质量、气动口径与积分设置. fly() 从分离状态积分到落地."""

    def __init__(self, R, atm, aero, mode, mass):
        self.R, self.atm, self.mode, self.mass = R, atm, mode, float(mass)
        self.ca = drag_area(mode, R, aero)
        self.ma_lo, self.ma_hi = aero.ma[0], aero.ma[-1]      # 气动表的马赫数范围, 出界时钳位 (与全箭模型一致)

    def loads(self, r, v):
        """相对气流的 (动压 Pa, 马赫数, 阻力减速度 m/s^2); 86 km 以上都是 0."""
        rn = math.sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2])
        if rn - self.R.re >= H_CUT:
            return 0.0, 0.0, 0.0
        om = self.R.omega
        wx, wy, wz = v[0] + om * r[1], v[1] - om * r[0], v[2]
        vr = math.sqrt(wx * wx + wy * wy + wz * wz)
        rho, sound, _ = self.atm.at(rn - self.R.re)
        q = 0.5 * rho * vr * vr
        ma = min(max(vr / sound, self.ma_lo), self.ma_hi)
        return q, ma, q * self.ca(ma) / self.mass

    def accel(self, r, v):
        """加速度 (惯性系): 中心引力加阻力."""
        rn = math.sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2])
        k = -self.R.mu / rn ** 3
        a = [k * r[0], k * r[1], k * r[2]]
        if rn - self.R.re < H_CUT:
            om = self.R.omega
            wx, wy, wz = v[0] + om * r[1], v[1] - om * r[0], v[2]
            vr = math.sqrt(wx * wx + wy * wy + wz * wz)
            if vr > 0.0:
                rho, sound, _ = self.atm.at(rn - self.R.re)
                kd = 0.5 * rho * vr * self.ca(min(max(vr / sound, self.ma_lo), self.ma_hi)) / self.mass
                a = [a[0] - kd * wx, a[1] - kd * wy, a[2] - kd * wz]
        return a

    def step(self, r, v, h):
        """一步 RK4."""
        k1 = self.accel(r, v)
        v2 = [v[i] + 0.5 * h * k1[i] for i in range(3)]
        k2 = self.accel([r[i] + 0.5 * h * v[i] for i in range(3)], v2)
        v3 = [v[i] + 0.5 * h * k2[i] for i in range(3)]
        k3 = self.accel([r[i] + 0.5 * h * v2[i] for i in range(3)], v3)
        v4 = [v[i] + h * k3[i] for i in range(3)]
        k4 = self.accel([r[i] + h * v3[i] for i in range(3)], v4)
        c = h / 6.0
        return ([r[i] + c * (v[i] + 2.0 * v2[i] + 2.0 * v3[i] + v4[i]) for i in range(3)],
                [v[i] + c * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(3)])

    def advance(self, state, duration, dt):
        """从 state 积分一段固定的时长 duration (约 dt 的整数步, 不查地面) -> 这段时长末端的状态 [位置, 速度]."""
        n = max(1, int(round(duration / dt)))
        r, v = [float(z) for z in state[:3]], [float(z) for z in state[3:6]]
        for _ in range(n):
            r, v = self.step(r, v, duration / n)
        return r + v

    def fly(self, state, steps=(DT_SPACE, DT_AIR, DT_LOW), h_low=H_LOW):
        """从分离状态 (位置、速度, 惯性系) 积分到高度为 0. steps: 86 km 以上 / 30~86 km / 30 km 以下的步长."""
        re, t = self.R.re, 0.0
        r, v = [float(z) for z in state[:3]], [float(z) for z in state[3:6]]

        def alt(p):
            return math.sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) - re

        qmax = mamax = decmax = 0.0
        hmax = alt(r)
        while True:
            if t > T_MAX:
                raise RuntimeError("分离体在 %.0f s 内没有落地 (口径 %s)" % (T_MAX, MODE_CN[self.mode]))
            h = alt(r)
            h_step = steps[2] if h < h_low else (steps[1] if h < H_CUT else steps[0])
            rn, vn = self.step(r, v, h_step)
            if alt(rn) <= 0.0:                              # 这一步穿出地面: 二分出落地时刻
                lo, hi = 0.0, h_step
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    if alt(self.step(r, v, mid)[0]) <= 0.0:
                        hi = mid
                    else:
                        lo = mid
                rn, vn = self.step(r, v, hi)
                t += hi
                break
            r, v, t = rn, vn, t + h_step
            q, ma, dec = self.loads(r, v)
            qmax, mamax, decmax, hmax = max(qmax, q), max(mamax, ma), max(decmax, dec), max(hmax, alt(r))
        return dict(t_impact=t, r=rn, v=vn, speed=math.sqrt(vn[0] ** 2 + vn[1] ** 2 + vn[2] ** 2), q_max=qmax, ma_max=mamax,
                    decel_max_g=decmax / self.R.g0, apo_km=hmax / 1e3)


def kepler_impact(state, R):
    """无气动落点的解析解 (开普勒): 由分离状态直接算到高度为 0 的时刻与状态. 用来核对数值积分."""
    r, v = np.asarray(state[:3], float), np.asarray(state[3:6], float)
    el = geo.orbit_elements(r, v, R.mu, R.re)
    a, e = el["a"], el["e"]
    p, n = a * (1.0 - e * e), math.sqrt(R.mu / a ** 3)

    def mean_anomaly(nu):                                  # 真近点角 -> 偏近点角 -> 平近点角
        E = 2.0 * math.atan2(math.sqrt(1.0 - e) * math.sin(0.5 * nu), math.sqrt(1.0 + e) * math.cos(0.5 * nu))
        return E - e * math.sin(E)

    M0 = mean_anomaly(math.radians(el["ta"]))
    cosnu = (p / R.re - 1.0) / e
    if abs(cosnu) > 1.0:
        raise ValueError("这条轨道不与地面相交")
    nu_i = 2.0 * math.pi - math.acos(cosnu)                 # 下降段
    dt = (mean_anomaly(nu_i) - M0) % (2.0 * math.pi) / n
    el["ta"] = math.degrees(nu_i)
    r_i, v_i = geo.state_from_elements(el, R.mu)
    return dict(t_impact=dt, r=[float(z) for z in r_i], v=[float(z) for z in v_i], speed=float(np.linalg.norm(v_i)))


def separation_state(sim, x):
    """交付弹道 (与导出四份 CSV 同一步长的积分) 的级间分离事件 -> (事件字典, 仿真结果)."""
    x = np.asarray(x, float)
    res = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.1, dt_coast=0.1, record=0.5)
    return next(e for e in res.events if e["name"] == "级间分离"), res


def describe(out, t0, R):
    """一个落点: 时刻、经纬度、离发射点的地面距离与航向、落地速度与沿途的峰值.

    ground_km 是地固系里从发射点到落点的大圆距离 (球面, 半径取数据包的平均半径), 是落点分析说的"离发射点多远";
    arc_km 是惯性口径的航程 (发射点起飞时刻的惯性系位置到落点的地心角, 与 traj 表 Downrange 列的定义相同, 式 D-8). 两者相差
    地球在分离后的飞行期间转过的那一段, 所以 arc_km 只作参照: 减速后的箭体跟着大气随地球自转, 惯性口径的航程不随阻力减小.
    """
    t = t0 + out["t_impact"]
    lon, lat_gc, lat = geodetic(out["r"], t, R.omega)
    rhat = np.asarray(out["r"], float) / np.linalg.norm(out["r"])
    r0, _ = geo.initial_state(R.lat0, R.lon0, R.re, R.omega)
    p0, p1, dl = math.radians(R.lat0), math.radians(lat_gc), math.radians(lon - R.lon0)
    ground = math.acos(max(-1.0, min(1.0, math.sin(p0) * math.sin(p1) + math.cos(p0) * math.cos(p1) * math.cos(dl))))
    v = np.asarray(out["v"], float)
    return dict(t=t, dt_after_sep=out["t_impact"], lon=lon, lat_gc=lat_gc, lat=lat, ground_km=R.re * ground / 1e3,
                arc_km=R.re * math.acos(max(-1.0, min(1.0, float(np.dot(rhat, r0 / np.linalg.norm(r0)))))) / 1e3,
                bearing=bearing(R.lat0, R.lon0, lat, lon), speed=out["speed"],
                speed_horiz=float(np.linalg.norm(v - np.dot(v, rhat) * rhat)), apo_km=out.get("apo_km", 0.0), q_max=out.get("q_max", 0.0),
                ma_max=out.get("ma_max", 0.0), decel_max_g=out.get("decel_max_g", 0.0))      # 开普勒解析解不带沿途的峰值, 记 0


def ground_frame(r, v):
    """落点处的地面坐标: 落地速度的水平投影方向为纵向 (downrange), 天顶 x 纵向为横向 (crossrange, 航向左侧). 返回两个单位矢."""
    up = np.asarray(r, float) / np.linalg.norm(r)
    v = np.asarray(v, float)
    d = v - np.dot(v, up) * up
    if np.linalg.norm(d) < 1e-9:                           # 垂直落地: 纵向取当地正东
        d = np.cross([0.0, 0.0, 1.0], up)
    d = d / np.linalg.norm(d)
    return d, np.cross(up, d)


def separation(a, b, re):
    """两个落点 (describe 的输出) 之间的大圆距离 m (球面, 半径 re)."""
    pa, la = math.radians(a["lat_gc"]), math.radians(a["lon"])
    pb, lb = math.radians(b["lat_gc"]), math.radians(b["lon"])
    c = math.sin(pa) * math.sin(pb) + math.cos(pa) * math.cos(pb) * math.cos(lb - la)
    return re * math.acos(max(-1.0, min(1.0, c)))


# ---------------------------------------------------------------- 海陆判定 (随包的海岸线数据)
def load_land(path=None):
    """读海岸线数据 -> 各闭合环 (陆地的外轮廓与湖泊的内轮廓) 的 (经度数组, 纬度数组) 列表, 供 is_land 使用.

    数据文件 coastline_east_asia.csv 每行为 "环号, 经度, 纬度": Natural Earth 的陆地多边形在东亚太洋一隅的裁剪 (公有领域数据).
    文件不存在时返回 None, 落点分析照常做, 只是不报海陆.
    """
    path = Path(path) if path else COASTLINE
    if not path.is_file():
        return None
    rings, pts = [], []
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if int(row["ring"]) != len(rings):
                rings.append(np.array(pts, float).reshape(-1, 2))
                pts = []
            pts.append((float(row["lon"]), float(row["lat"])))
    rings.append(np.array(pts, float).reshape(-1, 2))
    return [r for r in rings if len(r) >= 3]


def is_land(lon, lat, rings):
    """经纬度是否在陆地上: 对全部闭合环做射线法的奇偶计数 (湖泊的环也计入, 奇偶性自动把它排除在陆地之外)."""
    inside = False
    for r in rings:                                        # 射线自该点向东; 与环的边每相交一次翻转一次
        if lat < r[:, 1].min() or lat > r[:, 1].max() or lon > r[:, 0].max():
            continue
        x0, y0, x1, y1 = r[:, 0], r[:, 1], np.roll(r[:, 0], -1), np.roll(r[:, 1], -1)     # 末点接回首点
        with np.errstate(divide="ignore", invalid="ignore"):
            east = lon < (x1 - x0) * (lat - y0) / (y1 - y0) + x0         # 水平边不算相交 (下一项为假), 除零无妨
        inside = inside ^ bool(np.count_nonzero(((y0 > lat) != (y1 > lat)) & east) % 2)
    return inside


def land_test(rings):
    """落点分析用的海陆判定函数: 在海岸线数据的覆盖范围内判断, 范围之外返回 None (不能当成海). 没有数据时返回 None."""
    if not rings:
        return None

    def test(lon, lat):
        x0, x1, y0, y1 = COVERAGE
        return is_land(lon, lat, rings) if x0 <= lon <= x1 and y0 <= lat <= y1 else None
    return test


# ---------------------------------------------------------------- 落点与散布
def _q(a, p):
    return float(np.quantile(a, p))


def monte_carlo(sim, x, n=N_MC, seed=SEED, land=None, check=True):
    """四种口径的标称落点、数值核对与散布 -> 可写成 JSON 的统计字典.

    land: is_land(lon, lat) -> bool (没有海岸线数据时给 None, 结果里不报海陆); check: 做步长减半与开普勒解析解的核对.
    """
    ev, _ = separation_state(sim, x)
    R, atm, tab = sim.R, sim.atm, sim.aero
    x = np.asarray(x, float)
    state, mass = np.array(ev["y"][:6], float), float(R.s1_jettison)
    out = dict(
        design=dict(payload_fine=float(x[0]), az=float(x[1]), t_sep=float(ev["t"])),
        source=dict(t_sep=float(ev["t"]), state=state.tolist(), mass=mass, h=float(np.linalg.norm(state[:3]) - R.re),
                    v=float(np.linalg.norm(state[3:6])), gamma=float(geo.flight_path_angle(state[:3], state[3:6])), lat0=R.lat0, lon0=R.lon0),
        params=dict(l_stage_m=L_STAGE, c_d_roll=C_D_ROLL, sigma_pos_3s=SIGMA_POS_3S, sigma_vel_3s=SIGMA_VEL_3S, n=n, seed=seed,
                    dt_s=[DT_SPACE, DT_AIR, DT_LOW], h_low_m=H_LOW, h_cut_m=H_CUT, modes=list(MODES)),
        nominal={}, numerical={}, dispersion={}, has_land=land is not None)
    for mode in MODES:
        body = Body(R, atm, tab, mode, mass)
        res = body.fly(state)
        info = describe(res, ev["t"], R)
        info["drag_area_m2"] = [float(body.ca(m)) for m in (0.5, 2.0, 5.0, 10.0)]           # 阻力系数 x 参考面积
        info["beta_kg_m2"] = [mass / c if c > 0.0 else None for c in info["drag_area_m2"]]   # 弹道系数 m / (C_D S)
        info["land"] = land(info["lon"], info["lat"]) if land else None
        num = {}
        if check:                                          # 数值核对: 步长减半后落点移动了多少; 无气动口径再与开普勒解析解比
            half = describe(body.fly(state, (DT_SPACE / 2, DT_AIR / 2, DT_LOW / 2)), ev["t"], R)
            num.update(shift_m=separation(half, info, R.re), dt_shift_s=half["t"] - info["t"])
            if mode == "vacuum":
                kep = describe(kepler_impact(state, R), ev["t"], R)
                num.update(kepler_shift_m=separation(kep, info, R.re), kepler_dt_s=kep["t"] - info["t"])
        out["nominal"][mode], out["numerical"][mode] = info, num
        # 散布: 分离时刻的位置、速度各加高斯误差, 落点在标称落点处的地面坐标系里统计
        down, cross = ground_frame(res["r"], res["v"])
        pts, on_land, n_land_test = [], 0, 0
        for k in range(n):
            rng = np.random.default_rng([seed, k])
            s = state.copy()
            s[:3] += rng.normal(0.0, SIGMA_POS_3S / 3.0, 3)
            s[3:] += rng.normal(0.0, SIGMA_VEL_3S / 3.0, 3)
            o = body.fly(s)
            d = np.asarray(o["r"], float) - np.asarray(res["r"], float)
            pts.append([float(np.dot(d, down)), float(np.dot(d, cross))])
            if land:
                lon, _, lat = geodetic(o["r"], ev["t"] + o["t_impact"], R.omega)
                hit = land(lon, lat)
                n_land_test += hit is not None
                on_land += bool(hit)
        P = np.array(pts) / 1e3                            # km, [纵向, 横向]
        cov = np.cov(P.T, ddof=1)
        w, V = np.linalg.eigh(cov)                         # 特征值升序
        dist = np.hypot(P[:, 0], P[:, 1])
        mahal = np.einsum("ij,jk,ik->i", P, np.linalg.pinv(cov), P)      # 各样本的马氏距离的平方: 落在 kσ 椭圆上时等于 k^2
        out["dispersion"][mode] = dict(
            n=n, mean_km=P.mean(axis=0).tolist(), sigma_km=np.sqrt(np.diag(cov)).tolist(),
            p95_km=_q(dist, 0.95), p99_km=_q(dist, 0.99), max_km=float(dist.max()),
            ellipse=dict(a_km=float(math.sqrt(w[1])), b_km=float(math.sqrt(w[0])),             # 1σ 椭圆的长、短半轴
                         angle_deg=float(math.degrees(math.atan2(V[1, 1], V[0, 1])))),         # 长轴自纵向起算, 逆时针为正
            within_1s=float(np.mean(mahal <= 1.0)), within_3s=float(np.mean(mahal <= 9.0)),
            samples=P.tolist(), land_fraction=float(on_land) / n_land_test if n_land_test else None)
    return out
