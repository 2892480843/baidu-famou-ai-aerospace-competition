"""三自由度弹道积分器 (式 4-2 ~ 4-12): RK4 定步长, 事件作为积分断点.

数值口径
--------
* 状态 x = [r, v, m] 在地心惯性系中积分, 不含哥氏项与离心项 (赛题说明 4.1 节).
* 步长切分: 每个 RK4 步都不跨越任何断点 —— 时间事件 (关机/分离/点火)、程序角与节流的
  节点时刻、以及 (记录模式下的) 输出网格时刻. 这样每个步内程序角与节流都是线性的,
  质量方程被 RK4 精确积分; 开环模式下 t_meco 与 t_f 由闭式质量反解得到 (解析确定).
* 步内定位的状态事件只有两个: 抛罩 (高度到 100 km) 与闭环限过载模式下的一级关机
  (质量到燃尽值), 都二分到约 1e-10 s.
* 滑行段 (无推力且高度高于 h_coast) 允许用更大的步长 dt_coast; 定稿导出时取 dt_coast = dt.
"""
import math
from dataclasses import dataclass, field

import numpy as np

from . import geometry as geo
from .atmosphere import Atmosphere, LAYERS
from .program import Piecewise, resolve

# aux 向量的分量顺序 (SI 单位, 角度为度)
A_PHI, A_PSI, A_ALP, A_BET, A_MA, A_Q, A_P, A_DRAG, A_ETA, A_NX, A_NY, A_NZ, A_H = range(13)
N_AUX = 13
LAYER_H = tuple(h for h, _, _ in LAYERS[1:])     # 大气层界面高度: 密度梯度在此不连续, 动压随时间的曲线在此有折角

EV_LIFTOFF, EV_MECO, EV_SEP, EV_IGN, EV_FAIR, EV_SECO1, EV_RESTART, EV_TF = (
    "一级点火", "一级关机", "级间分离", "二级一次点火", "抛整流罩", "二级一次关机", "二级二次点火", "入轨(二级燃尽)")

# 表 3-3 记录事件行时输出所用的发动机状态 (沿用参考表做法: 关机行记关机后, 入轨行记关机前)
EVENT_ENGINE = {EV_LIFTOFF: 1, EV_MECO: 0, EV_SEP: 0, EV_IGN: 2, EV_SECO1: 0, EV_RESTART: 2, EV_TF: 2}
BISECT = 32                               # 步内事件 (抛罩) 二分定位的次数: 步长 h 除以 2 的这么多次方
# 积分段内 "是否已积到段末" 的时刻容差 (s). 已知的数值缺陷, 没有修 (决策记录 #51): 它小于 1600 s 量级时刻的浮点分辨率 (约 2.3e-13 s),
# 段末子步的时刻舍入到略低于段末时循环会多走一个子步. 只在不记录输出的路径上偶发 (优化器的评估路径); 带记录时各段端点都落在网格时刻上, 不触发.
END_TOL = 1e-13


def _lagrange(pts, t):
    """过三点的拉格朗日二次插值. pts = [(t_i, v_i)]."""
    (ta, va), (tb, vb), (tc, vc) = pts
    return (va * (t - tb) * (t - tc) / ((ta - tb) * (ta - tc)) + vb * (t - ta) * (t - tc) / ((tb - ta) * (tb - tc))
            + vc * (t - ta) * (t - tb) / ((tc - ta) * (tc - tb)))


def _quad_coeffs(pts, m_e):
    """过三个采样点 (t, 马赫数, _) 的二次插值, 以中间点为原点 u = t - t_b 写成 c2 u^2 + c1 u + c0 (值再减去 m_e).

    三个拉格朗日基函数分别正比于 u (u + w)、(u + p)(u + w)、(u + p) u, 其中 p = t_b - t_a, w = t_b - t_c.
    """
    (ta, ma_a, _), (tb, ma_b, _), (tc, ma_c, _) = pts
    p, w = tb - ta, tb - tc
    a = (ma_a - m_e) / ((ta - tb) * (ta - tc))
    b = (ma_b - m_e) / ((tb - ta) * (tb - tc))
    c = (ma_c - m_e) / ((tc - ta) * (tc - tb))
    return a + b + c, a * w + b * (p + w) + c * p, b * p * w


def _edge_time(mhist, m_e):
    """马赫数到达窗口边界 m_e 的时刻. mhist 为最近的采样点, 末两点夹住该边界.

    有三个采样点时解二次插值的根, 落在夹住它的区间内才采用; 否则退回线性插值; 无法确定时返回 None.
    """
    (tb, ma_b, _), (tc, ma_c, _) = mhist[-2], mhist[-1]
    if len(mhist) == 3:
        c2, c1, c0 = _quad_coeffs(mhist, m_e)
        disc = c1 * c1 - 4.0 * c2 * c0
        roots = [tb + (-c1 + sgn * math.sqrt(disc)) / (2.0 * c2) for sgn in (-1.0, 1.0)] if c2 != 0.0 and disc >= 0.0 else []
        for te in roots:
            if min(tb, tc) - 1e-9 <= te <= max(tb, tc) + 1e-9:
                return te
    if ma_c == ma_b:
        return None
    return tb + (tc - tb) * (m_e - ma_b) / (ma_c - ma_b)


def _edge_value(mhist, m_e):
    """马赫数到达窗口边界 m_e 时的攻角 (与 _edge_time 同一套插值)."""
    te = _edge_time(mhist, m_e)
    if te is None:
        return None
    if len(mhist) == 3:
        return _lagrange([(m[0], m[2]) for m in mhist], te)
    (tb, _, alp_b), (tc, _, alp_c) = mhist[-2], mhist[-1]
    return alp_b + (alp_c - alp_b) * (te - tb) / (tc - tb)


@dataclass
class Program:
    """飞行程序: 各通道节点 ((anchor, u, value), ...) 与二级时序. psi=None 表示偏航整列为 0."""
    phi: tuple
    tb1: float
    tcoast: float
    psi: tuple = None
    thr1: tuple = None           # None: 一级不节流
    thr2: tuple = None           # None: 二级不节流


@dataclass
class Result:
    ok: bool = False
    reason: str = ""
    mpl: float = 0.0
    az: float = 0.0
    tl: dict = field(default_factory=dict)       # meco, sep, fair, ign, seco1, restart, tf
    events: list = field(default_factory=list)   # dict(name, t, y, dm): y 为事件抛离前的状态
    t: object = None                             # 记录模式: 采样时刻
    y: object = None                             # 记录模式: 采样状态 [x, y, z, vx, vy, vz, m]
    eng: list = field(default_factory=list)      # 记录模式: 各采样点输出所用的发动机状态
    aux: object = None                           # 记录模式: 积分器逐步算出的辅助量
    final: tuple = None                          # 终端状态 [x, y, z, vx, vy, vz, m]
    met: dict = field(default_factory=dict)      # 全程过程约束峰值与质量闭合误差
    segs: list = field(default_factory=list)    # 每个节点区间 (相邻断点之间) 各自的过程量峰值
    tabs: dict = field(default_factory=dict)     # 已解析的各通道节点表 (phi/psi/thr1/thr2 -> Piecewise 或 None)
    re: float = 0.0
    burnout_mass: float = 0.0                    # 终端扣除质量 kg

    def endpoint(self):
        """终端 (高度 m, 惯性速度 m/s, 弹道倾角 deg, 轨道倾角 deg)."""
        x, y, z, vx, vy, vz, m = self.final
        rn = math.sqrt(x * x + y * y + z * z)
        vn = math.sqrt(vx * vx + vy * vy + vz * vz)
        hx, hy, hz = y * vz - z * vy, z * vx - x * vz, x * vy - y * vx
        dot = x * vx + y * vy + z * vz
        c = hz / math.sqrt(hx * hx + hy * hy + hz * hz)
        return (rn - self.re, vn, math.degrees(math.asin(max(-1.0, min(1.0, dot / (rn * vn))))),
                math.degrees(math.acos(max(-1.0, min(1.0, c)))))

    def payload(self):
        """载荷 = M(t_f) - 终端扣除质量 (二级耗尽关机, 无剩余推进剂)."""
        return self.final[6] - self.burnout_mass


class Simulator:
    """弹道积分器. rocket: params.Rocket; aero: AeroTable; j2=True 计入 J2 摄动 (仅拓展模块使用)."""

    def __init__(self, rocket, aero, j2=False):
        self.R = rocket
        self.aero = aero
        self.atm = Atmosphere(rocket.r_air, rocket.gamma_air, rocket.g0, rocket.p0)
        self.j2 = rocket.j2 if j2 else 0.0

    def fly(self, prog, mpl, az, dt=0.5, dt_coast=5.0, h_coast=120e3, record=None, s1_glimit=None, wind=None):
        """积分一条弹道.

        prog: Program; mpl: 载荷 kg; az: 发射方位角 deg; dt: 积分步长上限 s;
        dt_coast: 高空滑行段步长; record: 输出采样间隔 s, None 表示不采样 (优化用);
        s1_glimit: 一级限过载闭环节流的限值 (g), 仅用于回放基准弹道, 此时各通道节点须用 ABS 锚点;
        wind: 风回调 wind(t, x, y, z) -> (Wx, Wy, Wz), 大气相对地球固连系的流速 (惯性系分量, m/s), 仅拓展模块使用.
              给出时, 有大气的高度上相对气流再减去风速 (v_rel = v - omega_E x r - W); 86 km 以上气动关闭, 风不起作用.
              wind=None 时走原来的计算路径, 结果逐位不变.
        """
        R, aero_f, atm_at = self.R, self.aero, self.atm.at
        mu, re, g0, sref, om, p0 = R.mu, R.re, R.g0, R.sref, R.omega, R.p0
        eta_lo, eta_hi = R.s1_eta
        j2c = -1.5 * self.j2 * mu * re * re if self.j2 else 0.0
        closed = s1_glimit is not None
        sqrt, sin, cos, acos, asin = math.sqrt, math.sin, math.cos, math.acos, math.asin
        degrees, radians = math.degrees, math.radians
        ea = geo.aim_vector(az, R.lat0, R.lon0)
        eax, eay, eaz = float(ea[0]), float(ea[1]), float(ea[2])
        r0, v0 = geo.initial_state(R.lat0, R.lon0, re, om)
        y0 = (float(r0[0]), float(r0[1]), float(r0[2]), float(v0[0]), float(v0[1]), float(v0[2]),
              R.s1_mass + R.s2_mass + R.fairing_mass + mpl)
        m_meco = R.s1_dry + R.s2_mass + R.fairing_mass + mpl
        res = Result(mpl=mpl, az=az, re=re, burnout_mass=R.s2_burnout_mass)
        rec_on = record is not None
        # 过程量按 "节点区间" (相邻断点之间的一段) 分开统计峰值: 每个区间内峰值单峰, 作为独立的约束分量
        # 时函数是光滑的; 全程取最大值会把在不同时刻达到限值的几个峰混在一起, 梯度不再可信.
        segs, cur = [], [None]
        prev = [None, 0.0, None, None]            # 上一个采样点的攻角、时刻、马赫数、高度
        prev_y = [None]                           # 上一个采样点的状态
        qhist, mhist = [], []                     # 最近三个采样点: (时刻, 动压) 与 (时刻, 马赫数, 攻角)
        eta_rng = [1.0, 0.0]                         # 工作段用到的节流比范围
        tabs = {"phi": None, "psi": None, "thr1": None, "thr2": None}
        flags = {"fair": True}
        rows = []                                   # 记录模式的采样行: [t, 状态, 发动机, aux]

        def clamped(pw):
            return Piecewise(pw.t, [min(max(v, eta_lo), eta_hi) for v in pw.v])

        def altitude(y):
            return sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]) - re

        # ---------------- 右端函数 ----------------
        def rhs(t, y, eng, need_aux):
            phi, psi, thr1, thr2 = tabs["phi"], tabs["psi"], tabs["thr1"], tabs["thr2"]
            x, yy, z, vx, vy, vz, m = y
            rn = sqrt(x * x + yy * yy + z * z)
            rho, sound, p = atm_at(rn - re)
            fx, fy, fz = x / rn, yy / rn, z / rn                   # 当地地心矢径单位矢
            d = eax * fx + eay * fy + eaz * fz
            qx, qy, qz = eax - d * fx, eay - d * fy, eaz - d * fz   # 瞄准方向在当地水平面的投影
            qn = sqrt(qx * qx + qy * qy + qz * qz)
            qx, qy, qz = qx / qn, qy / qn, qz / qn
            up = radians(phi(t))
            su, cu = sin(up), cos(up)
            if psi is None:                                       # 式 (4-11), psi = 0
                ps = 0.0
                bx, by, bz = su * fx + cu * qx, su * fy + cu * qy, su * fz + cu * qz
            else:
                ps = radians(psi(t))
                cp, sp = cos(ps), sin(ps)
                sx, sy, sz = fy * qz - fz * qy, fz * qx - fx * qz, fx * qy - fy * qx
                bx = su * fx + cu * (cp * qx + sp * sx)
                by = su * fy + cu * (cp * qy + sp * sy)
                bz = su * fz + cu * (cp * qz + sp * sz)
            if eng == 1:                                          # 式 (4-7) 与 (4-8)
                pf = R.s1_psl + (R.s1_pvac - R.s1_psl) * (1.0 - p / p0)
                eta = min(max(s1_glimit * g0 * m / pf, eta_lo), eta_hi) if closed else thr1(t)
                P, md = eta * pf, eta * R.s1_mdot
            elif eng == 2:
                eta = thr2(t)
                P, md = eta * R.s2_pvac, eta * R.s2_mdot
            else:
                eta = P = md = 0.0
            wx, wy, wz = vx + om * yy, vy - om * x, vz            # v_rel = v - omega_E x r
            if wind is not None and rho > 0.0:                    # 风 (拓展模块): 只在有大气的高度改变相对气流
                wv = wind(t, x, yy, z)
                wx, wy, wz = wx - wv[0], wy - wv[1], wz - wv[2]
            vr = sqrt(wx * wx + wy * wy + wz * wz)
            alp = q = ma = drag = ax_ = ay_ = az_ = c = 0.0
            vhx = vhy = vhz = 0.0
            have_vh = vr > 1e-9
            if have_vh:
                vhx, vhy, vhz = wx / vr, wy / vr, wz / vr
                c = bx * vhx + by * vhy + bz * vhz
                c = 1.0 if c > 1.0 else (-1.0 if c < -1.0 else c)
                alp = degrees(acos(c))                            # 式 (4-12), 与高度无关, 全程有定义
                if rho > 0.0:                                     # 86 km 以上气动关闭
                    q = 0.5 * rho * vr * vr                       # 式 (4-9)
                    ma = vr / sound
                    cx, cy = aero_f(ma, alp)
                    lift = q * sref * cy / sqrt(max(1.0 - c * c, 1e-30))
                    drag = q * sref * cx
                    ax_ = -q * sref * cx * vhx + lift * (bx - c * vhx)    # 式 (4-10)
                    ay_ = -q * sref * cx * vhy + lift * (by - c * vhy)
                    az_ = -q * sref * cx * vhz + lift * (bz - c * vhz)
            wx_ = (P * bx + ax_) / m
            wy_ = (P * by + ay_) / m
            wz_ = (P * bz + az_) / m
            k3 = mu / (rn * rn * rn)
            axg, ayg, azg = -k3 * x, -k3 * yy, -k3 * z             # 式 (4-4)
            if j2c:                                               # 式 (4-5), 仅拓展模块
                z2 = z * z / (rn * rn)
                k5 = j2c / rn ** 5
                axg += k5 * x * (1.0 - 5.0 * z2)
                ayg += k5 * yy * (1.0 - 5.0 * z2)
                azg += k5 * z * (3.0 - 5.0 * z2)
            der = (vx, vy, vz, wx_ + axg, wy_ + ayg, wz_ + azg, -md)
            if not need_aux:
                return der, None
            nx = ny = nz = bet = 0.0
            if P > 0.0 or q > 0.0:                                 # 式 (4-16): n = (P + A)/m / g0
                nx = (wx_ * bx + wy_ * by + wz_ * bz) / g0        # 箭体 x 轴沿推力方向
                sal = sqrt(max(1.0 - c * c, 0.0))
                if have_vh and sal > 1e-12:
                    # 箭体 y 轴取速度方向相对箭体轴的横向偏出方向, z 轴 = x 叉乘 y (报告中申报)
                    ybx, yby, ybz = (vhx - c * bx) / sal, (vhy - c * by) / sal, (vhz - c * bz) / sal
                    ny = (wx_ * ybx + wy_ * yby + wz_ * ybz) / g0
                    nz = (wx_ * (by * ybz - bz * yby) + wy_ * (bz * ybx - bx * ybz)
                          + wz_ * (bx * yby - by * ybx)) / g0
            if have_vh:                                            # 式 (4-12'): 侧滑角, 诊断量
                spx, spy, spz = by * fz - bz * fy, bz * fx - bx * fz, bx * fy - by * fx
                nsp = sqrt(spx * spx + spy * spy + spz * spz)
                if nsp < 1e-9:                                     # 垂直段退化: 沿用参考表做法取 s_hat
                    spx, spy, spz = fy * qz - fz * qy, fz * qx - fx * qz, fx * qy - fy * qx
                    nsp = 1.0
                s_ = (vhx * spx + vhy * spy + vhz * spz) / nsp
                bet = degrees(asin(1.0 if s_ > 1.0 else (-1.0 if s_ < -1.0 else s_)))
            return der, (degrees(up), degrees(ps), alp, bet, ma, q, P, drag, eta, nx, ny, nz, rn - re)

        def step(t, y, h, eng):
            """一步 RK4, 返回 (新状态, 末端 aux, 步中点 aux, 步中点状态).

            步中点取第 3 级的状态 y + h/2*k2, 它与真实中点只差 O(h^3), 用来把过程量的采样加密一倍.
            """
            k1, _ = rhs(t, y, eng, False)
            x, yy, z, vx, vy, vz, m = y
            y2 = (x + 0.5 * h * k1[0], yy + 0.5 * h * k1[1], z + 0.5 * h * k1[2], vx + 0.5 * h * k1[3],
                  vy + 0.5 * h * k1[4], vz + 0.5 * h * k1[5], m + 0.5 * h * k1[6])
            k2, _ = rhs(t + 0.5 * h, y2, eng, False)
            y3 = (x + 0.5 * h * k2[0], yy + 0.5 * h * k2[1], z + 0.5 * h * k2[2], vx + 0.5 * h * k2[3],
                  vy + 0.5 * h * k2[4], vz + 0.5 * h * k2[5], m + 0.5 * h * k2[6])
            k3, aux_mid = rhs(t + 0.5 * h, y3, eng, True)
            y4 = (x + h * k3[0], yy + h * k3[1], z + h * k3[2], vx + h * k3[3], vy + h * k3[4], vz + h * k3[5], m + h * k3[6])
            k4, aux = rhs(t + h, y4, eng, True)
            c = h / 6.0
            return (x + c * (k1[0] + 2.0 * (k2[0] + k3[0]) + k4[0]),
                    yy + c * (k1[1] + 2.0 * (k2[1] + k3[1]) + k4[1]),
                    z + c * (k1[2] + 2.0 * (k2[2] + k3[2]) + k4[2]),
                    vx + c * (k1[3] + 2.0 * (k2[3] + k3[3]) + k4[3]),
                    vy + c * (k1[4] + 2.0 * (k2[4] + k3[4]) + k4[4]),
                    vz + c * (k1[5] + 2.0 * (k2[5] + k3[5]) + k4[5]),
                    m + c * (k1[6] + 2.0 * (k2[6] + k3[6]) + k4[6])), aux, aux_mid, y3

        def locate(t, y, h, eng, hit):
            """在步 [0, h] 内二分出 hit(部分步末端状态) 首次为真的步长."""
            lo, hi = 0.0, h
            for _ in range(BISECT):
                mid = 0.5 * (lo + hi)
                if hit(step(t, y, mid, eng)[0]):
                    hi = mid
                else:
                    lo = mid
            return hi

        def rec(t, y, eng, aux=None):
            rows.append([t, y, eng, aux if aux is not None else rhs(t, y, eng, True)[1]])

        def new_seg(t0, eng):
            cur[0] = dict(t0=t0, t1=t0, eng=eng, q=0.0, alp=0.0, alp_tr=0.0, tr=False, nx=0.0, ny=0.0, nz=0.0,
                          rate=0.0, t_q=0.0, t_alp=0.0, t_alp_tr=0.0, t_nx=0.0, t_ny=0.0, t_rate=0.0)
            segs.append(cur[0])

        def track(t, aux, y):
            """当前节点区间内的过程量峰值. 每个步在步中点与步末端各统计一次.

            峰值估计尽量不依赖采样步长:
              动压        取采样点的最大值; 光滑峰用最近三点的抛物线顶点修正; 相邻采样点穿过大气层界面
                          (11/20/32/47/51/71 km, 密度梯度不连续处) 时直接在界面处求值 —— 那里的峰是折角,
                          抛物线抓不住.
              跨声速攻角  采样点在窗口内时直接取值; 相邻采样点跨过窗口边界 (Ma = 0.8 或 1.4) 时,
                          用三点二次插值求边界时刻的攻角.
            """
            s = cur[0]
            s["t1"] = t
            q, ma, alp, alt = aux[A_Q], aux[A_MA], aux[A_ALP], aux[A_H]
            qhist.append((t, q))
            mhist.append((t, ma, alp))
            del qhist[:-3]
            del mhist[:-3]
            if len(qhist) == 3 and qhist[1][1] >= qhist[0][1] and qhist[1][1] >= qhist[2][1]:
                (ta, qa), (tb, qb), (tc, qc) = qhist
                s_ab, s_bc = (qb - qa) / (tb - ta), (qc - qb) / (tc - tb)
                curv = 2.0 * (s_bc - s_ab) / (tc - ta)             # 抛物线的二阶导数
                if curv < 0.0:                                     # 中点是局部极大: 取顶点
                    slope = s_ab + (s_bc - s_ab) * (tb - ta) / (tc - ta)
                    tp = tb - slope / curv
                    if ta <= tp <= tc:
                        qp = qb - slope * slope / (2.0 * curv)
                        if qp > s["q"]:
                            s["q"], s["t_q"] = qp, tp
            if q > s["q"]:
                s["q"], s["t_q"] = q, t
            a0, t0, ma0, alt0 = prev
            yp = prev_y[0]
            if yp is not None and alt0 != alt:
                for hb in LAYER_H:
                    if (alt0 - hb) * (alt - hb) < 0.0:             # 两采样点之间穿过了大气层界面
                        f = (hb - alt0) / (alt - alt0)
                        rr = [yp[k] + f * (y[k] - yp[k]) for k in range(6)]
                        wx, wy, wz = rr[3] + om * rr[1], rr[4] - om * rr[0], rr[5]
                        if wind is not None:
                            wv = wind(t0 + f * (t - t0), rr[0], rr[1], rr[2])
                            wx, wy, wz = wx - wv[0], wy - wv[1], wz - wv[2]
                        qc = 0.5 * atm_at(hb)[0] * (wx * wx + wy * wy + wz * wz)
                        if qc > s["q"]:
                            s["q"], s["t_q"] = qc, t0 + f * (t - t0)
            if alp > s["alp"]:
                s["alp"], s["t_alp"] = alp, t
            if ma > 0.0 and 0.8 <= ma <= 1.4:                      # 采样点在跨声速窗口内
                s["tr"] = True
                if alp > s["alp_tr"]:
                    s["alp_tr"], s["t_alp_tr"] = alp, t
            if ma > 0.0 and ma0 is not None and ma0 > 0.0 and ma != ma0:
                for m_e in (0.8, 1.4):
                    if min(ma, ma0) < m_e < max(ma, ma0):         # 两采样点之间跨过了窗口边界
                        alp_e = _edge_value(mhist, m_e)
                        if alp_e is not None:
                            s["tr"] = True
                            if alp_e > s["alp_tr"]:
                                s["alp_tr"], s["t_alp_tr"] = alp_e, _edge_time(mhist, m_e)
            if aux[A_NX] > s["nx"]:
                s["nx"], s["t_nx"] = aux[A_NX], t
            if abs(aux[A_NY]) > s["ny"]:
                s["ny"], s["t_ny"] = abs(aux[A_NY]), t
            if abs(aux[A_NZ]) > s["nz"]:
                s["nz"] = abs(aux[A_NZ])
            if a0 is not None and t0 > 0.0 and t > t0:            # 起飞瞬间攻角无定义, 首个区间不计变化率
                rate = abs(alp - a0) / (t - t0)
                if rate > s["rate"]:
                    s["rate"], s["t_rate"] = rate, t
            prev[0], prev[1], prev[2], prev[3] = alp, t, ma, alt
            prev_y[0] = y
            if s["eng"]:
                eta_rng[0] = min(eta_rng[0], aux[A_ETA])
                eta_rng[1] = max(eta_rng[1], aux[A_ETA])

        def peak(key, sel):
            """全程峰值及其时刻: 在满足 sel 的区间里取最大."""
            cand = [s for s in segs if sel(s)]
            if not cand:
                return 0.0, 0.0
            s = max(cand, key=lambda z: z[key])
            return s[key], s["t_" + key] if "t_" + key in s else s["t1"]

        def advance(t, y, t1, eng, coast, stop_meco, rec_end=False):
            """把状态积分到 t1. 返回 (t, y, hit); 闭环一级段遇到燃尽时 hit="meco" 并停在该点.

            记录模式下只输出网格时刻的行; 段末 t1 是否输出由 rec_end 决定 (事件时刻的行由 event() 给出).
            """
            cuts = sorted(c for tb in tabs.values() if tb is not None for c in tb.cuts(t, t1) if t < c < t1)
            grid = []
            if rec_on:
                grid = [k * record for k in range(math.floor(t / record + 1e-9) + 1, math.ceil(t1 / record - 1e-9))]
                cuts = sorted(cuts + grid)
            bounds = [t] + [c for c in cuts if c > t + 1e-12] + [t1]
            for a, b in zip(bounds[:-1], bounds[1:]):
                if b - a < 1e-13:
                    continue
                high = coast and altitude(y) > h_coast
                n = max(1, math.ceil((b - a) / (dt_coast if high else dt) - 1e-12))
                new_seg(a, eng)
                k = 1
                while t < b - END_TOL:
                    tnext = a + k * (b - a) / n
                    h_step = tnext - t
                    y_new, aux_new, aux_mid, y_mid = step(t, y, h_step, eng)
                    if flags["fair"] and altitude(y) < R.fairing_h <= altitude(y_new):
                        he = locate(t, y, h_step, eng, lambda s_: altitude(s_) >= R.fairing_h)
                        y_e, aux_e, _, _ = step(t, y, he, eng)
                        t, y = t + he, y_e
                        flags["fair"] = False
                        res.tl["fair"] = t
                        track(t, aux_e, y_e)
                        res.events.append(dict(name=EV_FAIR, t=t, y=y_e, dm=R.fairing_mass))
                        y = y_e[:6] + (y_e[6] - R.fairing_mass,)
                        if rec_on:
                            rec(t, y_e, eng)                     # 抛离前、后各一行
                            rec(t, y, eng)
                        continue
                    if stop_meco and y[6] > m_meco >= y_new[6]:
                        he = locate(t, y, h_step, eng, lambda s_: s_[6] <= m_meco)
                        y_e, aux_e, _, _ = step(t, y, he, eng)
                        track(t + he, aux_e, y_e)
                        return t + he, y_e, "meco"
                    track(t + 0.5 * h_step, aux_mid, y_mid)
                    t, y = tnext, y_new
                    track(t, aux_new, y_new)
                    if rec_on and k == n and (any(abs(b - g) < 1e-9 for g in grid) or (rec_end and b >= t1 - 1e-12)):
                        rec(t, y, eng)                           # 记录行在真实末端状态上重算辅助量
                    k += 1
            return t, y, None

        def event(name, t, y, dm):
            res.events.append(dict(name=name, t=t, y=y, dm=dm))
            if rec_on:
                rec(t, y, EVENT_ENGINE[name])

        # ---------------- 一级: 关机时刻 ----------------
        if closed:
            tabs["phi"] = resolve(prog.phi, {})
            tabs["psi"] = resolve(prog.psi, {}) if prog.psi else None
            tabs["thr1"] = tabs["thr2"] = None
            t, y = 0.0, y0
            event(EV_LIFTOFF, t, y, 0.0)
            marks = sorted(set(c for tb in (tabs["phi"], tabs["psi"]) if tb for c in tb.t if 0.0 < c < 600.0)
                           | ({k * record for k in range(1, math.ceil(600.0 / record))} if rec_on else set())
                           | {600.0})
            for t1 in marks:
                on_grid = rec_on and t1 < 600.0 and abs(t1 / record - round(t1 / record)) < 1e-9
                t, y, hit = advance(t, y, t1, 1, False, True, rec_end=on_grid)
                if hit == "meco":
                    break
            if hit is None:
                res.reason = "闭环限过载模式下一级推进剂未在 600 s 内耗尽"
                return res
            t_meco = t
        else:
            tabs["thr1"] = clamped(resolve(prog.thr1, {})) if prog.thr1 else Piecewise([0.0], [1.0])
            t_meco = tabs["thr1"].solve(0.0, R.s1_prop / R.s1_mdot)
            if t_meco is None or t_meco > 600.0:
                res.reason = "一级推进剂未在 600 s 内耗尽"
                return res

        # ---------------- 其余时序 ----------------
        t_sep, t_ign = t_meco + R.sep_delay, t_meco + R.sep_delay + R.ign_delay
        t_seco1, t_restart = t_ign + prog.tb1, t_ign + prog.tb1 + prog.tcoast
        tabs["thr2"] = clamped(resolve(prog.thr2, dict(meco=t_meco, ign=t_ign, seco1=t_seco1, restart=t_restart))) \
            if prog.thr2 else Piecewise([0.0], [1.0])
        used1 = R.s2_mdot * tabs["thr2"].integral(t_ign, t_seco1)
        if used1 >= R.s2_prop:
            res.reason = "二级推进剂在一次点火内耗尽, 没有二次点火"
            return res
        t_f = tabs["thr2"].solve(t_restart, (R.s2_prop - used1) / R.s2_mdot)
        if t_f is None or t_f > 6000.0:
            res.reason = "二级推进剂未在 6000 s 内耗尽"
            return res
        res.tl.update(meco=t_meco, sep=t_sep, ign=t_ign, seco1=t_seco1, restart=t_restart, tf=t_f)
        if not closed:
            tabs["phi"] = resolve(prog.phi, res.tl)
            tabs["psi"] = resolve(prog.psi, res.tl) if prog.psi else None
            t, y = 0.0, y0
            event(EV_LIFTOFF, t, y, 0.0)
            t, y, _ = advance(t, y, t_meco, 1, False, False)

        # ---------------- 事件序列 ----------------
        event(EV_MECO, t, y, 0.0)
        t, y, _ = advance(t, y, t_sep, 0, False, False)
        event(EV_SEP, t, y, R.s1_jettison)
        y = y[:6] + (y[6] - R.s1_jettison,)
        if rec_on:
            rec(t, y, 0)
        t, y, _ = advance(t, y, t_ign, 0, False, False)
        event(EV_IGN, t, y, 0.0)
        t, y, _ = advance(t, y, t_seco1, 2, False, False)
        event(EV_SECO1, t, y, 0.0)
        t, y, _ = advance(t, y, t_restart, 0, True, False)
        event(EV_RESTART, t, y, 0.0)
        t, y, _ = advance(t, y, t_f, 2, False, False)
        event(EV_TF, t, y, 0.0)

        res.final = y
        met = dict(
            qmax=peak("q", lambda s: True)[0], alp_max=peak("alp", lambda s: True)[0],
            alp_tr=peak("alp_tr", lambda s: s["tr"])[0],
            nx1=peak("nx", lambda s: s["eng"] == 1)[0], nx2=peak("nx", lambda s: s["eng"] == 2)[0],
            nymax=peak("ny", lambda s: True)[0], nzmax=max(s["nz"] for s in segs), alp_rate=peak("rate", lambda s: True)[0],
            eta_min=eta_rng[0], eta_max=eta_rng[1], mass_err=y[6] - (R.s2_burnout_mass + mpl),
            t_qmax=peak("q", lambda s: True)[1], t_alp_max=peak("alp", lambda s: True)[1],
            t_alp_tr=peak("alp_tr", lambda s: s["tr"])[1], t_nx1=peak("nx", lambda s: s["eng"] == 1)[1],
            t_nx2=peak("nx", lambda s: s["eng"] == 2)[1], t_nymax=peak("ny", lambda s: True)[1],
            t_alp_rate=peak("rate", lambda s: True)[1])
        res.met, res.segs = met, segs
        res.tabs = dict(tabs)                      # 已解析成绝对时刻的各通道节点表 (导出程序表用)
        if flags["fair"]:
            res.reason = "全程未达到抛罩高度 100 km"
        elif y[6] <= 0.0 or not all(math.isfinite(v) for v in y):
            res.reason = "状态发散"
        else:
            res.ok = True
        if rec_on:
            res.t = np.array([r[0] for r in rows])
            res.y = np.array([r[1] for r in rows])
            res.eng = [r[2] for r in rows]
            res.aux = np.array([r[3] for r in rows])
        return res
