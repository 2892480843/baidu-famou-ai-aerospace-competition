"""发射几何、推力方向、轨道根数与辅助换算 (赛题说明 4.5 节, 附录 D).

坐标系统一为地心惯性系 ECI: 原点在地心, Z 轴沿地球自转轴, X 轴指向发射时刻的本初子午线方向.
"""
import math

import numpy as np

DEG = math.pi / 180.0


def launch_frame(lat, lon):
    """发射点地心方位、当地正北与当地正东的单位矢 (式 D-1, D-2), 纬度/经度为度."""
    b, l = math.radians(lat), math.radians(lon)
    rhat0 = np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    nhat0 = np.array([-math.sin(b) * math.cos(l), -math.sin(b) * math.sin(l), math.cos(b)])
    ehat0 = np.array([-math.sin(l), math.cos(l), 0.0])
    return rhat0, nhat0, ehat0


def aim_vector(az, lat, lon):
    """瞄准方向单位矢 e_A0 (式 D-3), 方位角从正北顺时针向东为正, 度."""
    _, nhat0, ehat0 = launch_frame(lat, lon)
    a = math.radians(az)
    return math.cos(a) * nhat0 + math.sin(a) * ehat0


def initial_state(lat, lon, re, omega):
    """发射瞬间状态: 式 (4-3) / (D-4), 返回 (位置, 牵连速度 v0 = omega_E x r0)."""
    rhat0, _, _ = launch_frame(lat, lon)
    r0 = re * rhat0
    return r0, np.cross([0.0, 0.0, omega], r0)


def thrust_direction(phi, psi, r, e_a0):
    """式 (4-11): 当地程序俯仰角/偏航角 (度) -> 推力方向单位矢."""
    f = r / np.linalg.norm(r)
    q = e_a0 - np.dot(e_a0, f) * f
    q /= np.linalg.norm(q)
    s = np.cross(f, q)
    up, ps = math.radians(phi), math.radians(psi)
    return math.sin(up) * f + math.cos(up) * (math.cos(ps) * q + math.sin(ps) * s)


def flight_path_angle(r, v):
    """式 (4-13): 绝对速度的当地弹道倾角, 度."""
    return math.degrees(math.asin(np.dot(r, v) / (np.linalg.norm(r) * np.linalg.norm(v))))


def inclination(r, v):
    """式 (4-14): 轨道倾角 i = arccos(h_z / |h|), 度."""
    h = np.cross(r, v)
    return math.degrees(math.acos(max(-1.0, min(1.0, h[2] / np.linalg.norm(h)))))


def orbit_elements(r, v, mu, re):
    """二体轨道根数 (由 r, v 计算): a[m], e, inc/raan/argp/ta[deg], hp/ha[m], period[s]."""
    h = np.cross(r, v)
    rn, vn = np.linalg.norm(r), np.linalg.norm(v)
    hn = np.linalg.norm(h)
    evec = np.cross(v, h) / mu - r / rn
    e = float(np.linalg.norm(evec))
    a = 1.0 / (2.0 / rn - vn * vn / mu)
    inc = math.degrees(math.acos(max(-1.0, min(1.0, h[2] / hn))))
    node = np.cross([0.0, 0.0, 1.0], h)
    if e < 1e-12:
        # 圆轨道: 近地点幅角无定义, 记 0; 真近点角退化为纬度幅角 (自升交点起算)
        nhat, hhat = node / np.linalg.norm(node), h / hn
        argp, ta = 0.0, math.degrees(math.atan2(np.dot(r, np.cross(hhat, nhat)), np.dot(r, nhat))) % 360.0
    else:
        cosw = float(np.dot(node, evec) / (np.linalg.norm(node) * e))
        cosu = float(np.dot(evec, r) / (e * rn))
        argp = math.degrees(math.acos(max(-1.0, min(1.0, cosw))))
        if evec[2] < 0.0:
            argp = 360.0 - argp
        ta = math.degrees(math.acos(max(-1.0, min(1.0, cosu))))
        if np.dot(r, v) < 0.0:
            ta = 360.0 - ta
    raan = math.degrees(math.atan2(node[1], node[0])) % 360.0
    return dict(a=a, e=e, inc=inc, raan=raan, argp=argp, ta=ta,
                hp=a * (1.0 - e) - re, ha=a * (1.0 + e) - re, period=2.0 * math.pi * math.sqrt(a ** 3 / mu))


def state_from_elements(el, mu):
    """orbit_elements 的逆运算: 由根数反算惯性系 (位置, 速度)."""
    a, e, th = el["a"], el["e"], math.radians(el["ta"])
    o, i, w = (math.radians(el[k]) for k in ("raan", "inc", "argp"))
    p = a * (1.0 - e * e)
    r_pf = np.array([p * math.cos(th) / (1.0 + e * math.cos(th)), p * math.sin(th) / (1.0 + e * math.cos(th)), 0.0])
    hm = math.sqrt(mu * p)
    v_pf = np.array([-mu / hm * math.sin(th), mu / hm * (e + math.cos(th)), 0.0])

    # 近焦点系 -> ECI: 先绕 z 转 omega, 再绕 x 转倾角 i, 最后绕 z 转 Omega (主动旋转)
    def rz(t):
        return np.array([[math.cos(t), -math.sin(t), 0.0], [math.sin(t), math.cos(t), 0.0], [0.0, 0.0, 1.0]])
    rx = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(i), -math.sin(i)], [0.0, math.sin(i), math.cos(i)]])
    rot = rz(o) @ rx @ rz(w)
    return rot @ r_pf, rot @ v_pf


def rotate_ef(r, theta):
    """式 (D-7): 惯性系 -> 地固系的被动旋转 Rz(+theta)."""
    c, s = np.cos(theta), np.sin(theta)
    return np.stack([c * r[..., 0] + s * r[..., 1], -s * r[..., 0] + c * r[..., 1], r[..., 2]], axis=-1)


def subpoint(r, t, omega):
    """式 (D-6): 星下点地理经度 (0~360 度) 与纬度 (度), 地球固连量."""
    ref = rotate_ef(r, omega * np.asarray(t, float))
    rn = np.linalg.norm(r, axis=-1)
    lon = np.degrees(np.arctan2(ref[..., 1], ref[..., 0])) % 360.0
    return lon, np.degrees(np.arcsin(ref[..., 2] / rn))


def downrange(r, r0, re):
    """式 (D-8): 相对发射点初始位置的大圆弧长 m (惯性口径)."""
    cosang = np.sum(r * r0, axis=-1) / (np.linalg.norm(r, axis=-1) * re)
    return re * np.arccos(np.clip(cosang, -1.0, 1.0))
