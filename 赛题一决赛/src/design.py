"""设计向量与飞行程序的相互转换.

设计向量由 "布局" (LAYOUTS) 决定, 布局描述各通道的节点放在哪里:

  俯仰 PHI  t=0 (固定 90 度) -> 一级若干自由节点 (时刻用增量保证先后) -> 一级关机 -> 二级一次点火
            -> [一次点火中段] -> 一次关机 -> [滑行中段] -> 二次点火 -> [二次点火中段] -> 入轨
  偏航 PSI  一次关机 -> 二次点火 -> 入轨   (节点都搭在俯仰已有的行上)
  一级节流  单段线性斜坡 (ta, 1.0) -> (TB, eb), 之后保持 eb 至一级关机

主布局 P8Y2: 俯仰 8 个节点 (t=0、一级 2 个自由节点、一级关机、二级点火、一次关机、二次点火、入轨) + 偏航 2 个节点
(一次关机、二次点火); 加 2 个节流节点后程序表共 10 行. 节点数的两种读法 (程序表行数 / 两通道折点合计, 偏航 "先平后斜"
算 4 个折点) 都满足. 不用偏航的 P10Y0 程序表 12 行、折点 10 个, 但在扁平族末端 (tb1 > 193.5 s) 攻角约束压不住, 载荷低约 130 kg;
P10Y2 载荷更高但折点合计 14 个, 只满足程序表行数的读法, 作为备选. 其余布局用于节点数的敏感性分析.
"""
import numpy as np

from .program import Piecewise
from .simulate import Program

TB = 152.5                                  # 一级节流斜坡终点 s (早于任何可能的一级关机时刻)

# 布局: s1 = 一级自由节点数; b1 / c2 / b2 = 各相位中段节点 (相位内比例, 至多一个); psi = 偏航节点组
LAYOUTS = {
    "P9Y3": dict(s1=3, b1=(), c2=(), b2=(), psi=True),
    "P9Y0": dict(s1=3, b1=(), c2=(), b2=(), psi=False),
    "P10Y2": dict(s1=4, b1=(), c2=(), b2=(), psi="er"),      # 备选: 俯仰 10 + 偏航 2 (两通道折点合计 14)
    "P8Y0": dict(s1=2, b1=(), c2=(), b2=(), psi=False),
    "P10Y0": dict(s1=4, b1=(), c2=(), b2=(), psi=False),
    "P8Y2": dict(s1=2, b1=(), c2=(), b2=(), psi="er"),       # 主布局: 俯仰 8 + 偏航 2 (折点合计 12, 程序表 10 行)
    "P8Y2T": dict(s1=2, b1=(), c2=(), b2=(), psi="er", tq="4n"),   # 同上, 节流改为 4 节点 (降推结束即转入斜坡): 程序表 12 行
    "P11Y0": dict(s1=4, b1=(0.5,), c2=(), b2=(), psi=False),
    "P12Y0": dict(s1=4, b1=(0.5,), c2=(0.5,), b2=(), psi=False),
    "P12Y3": dict(s1=4, b1=(0.5,), c2=(), b2=(), psi=True),
    "P13Y0": dict(s1=4, b1=(0.5,), c2=(0.5,), b2=(0.5,), psi=False),
    "P14Y3": dict(s1=5, b1=(0.5,), c2=(0.5,), b2=(), psi=True),
    "P15Y3": dict(s1=5, b1=(0.5,), c2=(0.5,), b2=(0.5,), psi=True),
    # 带 "节流斗" (跨声速 / 最大动压段降推, tq=True: 斗 + 斜坡共 5 个节流节点) 的布局: 程序表行数超过 12, 只能满足折点读法
    "P13Y0T": dict(s1=4, b1=(0.5,), c2=(0.5,), b2=(0.5,), psi=False, tq=True),
    "P13Y3T": dict(s1=4, b1=(0.5,), c2=(0.5,), b2=(0.5,), psi=True, tq=True),
    "P15Y3T": dict(s1=5, b1=(0.5,), c2=(0.5,), b2=(0.5,), psi=True, tq=True),
}
TQ_HALF = 8.0                                                # 节流斗的半宽 s: (tq - 8, 1.0) -> (tq, eq) -> (tq + 8, 1.0)
_S1_TKEYS = ("t1", "dt2", "dt3", "dt4", "dt5")              # 一级自由节点: 首节点时刻与其后的时间增量
_S1_KEYS = ("p1", "p2", "p3", "p3b", "p3c")                 # 对应的俯仰角
_MID = dict(p_b1="b1", p_c="c2", p_b2="b2")                 # 相位中段节点
_PSI_SETS = {True: ("y_e1", "y_r", "y_f"), "er": ("y_e1", "y_r"), "e": ("y_e1",), False: ()}
_PSI_ANCHORS = dict(y_e1=("B1", 1.0), y_r=("R", 0.0), y_f=("B2", 1.0))

# 各分量的 (下界, 上界, 中心差分步长, 尺度)
_COMMON = [
    ("mpl", 3000.0, 20000.0, 1.0, 1000.0),          # 载荷 kg
    ("az", 38.0, 48.0, 0.01, 1.0),                  # 发射方位角 deg
    ("tb1", 20.0, 199.0, 0.02, 10.0),               # 二级一次点火时长 s (二级满推总时长 199.37 s)
    ("tcoast", 1.0, 4000.0, 0.05, 100.0),           # 滑行时长 s
]
_TIME = dict(t1=(1.0, 45.0, 0.02, 10.0), dt2=(1.0, 50.0, 0.02, 10.0), dt3=(1.0, 105.0, 0.02, 10.0),
             dt4=(1.0, 100.0, 0.02, 10.0), dt5=(1.0, 90.0, 0.02, 10.0))
_VAL = dict(p1=(50.0, 90.0, 0.01, 10.0), p2=(0.0, 90.0, 0.01, 10.0), p3=(-10.0, 80.0, 0.01, 10.0),
            p3b=(-10.0, 80.0, 0.01, 10.0), p3c=(-10.0, 70.0, 0.01, 10.0),
            p4=(-15.0, 60.0, 0.01, 10.0), p_ign=(-15.0, 60.0, 0.01, 10.0), p_b1=(-15.0, 45.0, 0.01, 10.0),
            p_end1=(-15.0, 30.0, 0.01, 10.0), p_c=(-30.0, 30.0, 0.01, 5.0), p_r=(-30.0, 30.0, 0.01, 5.0),
            p_b2=(-30.0, 30.0, 0.01, 5.0), p_f=(-30.0, 30.0, 0.01, 5.0),
            y_e1=(-8.0, 8.0, 0.01, 2.0), y_r=(-12.0, 20.0, 0.01, 5.0), y_f=(-12.0, 20.0, 0.01, 5.0),
            ta=(20.0, 151.0, 0.02, 10.0), eb=(0.52, 1.0, 1e-4, 0.05),
            tq=(25.0, 110.0, 0.02, 5.0), eq=(0.52, 1.0, 1e-4, 0.05))   # 节流斗: 中心时刻 s 与深度

LAYOUT = None
SPEC = []
NAMES = []
INDEX = {}
N = 0
SCALE = None


def use_layout(name):
    """选定布局并生成分量表 SPEC = [(name, lo, hi, 差分步长, 尺度)]. 所有进程须用同一布局."""
    global LAYOUT, SPEC, NAMES, INDEX, N, SCALE
    lay = LAYOUTS[name]
    spec = list(_COMMON)
    spec += [(k,) + _TIME[k] for k in _S1_TKEYS[:lay["s1"]]]
    spec += [(k,) + _VAL[k] for k in _S1_KEYS[:lay["s1"]]]
    for key in ("p4", "p_ign", "p_b1", "p_end1", "p_c", "p_r", "p_b2", "p_f"):
        if key not in _MID or lay[_MID[key]]:
            spec.append((key,) + _VAL[key])
    spec += [(k,) + _VAL[k] for k in _PSI_SETS[lay["psi"]]]
    spec += ([] if lay.get("tq") == "4n" else [("ta",) + _VAL["ta"]]) + [("eb",) + _VAL["eb"]]   # 一级节流斜坡起点 s 与末端节流比
    if lay.get("tq"):                                    # 节流斗: 中心时刻 s 与深度 ("4n" 型没有斜坡起点 ta)
        spec += [("tq",) + _VAL["tq"], ("eq",) + _VAL["eq"]]
    LAYOUT, SPEC = dict(lay, name=name), spec
    NAMES = [s[0] for s in SPEC]
    INDEX = {n: i for i, n in enumerate(NAMES)}
    N = len(SPEC)
    SCALE = np.array([s[4] for s in SPEC])


def node_list(layout=None):
    """当前布局各程序角节点的定义: 俯仰 [(设计分量名或 None, 锚点, 锚点参数), ...], 偏航同理."""
    lay = LAYOUT if layout is None else LAYOUTS[layout]
    phi = [(None, "ABS", 0.0)] + [(_S1_KEYS[k], "T%d" % k, 0.0) for k in range(lay["s1"])]   # (角度分量名, 锚点, 参数)
    phi += [("p4", "S1", 1.0), ("p_ign", "B1", 0.0)] + [("p_b1", "B1", f) for f in lay["b1"]] + [("p_end1", "B1", 1.0)]
    phi += [("p_c", "C2", f) for f in lay["c2"]] + [("p_r", "R", 0.0)] + [("p_b2", "B2", f) for f in lay["b2"]] + [("p_f", "B2", 1.0)]
    return phi, [(k, _PSI_ANCHORS[k][0], _PSI_ANCHORS[k][1]) for k in _PSI_SETS[lay["psi"]]]   # 偏航节点同序: (分量名, 锚点, 参数)


def node_time(anchor, u, tl, x=None):
    """节点锚点 -> 绝对时刻. 一级自由节点 ("T<k>") 的时刻取自设计向量 x."""
    if anchor == "ABS":
        return u
    if anchor[0] == "T":
        return sum(float(x[INDEX[k]]) for k in _S1_TKEYS[:int(anchor[1:]) + 1])
    return {"S1": u * tl["meco"], "B1": tl["ign"] + u * (tl["seco1"] - tl["ign"]), "R": tl["restart"] + u,
            "C2": tl["seco1"] + u * (tl["restart"] - tl["seco1"]), "B2": tl["restart"] + u * (tl["tf"] - tl["restart"])}[anchor]


def to_program(x):
    """设计向量 -> Program (节点带时间锚点, 由积分器在时序确定后解析成绝对时刻)."""
    v = {n: float(x[i]) for n, i in INDEX.items()}
    phi_nodes, psi_nodes = node_list()
    phi = tuple((( "ABS", node_time(a, u, None, x)) if a[0] == "T" else (a, u)) + (90.0 if k is None else v[k],)
                for k, a, u in phi_nodes)                     # 一级自由节点直接给出绝对时刻, 其余挂时序锚点
    psi = tuple((a, u, v[k]) for k, a, u in psi_nodes) or None
    dip = ([("ABS", v["tq"] - TQ_HALF, 1.0), ("ABS", v["tq"], v["eq"]), ("ABS", v["tq"] + TQ_HALF, 1.0)]
           if LAYOUT.get("tq") else [])                    # 最大动压段降推 (跨声速 / 最大动压段), 之后回到满推
    if LAYOUT.get("tq") == "4n":                           # 4 节点型: 降推结束的时刻就是斜坡起点
        thr1 = dip + [("ABS", TB, v["eb"])]
    else:
        thr1 = dip + ([("ABS", v["ta"], 1.0)] if "ta" in v else []) + [("ABS", TB, v["eb"])]
    return Program(phi=phi, tb1=v["tb1"], tcoast=v["tcoast"], psi=psi, thr1=tuple(thr1), thr2=None)


def fit_values(x, tl, target_phi, target_psi=None, windows=None, step=0.25):
    """把给定的程序角时间曲线按加权最小二乘投影到当前布局的节点上, 只改写节点的角度值 (时刻不变).

    target_phi / target_psi: 时刻 (s) -> 角度 (deg) 的可调用对象; windows: 计入拟合的时段 [(a, b)],
    缺省为三个点火段 (滑行段无推力, 程序角取值不影响弹道). 返回新的设计向量.
    """
    x = np.asarray(x, float).copy()
    if windows is None:
        windows = [(0.0, tl["meco"]), (tl["ign"], tl["seco1"]), (tl["restart"], tl["tf"])]
    phi_nodes, psi_nodes = node_list()
    for nodes, target in ((phi_nodes, target_phi), (psi_nodes, target_psi)):
        if target is None or not nodes:
            continue
        times = np.array([node_time(a, u, tl, x) for _, a, u in nodes])
        known = [n for n, _, _ in nodes if n is not None]
        rows, rhs = [], []
        for a, b in windows:
            for t in np.arange(a, b, step):
                j = int(np.searchsorted(times, t, side="right") - 1)
                j = min(max(j, 0), len(times) - 2)
                if times[j + 1] - times[j] < 1e-9:
                    continue
                w = min(1.0, max(0.0, (t - times[j]) / (times[j + 1] - times[j])))   # 首末节点之外取端点值 (与分段线性的延拓一致)
                row = np.zeros(len(known))
                for name, frac in ((nodes[j][0], 1.0 - w), (nodes[j + 1][0], w)):
                    if name is not None:
                        row[known.index(name)] += frac        # 固定节点 (t=0, 90 度) 的贡献移到右端
                offset = sum(90.0 * frac for name, frac in ((nodes[j][0], 1.0 - w), (nodes[j + 1][0], w)) if name is None)
                rows.append(row)
                rhs.append(float(target(t)) - offset)
        A, b = np.array(rows), np.array(rhs)
        vals = np.linalg.lstsq(A, b, rcond=None)[0]
        for name, val in zip(known, vals):
            x[INDEX[name]] = float(val)
    return x


FLIP_KEYS = ("y_r", "y_f")                                # 二次点火及其后的偏航节点


def flip_yaw(x):
    """程序角参考系越过 90 度航程后的处理.

    式 (4-11) 的参考方向 q 是瞄准方向 e_A0 在当地水平面的投影; 飞行器沿瞄准方向飞过 90 度航程后, q 反向.
    要保持推力方向不变, 二次点火起的偏航节点须加 180 度 (滑行段无推力, 中间的线性过渡不影响弹道).
    """
    x = np.array(x, float)
    for k in FLIP_KEYS:
        if k in INDEX:
            x[INDEX[k]] += 180.0
    return x


def stage1_last_node(x):
    """一级最后一个自由节点的时刻 (须早于一级关机)."""
    return sum(x[INDEX[k]] for k in _S1_TKEYS[:LAYOUT["s1"]])


def bounds():
    """各分量的 (下界, 上界)."""
    return [(s[1], s[2]) for s in SPEC]


def free_mask(fixed=()):
    return np.array([n not in fixed for n in NAMES])


def fd_steps(fixed=()):
    """各分量的中心差分物理步长 (被固定的分量为 0)."""
    return np.array([s[3] if s[0] not in fixed else 0.0 for s in SPEC])


def scales():
    """各分量的尺度 (优化在 x / scale 的归一化空间里进行)."""
    return SCALE.copy()


def throttle_column(res):
    """节流列: 由一、二级两张节流表拼成一条分段线性指令 (表 3-6 的 Thr 列).

    一级段用一级节点 (末端在一级关机时刻再放一个节点), 二级两个点火段用二级节点; 关机与滑行段只在
    两端取值 (发动机不工作, 取值不影响推力), 整列落在节流范围内. 返回 Piecewise.
    """
    one = Piecewise([0.0], [1.0])
    thr1, thr2 = res.tabs["thr1"] or one, res.tabs["thr2"] or one
    tl = res.tl
    nodes = [(t, v) for t, v in zip(thr1.t, thr1.v) if 0.0 < t < tl["meco"]]
    nodes.append((tl["meco"], thr1(tl["meco"])))
    for a, b in ((tl["ign"], tl["seco1"]), (tl["restart"], tl["tf"])):
        nodes.append((a, thr2(a)))
        nodes += [(t, v) for t, v in zip(thr2.t, thr2.v) if a < t < b]
        nodes.append((b, thr2(b)))
    return Piecewise(*_unique(nodes))


def program_table(res):
    """合成程序表 (表 3-6): 各通道节点时刻取并集, 每个通道在这些时刻的值由它自己的分段线性函数给出.

    返回 [t, PHI, PSI, Thr] 行. traj 的推力列与校验器的重放都以这张表的 Thr 列为准 (throttle_column).
    """
    phi, psi, eta = res.tabs["phi"], res.tabs["psi"], throttle_column(res)
    times = _unique([(t, 0.0) for pw in (phi, psi, eta) if pw is not None for t in pw.t] + [(res.tl["tf"], 0.0)])
    return [[t, phi(t), psi(t) if psi is not None else 0.0, eta(t)] for t in times[0]]


def _unique(pts):
    """按时刻排序并去掉重复时刻 (1e-9 s 内), 返回 ([t...], [v...])."""
    out = []
    for t, v in sorted(pts):
        if out and abs(t - out[-1][0]) < 1e-9:
            out[-1] = (out[-1][0], v)
        else:
            out.append((t, v))
    return [p[0] for p in out], [p[1] for p in out]


use_layout("P8Y2")
