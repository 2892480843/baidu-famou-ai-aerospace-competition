"""飞行程序: 分段线性函数与时间锚点.

程序角 (PHI/PSI) 与节流比 (Thr) 都是时间的分段线性函数, 端点之外保持端值.
设计变量给出的节点时刻可以挂在飞行时序的锚点上, 由积分器在时序确定后解析成绝对时刻:

    ABS  t = u (秒)                S1   t = u * t_meco
    GAP  t = t_meco + u*(t_ign - t_meco)
    B1   t = t_ign + u*(t_seco1 - t_ign)          u 为相位内的比例 (0~1)
    C2   t = t_seco1 + u*(t_restart - t_seco1)
    B2   t = t_restart + u*(t_f - t_restart)
    R    t = t_restart + u (u 为秒)

节流表的节点只能用 ABS / B1 / R 锚点: 节流自己决定 t_meco 与 t_f, 不能反过来依赖它们.
"""
import bisect
import math

import numpy as np


class Piecewise:
    """一维分段线性函数."""

    __slots__ = ("t", "v")

    def __init__(self, t, v):
        self.t = [float(x) for x in t]
        self.v = [float(x) for x in v]
        if not self.t or len(self.t) != len(self.v):
            raise ValueError("分段线性函数的节点时刻与节点值长度不一致或为空")
        if any(b <= a for a, b in zip(self.t, self.t[1:])):
            raise ValueError(f"节点时刻必须严格递增: {self.t}")

    def __call__(self, t):
        tn, vn = self.t, self.v
        i = bisect.bisect_right(tn, t)
        if i == 0:
            return vn[0]
        if i >= len(tn):
            return vn[-1]
        return vn[i - 1] + (vn[i] - vn[i - 1]) * (t - tn[i - 1]) / (tn[i] - tn[i - 1])

    def integral(self, a, b):
        """定积分 ∫_a^b f dt (解析)."""
        if b <= a:
            return 0.0
        total, tp, vp = 0.0, a, self(a)
        for i in range(bisect.bisect_right(self.t, a), len(self.t)):
            if self.t[i] >= b:
                break
            total += 0.5 * (vp + self.v[i]) * (self.t[i] - tp)
            tp, vp = self.t[i], self.v[i]
        return total + 0.5 * (vp + self(b)) * (b - tp)

    def solve(self, a, target):
        """求 t >= a 使 ∫_a^t f dt = target (f 恒正时唯一); 末节点后端值不为正且未达目标时返回 None."""
        if target <= 0.0:
            return a
        acc, tp, vp = 0.0, a, self(a)
        for i in range(bisect.bisect_right(self.t, a), len(self.t) + 1):
            te, ve = (self.t[i], self.v[i]) if i < len(self.t) else (math.inf, vp)    # 末节点后保持端值
            width = te - tp
            if math.isfinite(width) and acc + 0.5 * (vp + ve) * width < target:
                acc += 0.5 * (vp + ve) * width
                tp, vp = te, ve
                continue
            if not math.isfinite(width):
                return tp + (target - acc) / vp if vp > 0.0 else None
            lo, hi = 0.0, width                   # 段内二分到机器精度
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if acc + 0.5 * (vp + self(tp + mid)) * mid >= target:
                    hi = mid
                else:
                    lo = mid
            return tp + hi
        return None

    def cuts(self, a, b):
        """落在开区间 (a, b) 内的节点时刻."""
        return self.t[bisect.bisect_right(self.t, a):bisect.bisect_left(self.t, b)]

    def array(self, t):
        return np.interp(np.asarray(t, float), self.t, self.v)


def resolve(nodes, tl):
    """把带锚点的节点 ((anchor, u, value), ...) 解析成绝对时刻的 Piecewise; tl 为已确定的时序时刻."""
    pts = []
    for anchor, u, val in nodes:
        if anchor == "ABS":
            tt = u
        elif anchor == "S1":
            tt = u * tl["meco"]
        elif anchor == "GAP":
            tt = tl["meco"] + u * (tl["ign"] - tl["meco"])
        elif anchor == "B1":
            tt = tl["ign"] + u * (tl["seco1"] - tl["ign"])
        elif anchor == "C2":
            tt = tl["seco1"] + u * (tl["restart"] - tl["seco1"])
        elif anchor == "B2":
            tt = tl["restart"] + u * (tl["tf"] - tl["restart"])
        elif anchor == "R":
            tt = tl["restart"] + u
        else:
            raise ValueError(f"未知锚点 {anchor!r}")
        pts.append((tt, val))
    pts.sort(key=lambda p: p[0])
    return Piecewise([p[0] for p in pts], [p[1] for p in pts])


def count_nodes(t, v, tol=1e-9):
    """分段线性折线的有效节点数: 与前一有效节点、后一点共线 (删去不改变函数) 的点不计.

    用于程序角节点数的申报; 整列为 0 的通道记 0 个节点.
    """
    t, v = np.asarray(t, float), np.asarray(v, float)
    if np.all(v == 0.0):
        return 0
    n, last = 1, 0                      # 首节点必计
    for i in range(1, len(t) - 1):
        if abs(v[i] - (v[last] + (v[i + 1] - v[last]) * (t[i] - t[last]) / (t[i + 1] - t[last]))) > tol:
            n += 1
            last = i
    return n + 1                        # 末节点必计
