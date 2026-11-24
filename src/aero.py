"""全箭气动系数二维表 c_x(Ma, |alpha|)、c_y(Ma, |alpha|) (赛题说明 4.4 节, 表 A-3 / A-4).

插值规则: Ma 与 |alpha| 方向均线性插值; Ma 钳位到 [0.3, 10], |alpha| 钳位到 12 度, 禁止外插.
"""
import bisect

import numpy as np


class AeroTable:
    def __init__(self, ma, al, cx, cy):
        self.ma = [float(v) for v in ma]
        self.al = [float(v) for v in al]
        self.cx = [[float(v) for v in row] for row in cx]
        self.cy = [[float(v) for v in row] for row in cy]
        self._ma, self._al = np.array(self.ma), np.array(self.al)
        self._cx, self._cy = np.array(self.cx), np.array(self.cy)

    @classmethod
    def load(cls, path):
        """读取数据包 aero_table.csv (列 mach, alpha_deg, cx, cy; # 开头为注释)."""
        ma, al, cx, cy = set(), set(), {}, {}
        with open(path, encoding="utf-8") as f:
            header = None
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = [p.strip() for p in line.split(",")]
                if header is None:
                    header = parts
                    if [p.lower() for p in header] != ["mach", "alpha_deg", "cx", "cy"]:
                        raise ValueError(f"{path}: 表头应为 mach,alpha_deg,cx,cy, 实为 {header}")
                    continue
                m, a, x, y = (float(p) for p in parts)
                ma.add(m)
                al.add(a)
                if (m, a) in cx:
                    raise ValueError(f"{path}: 重复格点 Ma={m}, alpha={a}")
                cx[m, a], cy[m, a] = x, y
        ma, al = sorted(ma), sorted(al)
        if len(cx) != len(ma) * len(al):
            raise ValueError(f"{path}: 气动表不是完整的二维网格")
        return cls(ma, al, [[cx[m, a] for a in al] for m in ma], [[cy[m, a] for a in al] for m in ma])

    def clamp(self, mach, alpha):
        """钳位后的 (Ma, |alpha|)."""
        return (min(max(mach, self.ma[0]), self.ma[-1]),
                min(max(abs(alpha), 0.0), self.al[-1]))

    def __call__(self, mach, alpha):
        """标量: 返回 (c_x, c_y)."""
        ma = min(max(mach, self.ma[0]), self.ma[-1])
        al = min(max(abs(alpha), 0.0), self.al[-1])
        i = min(bisect.bisect_right(self.ma, ma) - 1, len(self.ma) - 2)
        j = min(bisect.bisect_right(self.al, al) - 1, len(self.al) - 2)
        ma0, al0 = self.ma[i], self.al[j]
        tm = (ma - ma0) / (self.ma[i + 1] - ma0)
        ta = (al - al0) / (self.al[j + 1] - al0)
        c0, c1 = 1.0 - tm, 1.0 - ta
        cx, cy = self.cx, self.cy
        return (c0 * c1 * cx[i][j] + tm * c1 * cx[i + 1][j] + c0 * ta * cx[i][j + 1] + tm * ta * cx[i + 1][j + 1],
                c0 * c1 * cy[i][j] + tm * c1 * cy[i + 1][j] + c0 * ta * cy[i][j + 1] + tm * ta * cy[i + 1][j + 1])

    def eval(self, mach, alpha):
        """向量: 返回 (c_x 数组, c_y 数组), 钳位规则同上."""
        ma = np.clip(np.asarray(mach, float), self.ma[0], self.ma[-1])
        al = np.clip(np.abs(np.asarray(alpha, float)), 0.0, self.al[-1])
        i = np.clip(np.searchsorted(self._ma, ma, side="right") - 1, 0, len(self.ma) - 2)
        j = np.clip(np.searchsorted(self._al, al, side="right") - 1, 0, len(self.al) - 2)
        tm = (ma - self._ma[i]) / (self._ma[i + 1] - self._ma[i])
        ta = (al - self._al[j]) / (self._al[j + 1] - self._al[j])
        w = np.array([(1 - tm) * (1 - ta), tm * (1 - ta), (1 - tm) * ta, tm * ta])

        def gather(tab):
            return (w[0] * tab[i, j] + w[1] * tab[i + 1, j] + w[2] * tab[i, j + 1] + w[3] * tab[i + 1, j + 1])
        return gather(self._cx), gather(self._cy)
