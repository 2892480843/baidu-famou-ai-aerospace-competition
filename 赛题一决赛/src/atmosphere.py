"""US Standard Atmosphere 1976, 按几何高度直接取值.

口径 (赛题说明 4.3 节): 把几何高度直接代入分层公式, 不作位势高度换算;
86 km 以上密度取零、气动关闭. 压强在 86 km 以上按顶层等温外推, 只供一级推力的
高度压差修正使用 (式 4-7) —— 那里压强已只有约 0.3 Pa, 对推力的影响在 1e-3 kN 量级.
"""
import bisect
import math

import numpy as np

H_CUT = 86000.0    # 气动截断高度 m (constraints.txt [conventions])

# 分层常数 (基准几何高度 m, 基准温度 K, 温度梯度 K/m), 取自 US76 分层表
LAYERS = ((0.0, 288.15, -6.5e-3), (11000.0, 216.65, 0.0), (20000.0, 216.65, 1.0e-3),
          (32000.0, 228.65, 2.8e-3), (47000.0, 270.65, 0.0), (51000.0, 270.65, -2.8e-3),
          (71000.0, 214.65, -2.0e-3))


def _layer_p(p_base, t_base, lapse, h_base, h, g0, r_air):
    """等压面关系: 由层底压强求层内高度 h 处的压强."""
    if lapse == 0.0:
        return p_base * math.exp(-g0 * (h - h_base) / (r_air * t_base))
    temp = t_base + lapse * (h - h_base)
    return p_base * (temp / t_base) ** (-g0 / (r_air * lapse))


class Atmosphere:
    """分层大气. 标量接口 at(h) 供积分器使用, 向量接口 state(h) 供列导出与校验使用."""

    def __init__(self, r_air, gamma_air, g0, p0):
        self.r_air, self.gamma_air, self.g0, self.p0 = r_air, gamma_air, g0, p0
        self.hb, self.tb, self.lb, self.pb = [], [], [], []
        p = p0
        for i, (h, t, lapse) in enumerate(LAYERS):
            if i > 0:
                hp, tp, lp = LAYERS[i - 1]
                p = _layer_p(p, tp, lp, hp, h, g0, r_air)
            self.hb.append(h)
            self.tb.append(t)
            self.lb.append(lapse)
            self.pb.append(p)
        # 顶层在 86 km 处的状态, 用于截断以上的等温外推
        h, t, lapse = LAYERS[-1]
        self.t_cut = t + lapse * (H_CUT - h)
        self.p_cut = _layer_p(self.pb[-1], t, lapse, h, H_CUT, g0, r_air)
        self.k_cut = g0 / (r_air * self.t_cut)
        self._nh = np.array(self.hb)
        self._tb, self._lb, self._pb = np.array(self.tb), np.array(self.lb), np.array(self.pb)

    def at(self, h):
        """标量: 高度 h 处的 (密度 kg/m^3, 声速 m/s, 压强 Pa). h<0 按 0 计."""
        if h >= H_CUT:
            return 0.0, 0.0, self.p_cut * math.exp(-(h - H_CUT) * self.k_cut)
        if h < 0.0:
            h = 0.0
        k = bisect.bisect_right(self.hb, h) - 1
        hb, tb, lapse, pb = self.hb[k], self.tb[k], self.lb[k], self.pb[k]
        temp = tb + lapse * (h - hb)
        if lapse == 0.0:
            p = pb * math.exp(-self.g0 * (h - hb) / (self.r_air * tb))
        else:
            p = pb * (temp / tb) ** (-self.g0 / (self.r_air * lapse))
        return p / (self.r_air * temp), math.sqrt(self.gamma_air * self.r_air * temp), p

    def state(self, h):
        """向量: 高度数组 h 处的 (密度, 声速, 压强). 86 km 以上 rho=0、声速记 0, 压强外推."""
        h = np.maximum(np.asarray(h, float), 0.0)
        hl = np.minimum(h, H_CUT)                      # 截断以上的分层量无定义, 只对以下部分求值
        k = np.clip(np.searchsorted(self._nh, hl, side="right") - 1, 0, len(self.hb) - 1)
        hb, tb, lb, pb = self._nh[k], self._tb[k], self._lb[k], self._pb[k]
        temp = tb + lb * (hl - hb)
        iso = lb == 0.0
        p = np.where(iso, pb * np.exp(-self.g0 * (hl - hb) / (self.r_air * tb)),
                     pb * (temp / tb) ** np.where(iso, 0.0, -self.g0 / (self.r_air * np.where(iso, 1.0, lb))))
        above = h >= H_CUT
        if above.any():
            p = np.where(above, self.p_cut * np.exp(-(h - H_CUT) * self.k_cut), p)
            temp = np.where(above, 1.0, temp)
            rho = np.where(above, 0.0, p / (self.r_air * temp))
            sound = np.where(above, 0.0, np.sqrt(self.gamma_air * self.r_air * temp))
            return rho, sound, p
        return p / (self.r_air * temp), np.sqrt(self.gamma_air * self.r_air * temp), p
