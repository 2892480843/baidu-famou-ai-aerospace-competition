"""弹道评估器: 设计向量 -> 载荷、终端残差、过程约束峰值; 多进程并行批量求值.

接口同时供本地优化器与命令行使用: python -m src.evaluate design.json [数据包目录]
"""
import dataclasses
import json
import multiprocessing as mp
import os
import sys
from pathlib import Path

import numpy as np

from . import aero, design, params, simulate

# 内缩后的过程约束限值 (规则限值: 40 kPa / 3 度 / 8 度 / 4 g / 12 g / 2 g / 5 度每秒)
TIGHT = dict(q=39.8e3, alp_tr=2.9, alp=7.9, nx1=3.98, nx2=11.8, ny=1.9, rate=4.8)
TARGET = dict(h=500e3, v=7612.6, gamma=0.0, inc=55.0)      # 名义入轨: 500 km 圆轨道, 55 度
TOL1 = dict(dh=100.0, dv=0.5, dgamma=0.005, dinc=0.005)    # 终端残差通过线 = 规则容差的 1%
NTOL = 1e-5                                              # 内缩限值的数值容差 (相对): 步长与舍入引起的峰值差在 1e-5 量级
MET_KEYS = ("qmax", "alp_tr", "alp_max", "nx1", "nx2", "nymax", "nzmax", "alp_rate", "eta_min", "eta_max", "mass_err",
            "t_qmax", "t_alp_tr", "t_alp_max", "t_nx1", "t_nx2", "t_nymax", "t_alp_rate")
INK = dict(qmax="q", alp_max="alp", alp_tr="alp_tr", nx1="nx1", nx2="nx2", nymax="ny", alp_rate="rate")

_SIM = None
_ROOT = None


def make_simulator(pack, layout="P8Y2", override=None):
    """新建一个积分器. override: 对火箭参数的改动 {字段: 新值} (敏感性分析用), 不碰当前进程的单例."""
    design.use_layout(layout)
    dp = params.DataPack(Path(pack))
    rocket, _ = dp.load()
    if override:
        rocket = dataclasses.replace(rocket, **override)
    return simulate.Simulator(rocket, aero.AeroTable.load(dp.aero_table))


def _init_worker(pack, layout, override=None):
    global _SIM, _ROOT
    _SIM, _ROOT = make_simulator(pack, layout, override), str(pack)


def get_simulator(pack, layout="P8Y2"):
    """当前进程的积分器单例 (主进程用); 同时选定设计布局."""
    global _SIM, _ROOT
    design.use_layout(layout)
    if _SIM is None or _ROOT != str(pack):
        _init_worker(pack, layout)
    return _SIM


def digest(res, re):
    """把积分结果压成可 pickle 的小字典 (终端量、时序、峰值、事件). 不完整的弹道也带上已有的终端状态."""
    out = dict(ok=res.ok, reason=res.reason, mpl=res.mpl, payload=res.payload() if res.ok else None, tl=dict(res.tl))
    if res.final is not None:
        out["endpoint"] = list(res.endpoint())
        out["met"] = {k: float(res.met[k]) for k in MET_KEYS}
        out["segs"] = res.segs                    # 分节点区间的过程量峰值 (优化器的独立不等式分量)
        out["events"] = [[e["name"], e["t"], float(np.linalg.norm(e["y"][:3]) - re), float(np.linalg.norm(e["y"][3:6])),
                          e["y"][6], e["dm"]] for e in res.events]
    return out


def _fly_and_digest(sim, x, kw):
    """积分一条弹道并压缩成摘要. 程序表非法或状态奇异时返回 "不完整" 的摘要, 不抛异常."""
    try:
        return digest(sim.fly(design.to_program(x), float(x[0]), float(x[1]), **kw), sim.R.re)
    except (ValueError, ZeroDivisionError, OverflowError) as exc:
        return dict(ok=False, reason="%s: %s" % (type(exc).__name__, exc), mpl=float(x[0]), payload=None)


def _fly_task(args):
    x, kw = args
    return _fly_and_digest(_SIM, x, kw)


class Evaluator:
    """并行评估器: workers 个子进程, 每个持有一份积分器与同一设计布局."""

    def __init__(self, pack, layout="P8Y2", workers=None, override=None):
        """override: 对火箭参数的改动 {字段: 新值} (敏感性分析用), 主进程与各工作进程同样生效."""
        design.use_layout(layout)
        self.pack, self.layout = str(pack), layout
        self.override, self.sim = (dict(override) if override else None), None
        self.workers = workers or max(1, min(8, (os.cpu_count() or 2) - 2))
        if mp.parent_process() is not None:          # 子进程内不建池 (spawn 模式下脚本顶层被重复执行时防止递归派生)
            self.workers = 1
        self.pool = None
        self.n_eval = 0
        if self.workers > 1:
            self.pool = mp.get_context("spawn").Pool(self.workers, initializer=_init_worker,
                                                     initargs=(self.pack, layout, self.override))

    def run(self, xs, **kw):
        """批量评估设计向量列表 -> digest 列表 (顺序与输入一致)."""
        xs = [np.asarray(x, float) for x in xs]
        self.n_eval += len(xs)
        if self.pool is not None:
            return self.pool.map(_fly_task, [(x, kw) for x in xs], chunksize=1)
        if self.sim is None or self.override is not None:
            self.sim = make_simulator(self.pack, self.layout, self.override)
        return [_fly_and_digest(self.sim, x, kw) for x in xs]

    def fly(self, x, **kw):
        """单线程完整积分 (导出、出图用), 返回 simulate.Result."""
        sim = get_simulator(self.pack, self.layout) if self.override is None else make_simulator(self.pack, self.layout, self.override)
        return sim.fly(design.to_program(x), float(x[0]), float(x[1]), **kw)

    def close(self):
        if self.pool is not None:
            self.pool.close()
            self.pool.join()
            self.pool = None


def check(out, tol_scale=1.0, tight=None):
    """由 digest 判定可行性 -> (是否可行, 终端偏差, 越界项列表). 终端残差须小于规则容差的 tol_scale 倍."""
    if not out.get("ok"):
        return False, {}, ["不完整:" + out.get("reason", "")]
    tight = tight or TIGHT
    e = out["endpoint"]
    dev = dict(dh=e[0] - TARGET["h"], dv=e[1] - TARGET["v"], dgamma=e[2] - TARGET["gamma"], dinc=e[3] - TARGET["inc"])
    viol = [k for k, lim in INK.items() if out["met"][k] > tight[lim] * (1.0 + NTOL)]
    viol += [k for k in dev if abs(dev[k]) > TOL1[k] * tol_scale]
    return not viol, dev, viol


RULE_BOX = dict(dh=10e3, dv=50.0, dgamma=0.5, dinc=0.5)   # 规则终端容差 (表 4-2): m, m/s, deg, deg


def check_box(out, tight=None):
    """按规则容差盒判定可行性 (终端量落在名义值 +- 容差内即可, 用于容差利用方案的估值) -> (是否可行, 终端偏差, 越界项)."""
    if not out.get("ok"):
        return False, {}, ["不完整:" + out.get("reason", "")]
    tight = tight or TIGHT
    e = out["endpoint"]
    dev = dict(dh=e[0] - TARGET["h"], dv=e[1] - TARGET["v"], dgamma=e[2] - TARGET["gamma"], dinc=e[3] - TARGET["inc"])
    viol = [k for k, lim in INK.items() if out["met"][k] > tight[lim]]
    viol += [k for k in dev if abs(dev[k]) > RULE_BOX[k] * (1.0 - 1e-6)]
    return not viol, dev, viol


def active_set(out, tight=None, tol=0.002):
    """活跃的过程约束: 峰值落在内缩限值的 (1 - tol) 以上的项."""
    tight = tight or TIGHT
    return [k for k, lim in INK.items() if out["met"][k] > (1.0 - tol) * tight[lim]]


def save_design(path, x, extra=None):
    """保存设计: 布局名 + 设计向量 + 附加信息."""
    d = dict(layout=design.LAYOUT["name"], vector={n: float(x[i]) for n, i in design.INDEX.items()})
    if extra:
        d.update(extra)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")


def load_design(path):
    """读取设计 -> (设计向量, 字典)."""
    d = json.loads(Path(path).read_text(encoding="utf-8"))
    design.use_layout(d.get("layout", "P8Y2"))
    return np.array([d["vector"][n] for n in design.NAMES]), d


def main(argv):
    """命令行: python -m src.evaluate <design.json> [数据包目录] —— 输出载荷、终端残差、峰值与可行性 (JSON)."""
    x, _ = load_design(argv[0])
    pack = argv[1] if len(argv) > 1 else str(Path(__file__).resolve().parents[1] / "data")
    sim = get_simulator(pack)
    res = sim.fly(design.to_program(x), float(x[0]), float(x[1]), dt=0.25)
    out = digest(res, sim.R.re)
    out["feasible"], out["terminal_dev"], out["violations"] = check(out)
    print(json.dumps(out, ensure_ascii=False, indent=1))
    return 0 if out["feasible"] else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
