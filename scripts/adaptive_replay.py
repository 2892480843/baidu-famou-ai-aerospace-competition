"""自适应高阶积分器对拍 (模型正确性的独立证据): 用 SciPy 的 DOP853 (rtol = 1e-12, atol = 1e-9) 在 verify.py 的独立物理实现上
按程序表重放交付弹道, 与 traj 表逐行比较, 给出交付弹道数值误差的量级.

为什么要有这一条
----------------
独立校验器的重放是定步长四阶 Runge-Kutta (步长 0.1 s), 与交付弹道的最大位置差是 0.25 m 量级. 这个差是两套 RK4
(交付用的积分器与校验器的重放, 步长的切分方式不同) 各自截断误差的叠加, 分不清交付弹道本身的误差有多大.
这里把积分器换成 8 阶、容差收到 1e-12 的自适应方法, 它的结果在 1e-4 m 量级以内可以当作精确解, 与 traj 表的差就是
交付弹道 (RK4, 步长 0.1 s) 的数值误差. 同时把校验器的 RK4 重放在 0.4 / 0.2 / 0.1 s 三档步长下与同一个精确解比较,
看它的误差随步长怎样变化.

做法
----
物理实现只 import verify.py (Pack、derived 等), 不 import 本项目的仿真模块 (src/simulate.py 等), 与校验器同样独立.
时序与校验器的重放相同: 级间分离、二级一次点火 / 关机、二次点火的时刻取自事件表; 一级关机与二级燃尽按质量判据定位,
抛罩按高度判据定位. 积分在程序节点、事件时刻、输出时刻 (traj 表的全部时刻) 之间分段进行, 每段内程序角与节流都是线性的;
段内的事件用 brentq 在 DOP853 的稠密输出上求根.

用法: python scripts/adaptive_replay.py <数据包目录> <交付目录> <队号> [输出 JSON]
退出码: 0 表示完成. 对拍是证据, 不是门槛: 差多大如实写进结果文件.
"""
import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import verify  # noqa: E402

RTOL, ATOL = 1e-12, 1e-9                    # DOP853 的相对与绝对容差
CHECK = (1e-12, 1e-12)                      # 容差自检: 把绝对容差再收紧 1000 倍重算一遍, 两次结果的差是"精确解"自身的不确定度
RK4_STEPS = (0.4, 0.2, 0.1)                 # 校验器的 RK4 重放用来比较的步长 (s); 核验交付文件时用的是 0.1 s
EPS_T = 1e-12                               # 时刻比较的容差 (s), 与校验器的重放相同


def read(folder, team):
    """交付的四份 CSV -> (traj 表头, traj 表, 事件时刻 {事件名: 时刻}, 程序表, 发射方位角)."""
    d = Path(folder)

    def rows(name):
        return [r for r in csv.reader((d / name).read_text(encoding="utf-8").splitlines()) if r]

    tr, evr, pr = rows("traj_%s.csv" % team), rows("events_%s.csv" % team), rows("program_%s.csv" % team)
    return (tr[0], np.array([[float(v) for v in r] for r in tr[1:]]), {r[1]: float(r[2]) for r in evr[1:]},
            np.array([[float(v) for v in r] for r in pr[1:]]), float(tr[-1][tr[0].index("A0[deg]")]))


class AdaptiveReplay:
    """按程序表与数据包用 DOP853 重放 (分段积分, 事件求根). replay() 的返回与 verify.replay 相同: (记录, 时序)."""

    def __init__(self, pk, prog, mpl, az, marks, rtol=RTOL, atol=ATOL):
        tn, phi_n, psi_n, eta_n = prog
        self.pk, self.ea = pk, pk.aim(az)
        self.tn, self.phi_n, self.psi_n, self.eta_n = tn, phi_n, psi_n, eta_n
        self.marks, self.rtol, self.atol = np.array(sorted(set(marks)), float), rtol, atol
        self.n_eval = self.n_seg = 0
        self.rec = {"t": [], "y": []}
        self.y = np.concatenate([pk.r0, np.cross([0.0, 0.0, pk.om], pk.r0), [pk.m1 + pk.m2 + pk.fair + mpl]])
        self.t, self.t_fair, self.fair = 0.0, None, True
        self.m_meco, self.m_end = pk.m1 - pk.mp1 + pk.m2 + pk.fair + mpl, pk.burnout + mpl

    def rhs(self, t, y, eng):
        """状态 x = [r, v, m] 的右端函数, 与 verify.replay 的 acc 相同 (不取辅助量)."""
        self.n_eval += 1
        pk = self.pk
        d = verify.derived(pk, self.ea, y[:3], y[3:6], float(np.interp(t, self.tn, self.phi_n)), float(np.interp(t, self.tn, self.psi_n)))
        eta = float(np.interp(t, self.tn, self.eta_n))
        if eng == 1:
            p_wr, md = eta * (pk.psl + (pk.pvac - pk.psl) * (1.0 - d["p"] / pk.p0)), eta * pk.md1
        elif eng == 2:
            p_wr, md = eta * pk.p2, eta * pk.md2
        else:
            p_wr = md = 0.0
        w = (p_wr * d["b"] + d["aero"]) / y[6]
        return np.concatenate([y[3:6], w - pk.mu * y[:3] / np.linalg.norm(y[:3]) ** 3, [-md]])

    def record(self, t):
        self.rec["t"].append(t)
        self.rec["y"].append(np.array(self.y))

    def run(self, eng, t1, level=None):
        """以发动机状态 eng 把当前状态积分到 t1 (None: 积分到质量降到 level). 沿途在每个记录时刻记录状态. 返回是否燃尽."""
        T = self.marks
        while t1 is None or self.t < t1 - EPS_T:
            t = self.t
            i = int(np.searchsorted(T, t + EPS_T))             # 严格晚于 t 的下一个记录时刻
            mk = T[i] if i < len(T) else None
            if t1 is None:                                   # 积分到燃尽: 以记录时刻为段终点, 没有记录时刻时每 10 s 一段
                end, hit = (mk if mk is not None else t + 10.0), mk is not None
            else:                                            # 这一段的终点是不是记录时刻 (t1 自身由调用方记录)
                hit = mk is not None and mk < t1 - EPS_T
                end = mk if hit else t1
            self.n_seg += 1
            sol = solve_ivp(self.rhs, (t, end), self.y, method="DOP853", rtol=self.rtol, atol=self.atol, args=(eng,), dense_output=True)
            if not sol.success:
                raise RuntimeError("DOP853 在 [%g, %g] s 上没有积分成功: %s" % (t, end, sol.message))
            y_end = sol.y[:, -1]
            if eng and level is not None and self.y[6] > level >= y_end[6]:      # 燃尽: 质量在段内降到判据值
                te = brentq(lambda s: sol.sol(s)[6] - level, t, end, xtol=1e-12, rtol=1e-14)
                self.y, self.t = sol.sol(te), te
                return True
            if self.fair and np.linalg.norm(self.y[:3]) - self.pk.re < self.pk.fair_h <= np.linalg.norm(y_end[:3]) - self.pk.re:
                te = brentq(lambda s: np.linalg.norm(sol.sol(s)[:3]) - self.pk.re - self.pk.fair_h, t, end, xtol=1e-12, rtol=1e-14)
                self.y, self.t, self.t_fair, self.fair = sol.sol(te), te, te, False
                self.record(te)                                # 抛离前
                self.y[6] -= self.pk.fair
                self.record(te)                                # 抛离后; 这一段剩下的部分下一轮接着积分
                continue
            self.y, self.t = y_end.copy(), end                 # 段末把时刻对齐到该点 (与校验器的重放相同)
            if hit:
                self.record(end)
        return False

    def replay(self, t_sep, t_ign, t_seco1, t_restart):
        """事件序列与 verify.replay 相同."""
        self.record(0.0)
        self.run(1, None, self.m_meco)
        tl = dict(meco=self.t)
        self.record(tl["meco"])                               # 一级关机 (燃尽)
        self.run(0, t_sep)
        self.record(t_sep)                                    # 分离前
        self.y[6] -= self.pk.drop1
        self.record(t_sep)                                    # 分离后
        self.run(0, t_ign)
        self.record(t_ign)
        self.run(2, t_seco1)
        self.record(t_seco1)
        self.run(0, t_restart)
        self.record(t_restart)
        self.run(2, None, self.m_end)
        tl["tf"] = self.t
        self.record(tl["tf"])
        return dict(t=np.array(self.rec["t"]), y=np.array(self.rec["y"])), tl


def match(rt, ry, T, M):
    """重放记录与 traj 各行的对应关系 (与校验器相同): 1e-3 s 内质量最接近的那条记录 (抛离前、后各有一条)."""
    idx = np.empty(len(T), dtype=int)
    for j in range(len(T)):
        cand = np.where(np.abs(rt - T[j]) < 1e-3)[0]
        if not len(cand):
            cand = np.array([int(np.argmin(np.abs(rt - T[j])))])
        idx[j] = cand[int(np.argmin(np.abs(ry[cand, 6] - M[j])))]
    return idx


def row_diff(a, b):
    """两组状态 (n, 7) 的逐行差 -> (位置差 m, 速度差 m/s, 质量差 kg)."""
    return np.linalg.norm(a[:, :3] - b[:, :3], axis=1), np.linalg.norm(a[:, 3:6] - b[:, 3:6], axis=1), np.abs(a[:, 6] - b[:, 6])


def peak(d, t):
    k = int(np.argmax(d))
    return dict(max=float(d[k]), t=float(t[k]))


def run(data, folder, team):
    """做一遍对拍 -> 可写成 JSON 的结果字典."""
    t0 = time.perf_counter()
    head, traj, ev, prog, az = read(folder, team)
    col = {k: traj[:, i] for i, k in enumerate(verify.TRAJ_HEADER)}
    T, M = col["T[s]"], col["M[kg]"]
    state = np.column_stack([traj[:, 1:7], M])              # traj 各行的状态 [x, y, z, vx, vy, vz, m]
    pk = verify.Pack(data)
    mpl = M[-1] - pk.burnout
    t_meco, t_sep, t_ign, t_fair, t_seco1, t_restart, t_f = (ev[k] for k in verify.EVENTS[1:])
    marks = sorted(set(np.unique(T).tolist()) | set(prog[:, 0].tolist()))     # 记录时刻: traj 的全部时刻加程序节点 (与校验器相同)

    rep = AdaptiveReplay(pk, (prog[:, 0], prog[:, 1], prog[:, 2], prog[:, 3]), mpl, az, marks)
    rec, tl = rep.replay(t_sep, t_ign, t_seco1, t_restart)
    ta0 = time.perf_counter() - t0
    rt, ry = rec["t"], rec["y"]
    idx = match(rt, ry, T, M)
    dp, dv, dm = row_diff(ry[idx], state)
    rep2 = AdaptiveReplay(pk, (prog[:, 0], prog[:, 1], prog[:, 2], prog[:, 3]), mpl, az, marks, *CHECK)     # 容差自检
    rec2 = rep2.replay(t_sep, t_ign, t_seco1, t_restart)[0]
    cp, cv, _ = row_diff(rec2["y"][match(rec2["t"], rec2["y"], T, M)], ry[idx])
    d = verify.derived(pk, pk.aim(az), ry[-1, :3], ry[-1, 3:6], float(np.interp(tl["tf"], prog[:, 0], prog[:, 1])),
                       float(np.interp(tl["tf"], prog[:, 0], prog[:, 2])))
    out = dict(
        method="SciPy solve_ivp 的 DOP853 (8 阶, 自适应步长), rtol = %g, atol = %g; 在程序节点、事件时刻、输出时刻之间分段积分, " % (RTOL, ATOL)
               + "级间分离与二级两次点火的时刻取自事件表, 一级关机与二级燃尽按质量判据、抛罩按高度判据在稠密输出上用 brentq 求根; "
               "容差自检: 绝对容差收紧到 %g 再算一遍, adaptive.check 是两次结果的差" % CHECK[1],
        source=dict(folder=str(folder), team=team, rows=int(len(T)), marks=len(marks), payload_kg=mpl, azimuth_deg=az),
        tolerance=dict(rtol=RTOL, atol=ATOL, check_atol=CHECK[1]),
        adaptive=dict(
            seconds=ta0, segments=rep.n_seg, rhs_evals=rep.n_eval, records=int(len(rt)), exact_rows=int(np.sum(np.abs(rt[idx] - T) < 1e-3)),
            pos=peak(dp, T), vel=peak(dv, T), mass_kg=float(dm.max()), mass_t=float(T[int(np.argmax(dm))]),
            terminal=dict(dh=float(np.linalg.norm(ry[-1, :3]) - pk.re - traj[-1, 7]), dv=float(d["vi"] - traj[-1, 11]),
                          dgamma=float(d["gam"] - traj[-1, 12]), dinc=float(d["inc"] - traj[-1, 13])),
            events=dict(meco_dt=tl["meco"] - t_meco, fair_dt=rep.t_fair - t_fair, tf_dt=tl["tf"] - t_f),
            at_events=dict(meco_pos=float(dp[np.argmin(np.abs(T - t_meco))]), fair_pos=float(dp[np.argmin(np.abs(T - t_fair))]),
                           tf_pos=float(dp[-1]), tf_vel=float(dv[-1])),
            check=dict(rtol=CHECK[0], atol=CHECK[1], pos=peak(cp, T), vel=peak(cv, T))),
            check=dict(rtol=CHECK[0], atol=CHECK[1], pos=peak(cp, T), vel=peak(cv, T)),
        rk4=[])
    for dt in RK4_STEPS:                                     # 校验器的 RK4 重放: 对交付表、对精确解
        t1 = time.perf_counter()
        rp, tl4 = verify.replay(pk, (prog[:, 0], prog[:, 1], prog[:, 2], prog[:, 3]), mpl, az, t_sep, t_ign, t_seco1, t_restart, dt, marks)
        r4t, r4 = np.array(rp["t"]), np.array(rp["y"])
        i4 = match(r4t, r4, T, M)
        a, b, c = row_diff(r4[i4], state)
        e, f, _ = row_diff(r4[i4], ry[idx])
        out["rk4"].append(dict(dt=dt, seconds=time.perf_counter() - t1,
                               vs_traj=dict(pos=peak(a, T), vel=peak(b, T), mass_kg=float(c.max())),
                               vs_adaptive=dict(pos=peak(e, T), vel=peak(f, T)), tf_dt=tl4["tf"] - tl["tf"], meco_dt=tl4["meco"] - tl["meco"]))
    out["seconds"] = time.perf_counter() - t0
    return out


def brief(out):
    """一行结论 (控制台与日志用)."""
    a, r = out["adaptive"], {z["dt"]: z for z in out["rk4"]}
    return ("DOP853 对交付弹道: 最大位置差 %.4f m, 速度差 %.6f m/s, 入轨时刻差 %+.2e s; 校验器 RK4 (0.1 s) 对交付表 %.3f m, 对 DOP853 %.3f m; "
            "容差自检 (差的最大值) %.1e m; %.0fs" % (
                a["pos"]["max"], a["vel"]["max"], a["events"]["tf_dt"], r[0.1]["vs_traj"]["pos"]["max"], r[0.1]["vs_adaptive"]["pos"]["max"],
                a["check"]["pos"]["max"], out["seconds"]))


def main(argv=None):
    ap = argparse.ArgumentParser(description="自适应高阶积分器 (DOP853) 在独立物理实现上重放交付弹道, 与 traj 表逐行对比")
    ap.add_argument("--data", required=True, help="数据包目录")
    ap.add_argument("--dir", required=True, help="交付文件所在目录")
    ap.add_argument("--id", required=True, help="队号 (文件名后缀)")
    ap.add_argument("--json", default=None, help="结果输出路径 (缺省写到交付目录上级的 analysis/adaptive_replay.json)")
    args = ap.parse_args(argv)
    folder = Path(args.dir)
    out_json = Path(args.json) if args.json else (folder.parent / "analysis" / "adaptive_replay.json" if folder.name == "submission"
                                                  else folder / "adaptive_replay.json")
    out = run(args.data, folder, args.id)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(brief(out))
    print("结果写在 %s" % out_json)
    return 0


if __name__ == "__main__":
    sys.exit(main())
