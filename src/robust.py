"""鲁棒设计权衡 (报告 8.5 节): 风致约束越界的裕度要多大、花多少载荷.

8.3 节的打靶说明开环程序对风几乎没有裕度, 但只给了 "坏消息". 这里回答三个工程问题:
  1. 要多大裕度   把越界概率压到目标值 (90% / 95% / 99% 的样本不越界), 名义峰值离规则限值至少要留多少.
  2. 花多少载荷   在安全起点上把动压与跨声速攻角的限值同时收紧 2% / 4% / 6%, 重新优化后的载荷 (灵敏度存档里的三个情形).
  3. 这样的设计   按目标裕度收紧限值、从定稿设计出发求解一次, 得到风鲁棒备选方案 (design/robust.json, 由 scripts/robust_design.py
                  求解并存档); 一键流程读存档, 把它导出成四份 CSV 并过独立校验器, 再对它做一次风打靶 (design/robust_wind_mc.json).

裕度的算法
  风致增量 = 样本峰值 − 名义峰值 (逐样本, 存在打靶存档里); 取它的 90% / 95% / 99% 分位数 delta. 名义峰值不超过 "规则限值 − delta" 时,
  越界概率不超过 10% / 5% / 1%. 假设增量是加性的: 近似不随名义峰值变化 (限值收紧后弹道略有改变, 增量也会跟着变一点;
  对风鲁棒备选方案再打靶一次, 就是对这条假设的检验).
两种峰值口径 (与 4.2 节相同): traj 表列峰值 (0.5 s 采样的表里的最大值, 按表复算时看到的数) 与积分器峰值 (步中点采样的真峰值,
设计时的内缩限值按它定). 所需裕度两种口径都算; 设计时取较大的一个, 按哪种口径看都成立.
主口径取 "只含随机部分" 那组样本: 发射前按当日风做了风修正之后剩下的散布, 是设计裕度要盖住的部分.
"""
import numpy as np

LEVELS = (0.90, 0.95, 0.99)               # 目标: 这么多比例的风样本不越界
KEYS = ("qmax", "alp_tr")                 # 打靶里有越界的两项约束 (其余各项没有或只有百分之几, 列出即可)
CONV = (("peaks", "constraints"), ("peaks_integrator", "constraints_integrator"))     # (逐样本峰值的键, 统计量的键): 表列口径 / 积分器口径
CASE = "random"                           # 主口径: 只含随机部分
MARGIN_STEPS = (2, 4, 6)                  # 裕度的载荷代价: 动压与跨声速攻角的限值同时收紧的比例 (%, 相对规则限值)
COST_PREFIX = "动压与跨声速攻角限值收紧"     # 这几个情形在灵敏度存档里的名字都以它开头 (报告第 7 节不重复列, 列在 8.5 节)
COST_NAME = COST_PREFIX + " %d%%"
N_CURVE = 200                             # 越界概率曲线的取点数


def _lv(p):
    return "%.2f" % p


def required(mc, case=CASE, keys=KEYS, levels=LEVELS):
    """把越界概率压到目标值所需的裕度 -> {口径: {约束: dict(limit, nominal, delta, frac, p_violation)}}.

    delta: 风致增量的分位数; frac: delta 占规则限值的比例 (即名义峰值至少要留的裕度); p_violation: 现有定稿设计在这组样本里的越界概率.
    """
    out = {}
    for pk, sk in CONV:
        c, p0, tol = mc["cases"][case], mc["nominal"][pk], mc["tolerance"]
        out[pk] = {}
        for k in keys:
            inc = np.array(c[pk][k]) - p0[k]
            d = {_lv(p): float(np.quantile(inc, p)) for p in levels}
            out[pk][k] = dict(limit=tol[k], nominal=p0[k], delta=d, frac={q: d[q] / tol[k] for q in d}, p_violation=c[sk][k]["p_violation"])
    return out


def choose(req, level):
    """设计时取的裕度: 两种口径里较大的一个 -> {约束: dict(delta, frac)}, 以及按它收紧后的限值."""
    return {k: dict(delta=max(req[p][k]["delta"][_lv(level)] for p, _ in CONV),
                    frac=max(req[p][k]["frac"][_lv(level)] for p, _ in CONV),
                    limit=req[CONV[0][0]][k]["limit"] - max(req[p][k]["delta"][_lv(level)] for p, _ in CONV)) for k in KEYS}


def curve(mc, case=CASE, keys=KEYS, n=N_CURVE):
    """越界概率随名义裕度的变化 (加性假设): 名义峰值为 限值 × (1 − m) 时, 越界概率 = P(风致增量 > 限值 × m).

    -> {口径: {约束: dict(margin=[裕度 %], p=[越界概率 %], m_max)}}; 横轴画到 99% 分位对应裕度的 1.3 倍.
    """
    out = {}
    for pk, _ in CONV:
        c, p0, tol = mc["cases"][case], mc["nominal"][pk], mc["tolerance"]
        out[pk] = {}
        for k in keys:
            inc, lim = np.array(c[pk][k]) - p0[k], tol[k]
            m_max = 1.3 * float(np.quantile(inc, 0.99)) / lim
            m = np.linspace(0.0, m_max, n)
            out[pk][k] = dict(margin=(100.0 * m).tolist(), p=(100.0 * np.array([np.mean(inc > lim * z) for z in m])).tolist(),
                              m_max=100.0 * m_max, nominal_margin=100.0 * (1.0 - p0[k] / lim))
    return out


def others(mc, case=CASE, keys=None):
    """有越界的两项之外, 各项约束在这组样本里的越界概率与名义裕度 (两种口径各一项; 积分器口径只有动压、跨声速攻角与三项过载)."""
    keys = keys or tuple(k for k in mc["cases"][case]["peaks"] if k not in KEYS and k != "alp_max")
    return {k: dict(limit=mc["tolerance"][k],
                    table=dict(p_violation=mc["cases"][case]["constraints"][k]["p_violation"],
                               nominal_margin=100.0 * (1.0 - mc["nominal"]["peaks"][k] / mc["tolerance"][k])),
                    integrator=(dict(p_violation=mc["cases"][case]["constraints_integrator"][k]["p_violation"],
                                     nominal_margin=100.0 * (1.0 - mc["nominal"]["peaks_integrator"][k] / mc["tolerance"][k]))
                                if k in mc["cases"][case]["peaks_integrator"] else None))
            for k in keys}


def summary(mc):
    """一个设计的打靶摘要 -> dict(peaks, cases): peaks 是无风名义弹道的峰值 (两种口径, 动压与跨声速攻角);
    cases -> {组: dict(n, table, integrator, dh_std)}: 两种口径下动压、跨声速攻角的越界概率, 全部约束都不越界的样本比例
    (表列口径, 攻角类自空速起算), 入轨高度散布的标准差 (m)."""
    keys = ("qmax", "alp_tr", "alp_atm", "alp_vac", "nx1", "nx2", "nymax", "alp_rate")
    out = dict(peaks=dict(table={k: mc["nominal"]["peaks"][k] for k in KEYS}, integrator={k: mc["nominal"]["peaks_integrator"][k] for k in KEYS}), cases={})
    for case, c in mc["cases"].items():
        ok = np.all(np.array([c["peaks"][k] for k in keys]) <= np.array([mc["tolerance"][k] for k in keys])[:, None], axis=0) if c["samples"] else np.zeros(0, bool)
        out["cases"][case] = dict(n=int(len(ok)), table={k: c["constraints"][k]["p_violation"] for k in KEYS} | dict(all_ok=float(ok.mean()) if len(ok) else None),
                                 integrator={k: c["constraints_integrator"][k]["p_violation"] for k in KEYS}, dh_std=c["dispersion"]["dh"]["std"])
    return out


def cost(sens):
    """安全起点上 "动压与跨声速攻角的限值同时收紧" 的各情形 (灵敏度存档末尾的几个) -> 名义情形与收紧 2% / 4% / 6% 各一行.

    裕度相对规则限值. 跨声速攻角的内缩限值 (名义情形) 本身已是规则限值的 3.3%, 收紧 2% 时仍取内缩限值 (stages.sensitivity_cases).
    """
    from . import evaluate
    setup = {c["name"]: c for c in sens["case_setup"]}
    base = next(r for r in sens["resolved"] if r["case"].startswith("名义"))
    q_rule, a_rule = sens["rule"]["qmax"], sens["rule"]["alp_tr"]

    def row(name, step, q, a, r):
        return dict(name=name, step=step, q_limit=q, alp_limit=a, q_margin=1.0 - q / q_rule, alp_margin=1.0 - a / a_rule,
                    payload=r["payload_fine"], d_payload=r["payload_fine"] - base["payload_fine"], feasible=r["feasible"],
                    violations=r["violations"], trim_res=r["trim_res"])

    rows = [row(base["case"], 0, evaluate.TIGHT["q"], evaluate.TIGHT["alp_tr"], base)]
    for k in MARGIN_STEPS:
        name = COST_NAME % k
        if name not in setup or not any(r["case"] == name for r in sens["resolved"]):
            raise RuntimeError("灵敏度存档里没有裕度代价的情形 (%s): 这份存档是加这几个情形之前生成的, 请用 python run_all.py --resolve-sensitivity "
                               "--update-archive 重新生成" % name)
        c = setup[name]
        rows.append(row(name, k, c["tight"]["q"], c["tight"]["alp_tr"], next(r for r in sens["resolved"] if r["case"] == name)))
    return rows
