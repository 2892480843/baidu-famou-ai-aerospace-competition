"""数据包参数读取.

火箭与约束的全部数值都从数据包的 rocket_params.txt / constraints.txt 读取, 代码里不硬编码.
两份文件都是 "键: 值" 的分段纯文本, 注释行以 # 开头.
"""
from dataclasses import dataclass, field
from pathlib import Path


def read_kv(path):
    """解析 "键: 值" 分段文本 -> {节名: {键: 原始字符串}}."""
    out, sec = {}, None
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[") and line.endswith("]"):
            sec = line[1:-1].strip()
            out.setdefault(sec, {})
        elif ":" in line:
            k, v = line.split(":", 1)
            if sec is None:
                raise ValueError(f"{path}: 键 {k!r} 不在任何节内")
            out[sec][k.strip()] = v.strip()
    return out


def _num(d, sec, key):
    try:
        return float(d[sec][key])
    except KeyError as exc:
        raise KeyError(f"数据包缺少参数 [{sec}] {key}") from exc
    except ValueError as exc:
        raise ValueError(f"数据包参数 [{sec}] {key} 不是数值: {d[sec][key]!r}") from exc


def _range(d, sec, key):
    """解析 "a ~ b" 形式的区间 -> (a, b)."""
    txt = d[sec][key].replace("～", "~")
    parts = [p.strip() for p in txt.split("~")]
    if len(parts) != 2:
        raise ValueError(f"数据包参数 [{sec}] {key} 不是区间: {txt!r}")
    return float(parts[0]), float(parts[1])


# 数据包基准算例 (README "基准算例要点"): 回放基准弹道、生成初值时使用
BASELINE = dict(mpl=8214.70, az=42.94, tb1=166.19, tcoast=352.13)     # 载荷 kg, 发射方位角 deg, 二级一次点火时长 s, 滑行时长 s
PACK_FILES = ("rocket_params.txt", "constraints.txt", "aero_table.csv", "baseline_pitch_program.csv", "ref_trajectory.csv",
              "ref_orbit.csv", "ref_events.csv")                     # 数据包里运行要用的全部文件 (README.md 不算); 一键流程启动时逐个核对


@dataclass(frozen=True)
class Rocket:
    """火箭总体、发动机、质量与时序参数 (附录 A), SI 单位, 角度为度."""
    s1_mass: float          # 一级级总质量 kg
    s1_prop: float          # 一级可用推进剂 kg
    s1_psl: float           # 一级海平面推力 N
    s1_pvac: float          # 一级真空推力 N
    s1_mdot: float          # 一级秒流量 kg/s
    s1_eta: tuple           # 一级节流范围 (下限, 上限)
    s2_mass: float
    s2_prop: float
    s2_pvac: float
    s2_mdot: float
    s2_eta: tuple
    fairing_mass: float
    fairing_h: float        # 抛罩高度 m
    sref: float             # 参考面积 m^2
    sep_delay: float        # 一级关机至分离 s
    ign_delay: float        # 分离至二级一次点火 s
    s1_jettison: float      # 一级分离抛离质量 kg
    s2_burnout_mass: float  # 终端扣除质量 kg (二级燃尽后的箭体质量)
    lat0: float             # 发射点纬度 deg
    lon0: float             # 发射点经度 deg
    target_h: float         # 目标轨道高度 m
    target_inc: float       # 目标轨道倾角 deg
    v_circ: float           # 500 km 圆轨道速度 m/s
    mu: float
    re: float
    g0: float
    p0: float
    omega: float            # 地球自转角速度 rad/s
    j2: float
    r_air: float
    gamma_air: float

    @property
    def s1_dry(self):
        """一级燃尽后的剩余质量, 分离时整体抛离."""
        return self.s1_mass - self.s1_prop

    @property
    def s2_dry(self):
        """二级燃尽后的剩余质量 (结构等), 随箭体保留至终端."""
        return self.s2_mass - self.s2_prop

    @property
    def s2_burn_time(self):
        """二级满推力总燃烧时间 s."""
        return self.s2_prop / self.s2_mdot


@dataclass(frozen=True)
class Limits:
    """约束限值 (表 4-2 ~ 表 4-5), 与 constraints.txt 一致. SI 单位, 角度为度."""
    dh: float               # 终端高度偏差限值 m
    dv: float               # 终端速度偏差限值 m/s
    dgamma: float           # 终端弹道倾角限值 deg
    dinc: float             # 终端轨道倾角偏差限值 deg
    q_max: float            # 动压限值 Pa
    alpha_tr: float         # 跨声速段攻角限值 deg
    alpha_max: float        # 其他段攻角限值 deg
    ma_tr: tuple            # 跨声速窗口 (下限, 上限)
    nx1_max: float          # 一级轴向过载限值 g
    nx2_max: float          # 二级轴向过载限值 g
    ny_max: float           # 法向过载限值 g
    alpha_rate: float       # 攻角变化率限值 deg/s
    max_nodes: int          # 程序角节点数上限 (俯仰 + 偏航 合计)
    eta: tuple              # 节流范围


@dataclass(frozen=True)
class DataPack:
    """数据包目录: 记录根路径, 并给出各文件的路径."""
    root: Path = field(default_factory=Path)

    @property
    def aero_table(self):
        return self.root / "aero_table.csv"

    @property
    def baseline_program(self):
        return self.root / "baseline_pitch_program.csv"

    @property
    def ref_trajectory(self):
        return self.root / "ref_trajectory.csv"

    @property
    def ref_orbit(self):
        return self.root / "ref_orbit.csv"

    @property
    def ref_events(self):
        return self.root / "ref_events.csv"

    def __post_init__(self):
        object.__setattr__(self, "root", Path(self.root))

    def load(self):
        """读取火箭参数与约束限值 -> (Rocket, Limits)."""
        rk = read_kv(self.root / "rocket_params.txt")
        cn = read_kv(Path(self.root) / "constraints.txt")
        s1, s2, fa, sq, st, tg, cs = rk["stage1"], rk["stage2"], rk["fairing"], rk["sequence"], rk["site"], rk["target"], rk["constants"]
        rocket = Rocket(
            s1_mass=_num(rk, "stage1", "级总质量_kg"), s1_prop=_num(rk, "stage1", "可用推进剂_kg"),
            s1_psl=_num(rk, "stage1", "海平面推力_kN") * 1e3, s1_pvac=_num(rk, "stage1", "真空推力_kN") * 1e3,
            s1_mdot=_num(rk, "stage1", "秒流量_kg_s"),
            s1_eta=(_num(rk, "stage1", "推力调节下限"), _num(rk, "stage1", "推力调节上限")),
            s2_mass=_num(rk, "stage2", "级总质量_kg"), s2_prop=_num(rk, "stage2", "可用推进剂_kg"),
            s2_pvac=_num(rk, "stage2", "真空推力_kN") * 1e3, s2_mdot=_num(rk, "stage2", "秒流量_kg_s"),
            s2_eta=(_num(rk, "stage2", "推力调节下限"), _num(rk, "stage2", "推力调节上限")),
            fairing_mass=_num(rk, "fairing", "质量_kg"), fairing_h=_num(rk, "fairing", "抛罩高度_m"),
            sref=_num(rk, "fairing", "参考面积_m2"),
            sep_delay=_num(rk, "sequence", "一级关机至分离_s"), ign_delay=_num(rk, "sequence", "分离至二级一次点火_s"),
            s1_jettison=_num(rk, "sequence", "一级分离抛离质量_kg"), s2_burnout_mass=_num(rk, "sequence", "终端扣除质量_kg"),
            lat0=_num(rk, "site", "纬度_deg"), lon0=_num(rk, "site", "经度_deg"),
            target_h=_num(rk, "target", "高度_km") * 1e3, target_inc=_num(rk, "target", "轨道倾角_deg"),
            v_circ=_num(rk, "target", "圆轨道速度_m_s"),
            mu=_num(rk, "constants", "地球引力常数_m3_s2"), re=_num(rk, "constants", "地球平均半径_m"),
            g0=_num(rk, "constants", "参考重力加速度_m_s2"), p0=_num(rk, "constants", "海平面压强_Pa"),
            omega=_num(rk, "constants", "地球自转角速度_rad_s"), j2=_num(rk, "constants", "J2_拓展模块"),
            r_air=_num(rk, "constants", "气体常数_空气_J_kgK"), gamma_air=_num(rk, "constants", "比热比_空气"))
        lim = Limits(
            dh=_num(cn, "terminal", "高度偏差限值_km") * 1e3, dv=_num(cn, "terminal", "速度偏差限值_m_s"),
            dgamma=_num(cn, "terminal", "弹道倾角限值_deg"), dinc=_num(cn, "terminal", "轨道倾角偏差限值_deg"),
            q_max=_num(cn, "path", "动压限值_kPa") * 1e3, alpha_tr=_num(cn, "path", "攻角限值_跨声速_deg"),
            alpha_max=_num(cn, "path", "攻角限值_其他段_deg"), ma_tr=_range(cn, "path", "跨声速窗口_Ma"),
            nx1_max=_num(cn, "path", "轴向过载限值_一级_g"), nx2_max=_num(cn, "path", "轴向过载限值_二级_g"),
            ny_max=_num(cn, "path", "法向过载限值_g"), alpha_rate=_num(cn, "control", "攻角变化率限值_deg_s"),
            max_nodes=int(_num(cn, "control", "程序角节点数上限")),
            eta=_range(cn, "control", "节流范围"))
        return rocket, lim
