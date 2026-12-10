# -*- coding: utf-8 -*-
"""火箭弹道竞赛自动评测程序(纯 Python 标准库)。

《考虑多约束条件的火箭弹道优化与载荷能力评估》参赛成果自动复核与评分:
  1. 格式层   —— 四张数据表识别(schema 按官方列名)、官方输入指纹对账
  2. 入轨判定 —— 终端 ECI 状态复算轨道根数、闭合判据、终端 4 项约束、根数表交叉核对
  3. 自洽层   —— 提交派生列(高度/速度/倾角/动压/马赫/推力/秒流量/过载等)逐列独立复算对账
  4. 物理层   —— 运动学一致(r'=v)、真空段推力闭合(|a-g|=T/m)、滑行段二体外推闭合、
                  大气段合力平衡(沿/法向)、质量-流量-推力链路、合理性边界
  评分        —— 模型正确性 15(自动 9+人工 6)/约束满足 20/载荷能力 40/
                  方法创新性 15(人工)/报告与代码质量 10(人工)

用法:
  python -X utf8 evaluate.py                     # 自动发现 ..\\竞赛结果 下的参赛队并评分
  python -X utf8 evaluate.py --teams 目录1 目录2  # 显式指定参赛队目录
  python -X utf8 evaluate.py --selftest          # 用官方基准数据包自检对账
  python -X utf8 evaluate.py --merge 模板.csv     # 合并评委人工分并输出最终汇总
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

# ----------------------------------------------------------------------------
# 常量:官方 schema 签名与评分结构
# ----------------------------------------------------------------------------
TRAJ_COLS = ["T[s]", "XI[m]", "YI[m]", "ZI[m]", "VXI[m/s]", "VYI[m/s]", "VZI[m/s]",
             "Altitude[m]", "L[deg]", "B[deg]", "Downrange[km]", "VI[m/s]", "THEfg[deg]",
             "INC[deg]", "PHI[deg]", "PSI[deg]", "ALP[deg]", "BET[deg]", "Ma", "Q[kPa]",
             "P[kN]", "Drag[kN]", "M[kg]", "DM[kg/s]", "NX[g]", "NY[g]", "NZ[g]"]
ORBIT_COLS = ["T[s]", "a[km]", "e", "INC[deg]", "RAAN[deg]", "ARGP[deg]", "TA[deg]",
              "hp[km]", "ha[km]", "Period[s]"]
EVENTS_COLS = ["No", "Event", "T[s]", "Altitude[m]", "VI[m/s]", "THEfg[deg]", "M[kg]", "dM[kg]"]
PROGRAM_COLS = ["T[s]", "PHI[deg]", "PSI[deg]", "Thr"]

EVENT_NAMES = ["一级点火", "一级关机", "级间分离", "抛整流罩", "二级一次点火",
               "二级一次关机", "二级二次点火"]
FINAL_EVENT_LABEL = "入轨(二级燃尽)"
# 官方事件集合(赛题表 3-5):7 类固定事件 + 末事件入轨;入轨容许「入轨/燃尽」等写法
REQUIRED_EVENTS = EVENT_NAMES + [FINAL_EVENT_LABEL]


def event_label(name):
    """把事件名归一到官方 8 类事件之一(末事件识别入轨/燃尽别名)。"""
    name = str(name).strip()
    if "入轨" in name or "燃尽" in name:
        return FINAL_EVENT_LABEL
    return name

# 有效性阈值(评分方案 V1.1 表 3-1 / 4-2):过程越界 ≤2% 有效;2~10% 带缺陷;>10% 不参与载荷评分
VIOLATION_VALID = 2.0
VIOLATION_DEFECT = 10.0
# 数值容差(方案 V1.1 4.2):越界率 ≤0.2% 视同满足,吸收积分与采样误差
VIOLATION_TOLERANCE = 0.2
# 载荷分平时暂记的绝对规则锚点(程序展示口径,不改 5.2 计分规则):
# 平时(非合并)运行按 得分 = 16 + 24×增益%/锚点% 线性不封顶暂记,锚点+20% 对应 40 分;
# 正式分仍以截止后 --merge 合并时按 5.2 全量归一化(封顶 40)为准
PAYLOAD_ANCHOR_GAIN_PCT = 20.0

# 模型正确性·自动 9 分的子项与满分
AUTO_MODEL_ITEMS = [
    ("轨道根数交叉核对", 1.5),
    ("运动学一致性", 1.5),
    ("真空段推力闭合", 1.5),
    ("大气段合力平衡", 0.5),
    ("滑行段二体闭合", 1.0),
    ("能量闭合", 1.0),
    ("质量链路与事件收支", 2.0),
]
# 约束满足 20 分:入轨精度 12(终端 4 项各 3)+ 过程 6 + 合规 2
TERMINAL_ITEMS = [("终端高度偏差", 3.0), ("终端速度偏差", 3.0),
                  ("终端弹道倾角", 3.0), ("终端轨道倾角偏差", 3.0)]
PROCESS_ITEMS = [("动压", 1.0), ("跨声速攻角", 1.0), ("其他大气段攻角", 0.5),
                 ("一级轴向过载", 1.0), ("二级轴向过载", 0.5), ("法向过载", 0.5),
                 ("攻角变化率", 0.5), ("P/DM 列自洽", 1.0)]
COMPLIANCE_ITEMS = [("节流范围", 0.5), ("程序角节点数", 0.5),
                    ("固定时序", 0.5), ("抛罩高度", 0.5)]# 人工评分模板(31 分)
HUMAN_ITEMS = [
    ("模型正确性", "坐标系与方程完整正确", 2.0),
    ("模型正确性", "单位制一致", 1.0),
    ("模型正确性", "积分与事件定位精度", 2.0),
    ("模型正确性", "自洽性论述", 1.0),
    ("方法创新性", "参数化与优化算法", 4.0),
    ("方法创新性", "控制与弹道品质(含平滑性)", 2.0),
    ("方法创新性", "损失分解", 3.0),
    ("方法创新性", "敏感性分析", 3.0),
    ("方法创新性", "拓展模块成果", 3.0),
    ("报告与代码质量", "结构完整", 3.0),
    ("报告与代码质量", "图表规范", 3.0),
    ("报告与代码质量", "可复现性", 4.0),
]
# 各维度在每队 12 行评分块内的行偏移区间(汇总预览按行区间直接 SUM;
# 队名列纵向合并后仅首行有值,按队名做 SUMIFS 匹配会漏计非首行 → 填分后预览不动)
DIM_ITEM_OFFSETS = {}
_o = 0
for _dim, _item, _full in HUMAN_ITEMS:
    if _dim in DIM_ITEM_OFFSETS:
        DIM_ITEM_OFFSETS[_dim][1] = _o
    else:
        DIM_ITEM_OFFSETS[_dim] = [_o, _o]
    _o += 1

# 物理层各检验的通过/边缘阈值(以校准的实测残差定出,详见 README)
TOL = {
    "kin_rel_warn": 5e-4, "kin_rel_bad": 5e-3,          # 运动学:中心差分位置速度相对偏差
    "vac_rel_warn": 0.02, "vac_rel_bad": 0.08,          # 真空段 |a-g| 与 T/m 相对偏差
    "vac_dir_warn": 5e-3, "vac_dir_bad": 5e-2,          # 真空段推力方向 |u_T·r̂−sin(PHI)|
    "atm_along_warn": 0.03, "atm_along_bad": 0.08,      # 大气段沿相对速度分量相对偏差
    "atm_perp_ok": 0.95, "atm_perp_bad": 0.80,          # 大气段法向分量落入预测带的比例
    "coast_rel_warn": 1e-5, "coast_rel_bad": 1e-3,      # 滑行段二体外推位置相对偏差
    "energy_warn": 1e-6, "energy_bad": 1e-4,            # 滑行段能量漂移(相对)
    "energy_gain_warn": 1.01, "energy_gain_bad": 1.03,  # 主动段 ΔE/(∫T/m·v dt) 比值
    "mass_kg_warn": 0.05, "mass_kg_bad": 0.5,           # 质量链路逐段残差(kg)
    "orbit_cross_pass": {"a[km]": 0.01, "e": 2e-5, "INC[deg]": 5e-4, "hp[km]": 0.05,
                         "ha[km]": 0.05, "Period[s]": 0.05, "RAAN[deg]": 0.05},
    "col_abs": {"Altitude[m]": 0.5, "VI[m/s]": 0.01, "THEfg[deg]": 0.002, "INC[deg]": 1e-4,
                "L[deg]": 1e-3, "B[deg]": 1e-3, "Ma": 0.02, "Q[kPa]": 0.05,
                "Drag[kN]": 0.1, "P[kN]": 5.0, "DM[kg/s]": 0.002, "Downrange[km]": 0.05,
                "PHI[deg]": 0.2, "PSI[deg]": 0.05, "过载合成[g]": 0.05},
    "col_rel": {"Altitude[m]": 0.002, "VI[m/s]": 1e-4, "THEfg[deg]": 0.01, "INC[deg]": 0.01,
                "L[deg]": 0.01, "B[deg]": 0.01, "Ma": 0.01, "Q[kPa]": 0.02,
                "Drag[kN]": 0.05, "P[kN]": 0.03, "DM[kg/s]": 0.005, "Downrange[km]": 0.005,
                "PHI[deg]": 0.01, "PSI[deg]": 0.05, "过载合成[g]": 0.02},
}


# ----------------------------------------------------------------------------
# 基础工具
# ----------------------------------------------------------------------------
def read_text_auto(path: Path) -> str:
    raw = path.read_bytes()
    for enc in ("utf-8-sig", "utf-8", "gbk"):
        try:
            return raw.decode(enc)
        except UnicodeDecodeError:
            continue
    return raw.decode("latin-1")


def _write_locked(path: Path, writer, kind_desc="文件"):
    """写入文件;被占用(如正在 Excel/WPS 中打开)时改写备用名并提示,不中断流程。"""
    try:
        writer(path)
    except PermissionError:
        alt = path.with_name(path.stem + "_重跑输出" + path.suffix)
        writer(alt)
        print(f"[警告] {path.name} 被其他程序占用(如已用 Excel/WPS 打开),本轮已改写为 {alt.name};"
              f"请关闭占用文件后重新运行,即可恢复原文件名。")
        return alt
    # 正本写入成功:清理此前占用期留下的备用副本,避免两份并存造成困惑
    try:
        path.with_name(path.stem + "_重跑输出" + path.suffix).unlink()
    except OSError:
        pass
    return path


def _unlink_quiet(path: Path):
    try:
        path.unlink()
    except FileNotFoundError:
        return  # 文件本来就不存在,无需处理
    except (PermissionError, OSError):
        print(f"[警告] {path.name} 被占用,无法删除;请关闭占用它的程序后手动处理。")


def save_rows(path: Path, fields, rows):
    def _write(target):
        with target.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(fields)
            writer.writerows(rows)
    _write_locked(path, _write)


def fmt(value, digits=6):
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def percentile(sorted_values, ratio):
    if not sorted_values:
        return 0.0
    idx = min(len(sorted_values) - 1, max(0, int(round(ratio * (len(sorted_values) - 1)))))
    return sorted_values[idx]


def vec_add(a, b):
    return [x + y for x, y in zip(a, b)]


def vec_sub(a, b):
    return [x - y for x, y in zip(a, b)]


def vec_scale(a, k):
    return [x * k for x in a]


def vec_dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def vec_cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def vec_norm(a):
    return math.sqrt(sum(x * x for x in a))


def vec_unit(a):
    n = vec_norm(a)
    return [x / n for x in a] if n > 0 else [0.0, 0.0, 0.0]


def interp_linear(x, xs, ys):
    """一维线性插值(不外插,端点钳位)。"""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(1, len(xs)):
        if x <= xs[i]:
            x0, x1 = xs[i - 1], xs[i]
            y0, y1 = ys[i - 1], ys[i]
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return ys[-1]


# ----------------------------------------------------------------------------
# 数据读取层:CSV / XLSX → 表(首行表头),按签名分类
# ----------------------------------------------------------------------------
def read_csv_table(path: Path):
    text = read_text_auto(path)
    lines = [ln for ln in text.splitlines() if ln.strip()]
    start = 0
    while start < len(lines) and lines[start].lstrip().startswith("#"):
        start += 1
    if start >= len(lines):
        return None
    rows = list(csv.reader(lines[start:]))
    if not rows:
        return None
    header = [c.strip() for c in rows[0]]
    body = []
    for raw in rows[1:]:
        raw = list(raw)
        raw += [""] * (len(header) - len(raw))
        body.append(raw[:len(header)])
    return header, body


_XL_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def _column_index(letters: str) -> int:
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch) - 64)
    return idx - 1


def read_xlsx_tables(path: Path):
    tables = []
    with zipfile.ZipFile(path) as zf:
        shared = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.findall(f"{_XL_NS}si"):
                shared.append("".join(t.text or "" for t in si.iter(f"{_XL_NS}t")))
        sheet_names = [n for n in zf.namelist()
                       if re.match(r"xl/worksheets/sheet\d+\.xml$", n)]
        for sheet in sorted(sheet_names):
            root = ET.fromstring(zf.read(sheet))
            grid = []
            for row in root.iter(f"{_XL_NS}row"):
                cells = {}
                for cell in row.iter(f"{_XL_NS}c"):
                    idx = _column_index(re.match(r"([A-Z]+)", cell.get("r", "A1")).group(1))
                    ctype = cell.get("t")
                    vel = cell.find(f"{_XL_NS}v")
                    if ctype == "inlineStr":
                        node = cell.find(f"{_XL_NS}is")
                        val = "".join(t.text or "" for t in node.iter(f"{_XL_NS}t")) if node is not None else ""
                    elif vel is None or vel.text is None:
                        val = ""
                    elif ctype == "s":
                        val = shared[int(vel.text)]
                    else:
                        val = vel.text
                    cells[idx] = val.strip()
                if cells:
                    width = max(cells) + 1
                    line = [cells.get(i, "") for i in range(width)]
                    grid.append(line)
            if not grid:
                continue
            width = max(len(r) for r in grid)
            grid = [r + [""] * (width - len(r)) for r in grid]
            tables.append(([c.strip() for c in grid[0]], grid[1:]))
    return tables


def classify_table(header):
    """按官方列名签名识别表的类别;返回 'traj'/'orbit'/'events'/'program' 或 None。"""
    cols = [c for c in header if c]
    if cols[:2] == ["No", "Event"] and "dM[kg]" in cols:
        return "events"
    if "T[s]" not in cols:
        return None
    if "XI[m]" in cols and "NZ[g]" in cols:
        return "traj"
    if "a[km]" in cols and "Period[s]" in cols:
        return "orbit"
    if cols[:2] == ["T[s]", "PHI[deg]"] and "Thr" in cols:
        return "program"
    return None


def find_team_tables(team_dir: Path):
    """在队目录内扫描全部 csv/xlsx,按表头签名找出四张表;返回 {kind: (路径, header, rows)}"""
    found = {}
    issues = []
    files = sorted([p for p in team_dir.rglob("*") if p.is_file()
                    and p.suffix.lower() in (".csv", ".xlsx")
                    and "评分结果" not in str(p)])
    for path in files:
        try:
            tables = []
            if path.suffix.lower() == ".csv":
                parsed = read_csv_table(path)
                if parsed:
                    tables = [parsed]
            else:
                tables = read_xlsx_tables(path)
            for header, rows in tables:
                kind = classify_table(header)
                if kind is None:
                    continue
                if kind in found:
                    issues.append(f"发现多张同签名{kind}表:{found[kind][0].name} 与 {path.name},须人工确认")
                    continue
                found[kind] = (path, header, rows)
        except Exception as exc:  # noqa: BLE001 —— 单文件损坏不应中断整体评测
            issues.append(f"读取 {path.name} 失败:{exc}")
    return found, issues


def detect_deliverables(team_dir: Path):
    """探测七项交付物存在性(报告/代码/图表,只探测不解析内容)。"""
    result = {"报告": [], "代码包": [], "图表包": []}
    for path in sorted(team_dir.rglob("*")):
        if not path.is_file():
            continue
        suffix = path.suffix.lower()
        if suffix in (".pdf", ".docx", ".doc", ".md"):
            result["报告"].append(path.name)
        elif suffix == ".zip":
            try:
                with zipfile.ZipFile(path) as zf:
                    names = [n.lower() for n in zf.namelist()]
                if any(n.endswith((".py", ".m", ".ipynb")) for n in names):
                    result["代码包"].append(path.name)
                elif any(n.endswith((".pdf", ".png", ".jpg", ".jpeg", ".svg", ".emf")) for n in names):
                    result["图表包"].append(path.name)
                else:
                    result["代码包"].append(path.name + "(内容未识别)")
            except Exception:  # noqa: BLE001
                result["代码包"].append(path.name + "(无法读取)")
    return result


# ----------------------------------------------------------------------------
# 官方输入:INI 解析、气动表、ISA 大气、火箭模型、指纹
# ----------------------------------------------------------------------------
def settings(path: Path):
    """官方 INI 风格参数解析(与 audit.py 完全一致的口径)。"""
    result = {}
    group = None
    for line in read_text_auto(path).splitlines():
        line = line.strip()
        if line.startswith("["):
            group = line.strip("[]")
            result[group] = {}
        elif line and not line.startswith("#") and ":" in line:
            key, value = line.split(":", 1)
            result[group][key.strip()] = value.strip()
    return result


class AeroTable:
    def __init__(self, path: Path):
        text = read_text_auto(path)
        lines = [ln for ln in text.splitlines() if ln.strip() and not ln.strip().startswith("#")]
        reader = csv.reader(lines)
        header = next(reader)
        idx = {name: i for i, name in enumerate(header)}
        rows = list(reader)
        self.machs = sorted({float(r[idx["mach"]]) for r in rows})
        self.alphas = sorted({float(r[idx["alpha_deg"]]) for r in rows})
        self.cx, self.cy = {}, {}
        for r in rows:
            key = (float(r[idx["mach"]]), float(r[idx["alpha_deg"]]))
            self.cx[key] = float(r[idx["cx"]])
            self.cy[key] = float(r[idx["cy"]])
        self.ma_lo, self.ma_hi = self.machs[0], self.machs[-1]
        self.al_lo, self.al_hi = self.alphas[0], self.alphas[-1]

    def coefs(self, mach, alpha):
        """cx(|α|)、cy(带 α 符号);Ma 钳位、|α| 钳位、双线性插值,禁止外插。"""
        ma = min(max(mach, self.ma_lo), self.ma_hi)
        al = min(max(abs(alpha), self.al_lo), self.al_hi)
        i = max(1, next(j for j in range(1, len(self.machs)) if self.machs[j] >= ma))
        k = max(1, next(j for j in range(1, len(self.alphas)) if self.alphas[j] >= al))
        m0, m1 = self.machs[i - 1], self.machs[i]
        a0, a1 = self.alphas[k - 1], self.alphas[k]
        fm = (ma - m0) / (m1 - m0)
        fa = (al - a0) / (a1 - a0)
        c00 = self.cx[(m0, a0)]
        c01 = self.cx[(m0, a1)]
        c10 = self.cx[(m1, a0)]
        c11 = self.cx[(m1, a1)]
        cx = c00 * (1 - fm) * (1 - fa) + c01 * (1 - fm) * fa + c10 * fm * (1 - fa) + c11 * fm * fa
        y00 = self.cy[(m0, a0)]
        y01 = self.cy[(m0, a1)]
        y10 = self.cy[(m1, a0)]
        y11 = self.cy[(m1, a1)]
        cy = y00 * (1 - fm) * (1 - fa) + y01 * (1 - fm) * fa + y10 * fm * (1 - fa) + y11 * fm * fa
        if alpha < 0:
            cy = -cy
        return cx, cy


class Atmosphere:
    """ISA-1976,按几何高度取值(官方约定:不作曲折高度换算,86 km 以上密度 0、气动关闭)。"""

    LAYERS = [(0.0, 288.15, 101325.0, -0.0065), (11000.0, 216.65, None, 0.0),
              (20000.0, 216.65, None, 0.001), (32000.0, 228.65, None, 0.0028),
              (47000.0, 270.65, None, 0.0), (51000.0, 270.65, None, -0.0028),
              (71000.0, 214.65, None, -0.002), (84852.0, 186.946, None, 0.0)]

    def __init__(self, g0, gas_const, gamma, cutoff_m=86000.0):
        self.g0, self.R, self.gamma = g0, gas_const, gamma
        self.cutoff = cutoff_m
        bases = []
        p = self.LAYERS[0][2]
        for i, (h0, t0, _p0, grad) in enumerate(self.LAYERS):
            bases.append((h0, t0, p, grad))
            if grad is not None and i + 1 < len(self.LAYERS):
                h1, t1, _pn, _ = self.LAYERS[i + 1]
                dt = h1 - h0
                if abs(grad) < 1e-12:
                    p = p * math.exp(-self.g0 * dt / (self.R * t0))
                else:
                    p = p * ((t0 + grad * dt) / t0) ** (-self.g0 / (self.R * grad))
        self.bases = bases

    def state(self, altitude):
        """返回 (静压 Pa, 温度 K, 密度 kg/m³, 声速 m/s);86 km 以上密度为 0。"""
        h = max(altitude, 0.0)
        bases = self.bases
        for i in range(len(bases) - 1, -1, -1):
            if h >= bases[i][0]:
                h0, t0, p0, grad = bases[i]
                dh = h - h0
                if grad is None or abs(grad) < 1e-12:
                    t = t0
                    p = p0 * math.exp(-self.g0 * dh / (self.R * t0))
                else:
                    t = t0 + grad * dh
                    p = p0 * (t / t0) ** (-self.g0 / (self.R * grad))
                break
        else:
            h0, t0, p0, grad = bases[0]
            t = t0 - 0.0065 * h
            p = p0 * (t / t0) ** 5.25588
        rho = 0.0 if h >= self.cutoff else p / (self.R * t)
        sound = math.sqrt(self.gamma * self.R * t)
        return p, t, rho, sound


class OfficialInputs:
    """官方数据包:参数、约束、气动表、大气模型、指纹。"""

    def __init__(self, pack_dir: Path):
        self.dir = pack_dir
        self.params = settings(pack_dir / "rocket_params.txt")
        self.bounds = settings(pack_dir / "constraints.txt")
        const = self.params["constants"]
        self.mu = float(const["地球引力常数_m3_s2"])
        self.re = float(const["地球平均半径_m"])
        self.g0 = float(const["参考重力加速度_m_s2"])
        self.p0 = float(const["海平面压强_Pa"])
        self.omega = float(const["地球自转角速度_rad_s"])
        self.gas_r = float(const["气体常数_空气_J_kgK"])
        self.gamma = float(const["比热比_空气"])
        self.s_ref = float(self.params["fairing"]["参考面积_m2"])
        self.dry_mass = float(self.params["sequence"]["终端扣除质量_kg"])
        self.propellant = sum(float(self.params[k]["可用推进剂_kg"]) for k in ("stage1", "stage2"))
        convention = self.bounds.get("conventions", {}).get("大气", "")
        match = re.search(r"(\d+(?:\.\d+)?)\s*km", convention)
        self.aero_cutoff = float(match.group(1)) * 1000 if match else 86000.0
        self.atmos = Atmosphere(self.g0, self.gas_r, self.gamma, self.aero_cutoff)
        self.aero = AeroTable(pack_dir / "aero_table.csv")
        s1, s2 = self.params["stage1"], self.params["stage2"]
        self.t_sl1 = float(s1["海平面推力_kN"]) * 1000
        self.t_vac1 = float(s1["真空推力_kN"]) * 1000
        self.t_vac2 = float(s2["真空推力_kN"]) * 1000
        self.mdot1 = float(s1["秒流量_kg_s"])
        self.mdot2 = float(s2["秒流量_kg_s"])

    def thrust_stage1(self, altitude, throttle):
        p, _t, _rho, _c = self.atmos.state(altitude)
        base = self.t_sl1 + (self.t_vac1 - self.t_sl1) * (1 - p / self.p0)
        return max(base, 0.0) * throttle

    def thrust_stage2(self, throttle):
        return self.t_vac2 * throttle

    def verify_fingerprint(self, expected_csv: Path | None):
        """官方输入包与 输入指纹.csv 对账;返回 (是否一致, 明细行)。"""
        rows = []
        if expected_csv is None or not expected_csv.exists():
            return None, [["未找到 输入指纹.csv,跳过官方输入指纹对账"]]
        with expected_csv.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                name, digest = row.get("文件", ""), row.get("SHA256", "")
                target = self.dir / name
                if not target.exists():
                    rows.append([name, "缺失", "不一致"])
                    continue
                actual = hashlib.sha256(target.read_bytes()).hexdigest()
                rows.append([name, digest[:16] + "…", "一致" if actual == digest else "不一致"])
        ok = all(r[-1] == "一致" for r in rows)
        return ok, rows


# 程序内置的官方数据包默认副本(扁平布局:数据包文件与 输入指纹.csv/基准摘要.json/约束复核.csv 同目录)
BUILTIN_PACK = Path(__file__).resolve().parent / "基准数据"
PACK_MARKER_FILES = ("rocket_params.txt", "constraints.txt", "aero_table.csv")


def builtin_pack_ok(pack_dir: Path | None = None):
    """内置(或指定)数据包目录是否齐备三个标志文件。"""
    directory = pack_dir if pack_dir is not None else BUILTIN_PACK
    return directory.is_dir() and all((directory / name).exists() for name in PACK_MARKER_FILES)


def companion_file(official_dir: Path, name: str) -> Path:
    """数据包配套文件(输入指纹.csv/基准摘要.json 等):优先在数据包目录内,其次其上级目录。

    兼容两种布局——内置「基准数据」为扁平布局(配套文件与数据包同目录),
    竞赛目录中的「官方输入/」子目录布局(配套文件在其上级)。
    """
    for candidate in (official_dir / name, official_dir.parent / name):
        if candidate.exists():
            return candidate
    return official_dir / name


def find_official_pack(root: Path):
    """在竞赛目录内定位官方输入数据包(以 rocket_params.txt+constraints.txt 为标志)。"""
    for path in sorted(root.rglob("rocket_params.txt")):
        if (path.parent / "constraints.txt").exists() and (path.parent / "aero_table.csv").exists():
            return path.parent
    return None


# ----------------------------------------------------------------------------
# 物理复算
# ----------------------------------------------------------------------------
def state_elements(r, v, mu, re_earth):
    """由 ECI 状态复算轨道根数(口径与 audit.py 一致),另加 RAAN/ARGP/TA。"""
    radius = vec_norm(r)
    speed = vec_norm(v)
    hvec = vec_cross(r, v)
    hmag = vec_norm(hvec)
    inc = math.degrees(math.acos(hvec[2] / hmag)) if hmag > 0 else 0.0
    gamma = math.degrees(math.asin(vec_dot(r, v) / (radius * speed))) if speed > 0 else 0.0
    a = 1 / (2 / radius - speed ** 2 / mu) if speed > 0 else float("inf")
    rv = vec_dot(r, v)
    evec = [(speed ** 2 - mu / radius) * ri - rv * vi for ri, vi in zip(r, v)]
    evec = vec_scale(evec, 1 / mu)
    ecc = vec_norm(evec)
    hp = a * (1 - ecc) - re_earth if a > 0 else float("-inf")
    ha = a * (1 + ecc) - re_earth if a > 0 else float("inf")
    period = 2 * math.pi * math.sqrt(a ** 3 / mu) if a > 0 else float("inf")
    nvec = [-hvec[1], hvec[0], 0.0]
    nmag = vec_norm(nvec)
    raan = math.degrees(math.atan2(nvec[1], nvec[0])) % 360 if nmag > 0 else None
    argp = ta = None
    if ecc > 1e-12 and nmag > 0:
        nhat = vec_unit(nvec)
        ehat = vec_unit(evec)
        hhat = vec_unit(hvec)
        argp = math.degrees(math.atan2(vec_dot(vec_cross(nhat, ehat), hhat), vec_dot(nhat, ehat))) % 360
        ta = math.degrees(math.atan2(vec_dot(vec_cross(ehat, vec_unit(r)), hhat),
                                     vec_dot(ehat, vec_unit(r)))) % 360
    return {"radius": radius, "speed": speed, "inc": inc, "gamma": gamma,
            "a": a, "e": ecc, "hp": hp, "ha": ha, "period": period,
            "raan": raan, "argp": argp, "ta": ta}


def kepler_arc(r0, v0, times, mu):
    """二体 RK4 外推:从 (r0,v0) 依次推进到 times 中各时刻,返回 [(r,v)]。"""
    out = []
    r, v = list(r0), list(v0)

    def acc(pos):
        k = -mu / vec_norm(pos) ** 3
        return vec_scale(pos, k)

    t_prev = 0.0
    for target in times:
        dt = target - t_prev
        if dt <= 0:
            out.append((list(r), list(v)))
            continue
        k1r, k1v = v, acc(r)
        r2 = vec_add(r, vec_scale(k1r, dt / 2))
        v2 = vec_add(v, vec_scale(k1v, dt / 2))
        k2r, k2v = v2, acc(r2)
        r3 = vec_add(r, vec_scale(k2r, dt / 2))
        v3 = vec_add(v, vec_scale(k2v, dt / 2))
        k3r, k3v = v3, acc(r3)
        r4 = vec_add(r, vec_scale(k3r, dt))
        v4 = vec_add(v, vec_scale(k3v, dt))
        k4r, k4v = v4, acc(r4)
        r = vec_add(r, vec_scale(vec_add(vec_add(k1r, vec_scale(k2r, 2)),
                                         vec_add(vec_scale(k3r, 2), k4r)), dt / 6))
        v = vec_add(v, vec_scale(vec_add(vec_add(k1v, vec_scale(k2v, 2)),
                                         vec_add(vec_scale(k3v, 2), k4v)), dt / 6))
        t_prev = target
        out.append((list(r), list(v)))
    return out


# ----------------------------------------------------------------------------
# 单队评测
# ----------------------------------------------------------------------------
class TeamEval:
    def __init__(self, name: str, team_dir: Path, official: OfficialInputs, baseline_payload: float):
        self.name = name
        self.dir = team_dir
        self.official = official
        self.baseline_payload = baseline_payload
        self.issues = []          # 格式/流程问题
        self.suspects = []        # 疑点(供评委复核)
        self.fatal = None         # 致命错误(无法评测)
        self.tables = {}
        self.traj = []
        self.program = []
        self.events = []
        self.orbit_row = None
        self.phases = []          # (kind, t0, t1) kind∈{burn1,burn2a,burn2b,coast*}
        self.event_times = {}
        self.constraints = []     # 约束复核行(audit.py 口径)
        self.terminal = []        # 终端 4 项
        self.cross = []           # 轨道交叉核对
        self.selfcheck = []       # 自洽性检查
        self.physics = []         # 物理一致性检查
        self.smooth = []          # 平滑性指标
        self.event_check = []     # 事件质量核对
        self.compliance = []      # 合规检查
        self.payload = None
        self.gain = None
        self.insertion = {}       # 入轨判定
        self.validity = ""
        self.max_violation = 0.0
        self.scores = {}
        self.score_rows = []
        self.deliverables = {}
        self.file_hashes = []
        self.declared_nodes = None   # 队方申报的程序角节点数(报告/附表标注「节点数:」)
        self.nodes_declared_from = None
        self.event_present = set()
        self.event_time_order_ok = True
        self.event_complete = False

    # ---------------- 基础 ----------------
    def phase_of(self, t):
        for kind, t0, t1 in self.phases:
            if t0 - 1e-9 <= t <= t1 + 1e-9:
                return kind
        return None

    @staticmethod
    def _burn_kind(kind):
        return kind in ("burn1", "burn2a", "burn2b")

    def interp_program(self, t, key):
        rows = self.program
        if not rows or t <= rows[0]["t"]:
            return rows[0][key] if rows else 0.0
        if t >= rows[-1]["t"]:
            return rows[-1][key]
        for i in range(1, len(rows)):
            if rows[i]["t"] >= t:
                r0, r1 = rows[i - 1], rows[i]
                if r1["t"] == r0["t"]:
                    return r1[key]
                frac = (t - r0["t"]) / (r1["t"] - r0["t"])
                return r0[key] + (r1[key] - r0[key]) * frac
        return rows[-1][key]

    def throttle_at(self, t):
        return self.interp_program(t, "thr")

    def _near_event(self, t, eps=1e-6):
        return any(abs(t - tev) <= eps for tev in self.event_time_set)

    # ---------------- 各层检查 ----------------
    def load(self):
        found, issues = find_team_tables(self.dir)
        self.tables = found
        self.issues.extend(issues)
        missing = [k for k in ("traj", "orbit", "events", "program") if k not in found]
        if missing:
            self.fatal = f"缺少数据表:{','.join(missing)}"
            return
        traj_rows, traj_bad = self.numeric_rows("traj")
        prog_rows, prog_bad = self.numeric_rows("program")
        ev_rows, ev_bad = self.numeric_rows("events")
        self.traj = traj_rows
        self.program = [{"t": r["T[s]"], "phi": r["PHI[deg]"], "psi": r["PSI[deg]"],
                         "thr": r["Thr"]} for r in prog_rows]
        orbit_rows, orbit_bad = self.numeric_rows("orbit")
        if not orbit_rows:
            self.fatal = "入轨轨道根数表为空"
            return
        self.orbit_row = orbit_rows[0]
        self.traj_bad, self.prog_bad, self.ev_bad, self.orbit_bad = traj_bad, prog_bad, ev_bad, orbit_bad
        if traj_bad:
            self.issues.append(f"轨迹表有 {traj_bad} 个非数值单元格")
        # 事件表保留文本列
        self.events = self.raw_events()

    def numeric_rows(self, kind):
        path, header, rows = self.tables[kind]
        parsed, bad = [], 0
        for row in rows:
            item, row_bad = {}, 0
            for key, cell in zip(header, row):
                try:
                    item[key] = float(cell)
                except (TypeError, ValueError):
                    item[key] = None
                    row_bad += 1
            bad += row_bad
            item["__text__"] = row
            parsed.append(item)
        return parsed, bad

    def raw_events(self):
        path, header, rows = self.tables["events"]
        out = []
        for row in rows:
            rec = dict(zip(header, row))
            out.append(rec)
        return out

    # ---------------- 层 1:格式 ----------------
    def check_format(self):
        for kind, expect in (("traj", TRAJ_COLS), ("orbit", ORBIT_COLS),
                             ("events", EVENTS_COLS), ("program", PROGRAM_COLS)):
            header = [c for c in self.tables[kind][1] if c]
            missing = [c for c in expect if c not in header]
            extra = [c for c in header if c not in expect]
            if missing:
                self.issues.append(f"{kind}表缺少官方列:{','.join(missing)}")
            if extra:
                self.issues.append(f"{kind}表含非官方列:{','.join(extra)}")
        times = [s["T[s]"] for s in self.traj]
        for a, b in zip(times, times[1:]):
            if b - a < -1e-9:
                self.issues.append("轨迹表时间存在倒序")
                break
        gaps = [(b["T[s]"] - a["T[s]"], a["T[s]"]) for a, b in zip(self.traj, self.traj[1:])]
        max_gap = max(dt for dt, _ in gaps) if gaps else 0.0
        self.max_gap = max_gap
        if max_gap > 0.5 + 1e-6:
            self.issues.append(f"轨迹表最大采样间隔 {max_gap:.3f} s,超过 0.5 s 规定")
        self.same_time_pairs = sum(1 for dt, _ in gaps if abs(dt) < 1e-12)
        self.traj_rows = len(self.traj)
        # 事件名与时序解析
        names = [str(e.get("Event", "")).strip() for e in self.events]
        self.event_times = {}
        for e in self.events:
            raw = str(e.get("Event", "")).strip()
            try:
                stamp = float(e["T[s]"])
            except (KeyError, TypeError, ValueError):
                self.issues.append(f"事件表存在无法解析的行:{e}")
                continue
            self.event_times[raw] = stamp
            self.event_times.setdefault(event_label(raw), stamp)
            self.event_present.add(event_label(raw))
        for name in REQUIRED_EVENTS:
            if name not in self.event_present:
                self.issues.append(f"事件表缺少标准事件:{name}")
        if not names or event_label(names[-1]) != FINAL_EVENT_LABEL:
            self.issues.append(f"事件表末事件不是入轨(二级燃尽):{names[-1] if names else '空'}")
        # 事件表须按发生时刻升序(赛题表 3-5)
        event_times_seq = []
        for e in self.events:
            try:
                event_times_seq.append(float(e["T[s]"]))
            except (KeyError, TypeError, ValueError):
                event_times_seq.append(None)
        self.event_time_order_ok = True
        for a, b in zip(event_times_seq, event_times_seq[1:]):
            if a is not None and b is not None and b < a - 1e-9:
                self.event_time_order_ok = False
                self.issues.append("事件表未按发生时刻升序排列")
                break
        self.event_complete = all(name in self.event_present for name in REQUIRED_EVENTS)
        # 交付物存在性
        self.deliverables = detect_deliverables(self.dir)
        if not self.deliverables["报告"]:
            self.issues.append("未发现技术报告文件(pdf/docx)")
        if not self.deliverables["代码包"]:
            self.suspects.append("未发现代码包(zip 内无 .py/.m 源码),可复现性无法程序核验")
        # 提交文件指纹(公示留档)
        for path in sorted(self.dir.rglob("*")):
            if path.is_file() and path.suffix.lower() in (".csv", ".xlsx", ".pdf", ".zip", ".docx"):
                self.file_hashes.append([path.name, hashlib.sha256(path.read_bytes()).hexdigest()])

    # ---------------- 相位划分 ----------------
    def build_phases(self):
        et = self.event_times
        if all(k in et for k in ("一级点火", "一级关机", "二级一次点火", "二级一次关机",
                                 "二级二次点火")) and self.traj:
            t0 = self.traj[-1]["T[s]"]
            burn_end = et.get("入轨(二级燃尽)", t0)
            self.phases = [("burn1", et["一级点火"], et["一级关机"]),
                           ("coast_sep", et["一级关机"], et["二级一次点火"]),
                           ("burn2a", et["二级一次点火"], et["二级一次关机"]),
                           ("coast2", et["二级一次关机"], et["二级二次点火"]),
                           ("burn2b", et["二级二次点火"], burn_end)]
        else:
            # 兜底:按 DM 列划分燃烧/滑行段
            self.issues.append("标准事件名不全,相位按 DM 列兜底划分(结果供参考)")
            segs = []
            for s in self.traj:
                burning = (s["DM[kg/s]"] or 0) > 0.1
                if segs and segs[-1][0] == burning:
                    segs[-1][2] = s["T[s]"]
                else:
                    segs.append([burning, s["T[s]"], s["T[s]"]])
            self.phases = [("burn" if b else "coast", a, c) for b, a, c in segs]
        self.event_time_set = set()
        for e in self.events:
            try:
                self.event_time_set.add(float(e["T[s]"]))
            except (TypeError, ValueError):
                pass

    def straddles_event(self, i):
        """样本 i 的中心差分区间 (t[i-1], t[i+1]) 是否跨事件时刻。"""
        t_prev = self.traj[i - 1]["T[s]"] if i > 0 else None
        t_next = self.traj[i + 1]["T[s]"] if i + 1 < len(self.traj) else None
        if t_prev is None or t_next is None:
            return True
        for tev in self.event_time_set:
            if t_prev - 1e-9 < tev < t_next + 1e-9 and abs(tev - self.traj[i]["T[s]"]) > 1e-9:
                return True
            if abs(tev - self.traj[i]["T[s]"]) < 1e-9:
                return True
        return False

    # ---------------- 层 2:入轨判定与终端约束 ----------------
    def check_orbit(self):
        off = self.official
        last = self.traj[-1]
        if abs(last["T[s]"] - self.orbit_row["T[s]"]) > 1e-6:
            self.issues.append("轨道根数表时刻与轨迹末行不一致")
        r = [last[k] for k in ("XI[m]", "YI[m]", "ZI[m]")]
        v = [last[k] for k in ("VXI[m/s]", "VYI[m/s]", "VZI[m/s]")]
        el = state_elements(r, v, off.mu, off.re)
        self.el = el
        altitude_km = (el["radius"] - off.re) / 1000
        target_h = float(off.params["target"]["高度_km"])
        term = off.bounds["terminal"]
        rows = []
        items = [
            ("终端高度偏差", altitude_km - target_h, "km", float(term["高度偏差限值_km"])),
            ("终端速度偏差", el["speed"] - float(term["圆轨道速度_m_s"]), "m/s", float(term["速度偏差限值_m_s"])),
            ("终端弹道倾角", el["gamma"], "°", float(term["弹道倾角限值_deg"])),
            ("终端轨道倾角偏差", el["inc"] - float(term["轨道倾角目标_deg"]), "°", float(term["轨道倾角偏差限值_deg"])),
        ]
        self.terminal_values = {}
        for name, dev, unit, limit in items:
            occupancy = 100 * abs(dev) / limit
            verdict = "限内" if abs(dev) <= limit else "越界"
            rows.append([name, f"{dev:.6f}", unit, limit, f"{limit - abs(dev):.6f}",
                         f"{last['T[s]']:.2f}", verdict, "末行 ECI 状态复算", f"{occupancy:.4f}"])
            self.terminal_values[name] = {"dev": dev, "limit": limit, "occupancy": occupancy}
        self.terminal = rows
        # 交叉核对(与队方 orbit 表)
        pairs = [("半长轴", "km", el["a"] / 1000, self.orbit_row["a[km]"], "a[km]"),
                 ("偏心率", "1", el["e"], self.orbit_row["e"], "e"),
                 ("轨道倾角", "°", el["inc"], self.orbit_row["INC[deg]"], "INC[deg]"),
                 ("近地点高度", "km", el["hp"] / 1000, self.orbit_row["hp[km]"], "hp[km]"),
                 ("远地点高度", "km", el["ha"] / 1000, self.orbit_row["ha[km]"], "ha[km]"),
                 ("轨道周期", "s", el["period"], self.orbit_row["Period[s]"], "Period[s]"),
                 ("升交点赤经", "°", el["raan"], self.orbit_row["RAAN[deg]"], "RAAN[deg]")]
        cross = []
        self.cross_diffs = {}
        for name, unit, mine, table_val, key in pairs:
            if mine is None or table_val is None:
                continue
            diff = (mine - (table_val % 360 if unit == "°" and key == "RAAN[deg]" else table_val))
            cross.append([name, unit, f"{mine:.9f}", f"{table_val:.6f}", f"{diff:.9f}",
                          "参考" if key == "RAAN[deg]" else ""])
            self.cross_diffs[key] = abs(diff)
        # ARGP/TA:小偏心率下方向敏感,仅作参考
        for name, unit, mine, table_val, key in (("近地点幅角", "°", el["argp"], self.orbit_row.get("ARGP[deg]"), "ARGP[deg]"),
                                                ("真近点角", "°", el["ta"], self.orbit_row.get("TA[deg]"), "TA[deg]")):
            if mine is None or table_val is None:
                continue
            diff = (mine - table_val + 180) % 360 - 180
            cross.append([name, unit, f"{mine:.9f}", f"{table_val:.6f}", f"{diff:.9f}", "参考(小偏心率敏感)"])
        self.cross = cross
        # 入轨判定
        reasons = []
        for name, dev, unit, limit in items:
            if abs(dev) > limit:
                reasons.append(f"{name}越界(|{dev:.4f}|>{limit})")
        closed = el["e"] < 1.0 and el["hp"] >= off.aero_cutoff
        if not closed:
            reasons.append(f"轨道不闭合或近地点低于 {off.aero_cutoff / 1000:.0f} km(e={el['e']:.5g},hp={el['hp'] / 1000:.3f} km)")
        # 根数表交叉核对:按表 3-2 的分项阈值逐项判定(量纲不同,不能取单一最大差)
        cross_over = [k for k, tol in TOL["orbit_cross_pass"].items()
                      if self.cross_diffs.get(k, 0.0) > tol]
        if cross_over:
            worst = max((self.cross_diffs[k] / TOL["orbit_cross_pass"][k], k) for k in cross_over)
            reasons.append(f"根数表与末行状态交叉核对超差({','.join(cross_over)};"
                           f"最差 {worst[1]} 达阈值 {worst[0]:.2f} 倍)")
            self.suspects.append("入轨轨道根数表与轨迹末行状态不一致,须复核")
        # 事件时序完整性(赛题 3.4 / 方案 3.1):8 类事件齐全、末事件为入轨、按时刻升序
        missing_events = [n for n in REQUIRED_EVENTS if n not in getattr(self, "event_present", set())]
        if missing_events:
            reasons.append(f"事件表不完整(缺少:{','.join(missing_events)})")
        if self.events and event_label(self.events[-1].get("Event", "")) != FINAL_EVENT_LABEL:
            reasons.append(f"事件表末事件不是入轨(二级燃尽):{self.events[-1].get('Event', '')}")
        if not getattr(self, "event_time_order_ok", True):
            reasons.append("事件表未按发生时刻升序排列")
        self.insertion = {"判定": "成功" if not reasons else "未入轨", "理由": ";".join(reasons) or "终端四项约束满足、轨道闭合、根数表自洽",
                          "altitude_km": altitude_km, "speed": el["speed"], "inc": el["inc"],
                          "gamma": el["gamma"], "e": el["e"], "hp_km": el["hp"] / 1000,
                          "ha_km": el["ha"] / 1000, "a_km": el["a"] / 1000,
                          "period_s": el["period"], "terminal_time_s": last["T[s]"]}
        # 载荷与增益(在质量收支之后计算,见下)
        # 质量收支
        dropped = 0.0
        try:
            dropped = sum(float(e["dM[kg]"]) for e in self.events)
        except (TypeError, ValueError):
            self.issues.append("事件表 dM 列存在无法解析的值")
        start = self.traj[0]["M[kg]"]
        end = last["M[kg]"]
        self.mass_budget = {"start": start, "end": end, "propellant": off.propellant,
                            "dropped": dropped,
                            "residual": start - end - off.propellant - dropped}
        # 载荷 = M(t_f) − 7000 kg − m_rem(赛题说明 3.3 说明 7:提前关机时剩余推进剂
        # 须从载荷中扣除;m_rem 由质量收支复算:start − end − 403000 − dropped = −m_rem)
        residual = self.mass_budget["residual"]
        self.m_rem = max(0.0, -residual)
        self.payload = end - off.dry_mass - self.m_rem
        self.gain = self.payload - self.baseline_payload
        if self.m_rem > 0.5:
            self.suspects.append(
                f"终端疑似提前关机:按数据复算剩余二级推进剂 {self.m_rem:.2f} kg,已从载荷中扣除,请与报告申报值核对(赛题说明 3.3 说明 7)")
        elif residual > 0.05:
            self.suspects.append(
                f"质量收支存在 {residual:.3f} kg 无法解释的缺口(起飞质量大于消耗与抛离之和),请复核")

    # ---------------- 过程约束(audit.py 口径,基于提交列) ----------------
    def check_constraints(self):
        off = self.official
        path_bounds = off.bounds["path"]
        control = off.bounds["control"]
        traj = self.traj
        lo, hi = map(float, path_bounds["跨声速窗口_Ma"].split("~"))
        atmosphere = [s for s in traj if (s["Altitude[m]"] or 0) <= off.aero_cutoff + 1e-9]
        first_stop = self.event_times.get("一级关机", traj[-1]["T[s]"])
        second_start = self.event_times.get("二级一次点火", 0.0)
        checks = [
            ("动压", traj, "Q[kPa]", "kPa", "动压限值_kPa", "全程"),
            ("跨声速攻角", [s for s in atmosphere if lo <= (s["Ma"] or 0) <= hi], "ALP[deg]", "°",
             "攻角限值_跨声速_deg", f"86 km 内,跨声速 Ma {lo}~{hi}"),
            ("其他大气段攻角", [s for s in atmosphere if not lo <= (s["Ma"] or 0) <= hi], "ALP[deg]", "°",
             "攻角限值_其他段_deg", "86 km 内,跨声速窗口以外"),
            ("一级轴向过载", [s for s in traj if s["T[s]"] <= first_stop + 1e-9], "NX[g]", "g",
             "轴向过载限值_一级_g", "一级点火至一级关机"),
            ("二级轴向过载", [s for s in traj if s["T[s]"] >= second_start - 1e-9], "NX[g]", "g",
             "轴向过载限值_二级_g", "二级首次点火至终端"),
            ("法向过载", traj, "NY[g]", "g", "法向过载限值_g", "全程,取绝对值"),
        ]
        self.process_values = {}
        rows = list(self.terminal)
        for name, data, key, unit, bound, scope in checks:
            if not data:
                rows.append([name, "", unit, path_bounds[bound], "", "", "无样本", scope, ""])
                continue
            peak = max(data, key=lambda s: abs(s[key] or 0.0))
            observed = abs(peak[key] or 0.0)
            limit = float(path_bounds[bound])
            margin = limit - observed
            violation = max(0.0, observed - limit) / limit * 100
            verdict = "触限" if abs(margin) < 1e-9 else ("限内" if margin > 0 else "越界")
            rows.append([name, f"{observed:.6f}", unit, limit, f"{margin:.6f}",
                         f"{peak['T[s]']:.2f}", verdict, scope, f"{100 * observed / limit:.4f}"])
            self.process_values[name] = {"observed": observed, "limit": limit,
                                          "violation_pct": violation, "time": peak["T[s]"]}
        intervals = [(b["T[s]"] - a["T[s]"], a, b) for a, b in zip(traj, traj[1:])]
        rates = ((abs((b["ALP[deg]"] or 0) - (a["ALP[deg]"] or 0)) / dt, b["T[s]"])
                 for dt, a, b in intervals if dt > 0)
        if rates:
            rate, time = max(rates, key=lambda item: item[0])
        else:
            rate, time = 0.0, 0.0
        limit = float(control["攻角变化率限值_deg_s"])
        violation = max(0.0, rate - limit) / limit * 100
        rows.append(["攻角变化率", f"{rate:.6f}", "°/s", limit, f"{limit - rate:.6f}",
                     f"{time:.2f}", "触限" if abs(limit - rate) < 1e-9 else ("限内" if rate <= limit else "越界"),
                     "全程相邻异时样本", f"{100 * rate / limit:.4f}"])
        self.process_values["攻角变化率"] = {"observed": rate, "limit": limit,
                                              "violation_pct": violation, "time": time}
        self.constraints = rows
        self.max_violation = max(v["violation_pct"] for v in self.process_values.values()) if self.process_values else 0.0
        # 约束裕度总和(同分裁决证据,赛题说明 5.2:依次比较方法创新性得分、约束裕度总和、仿真运行时长)
        margins = []
        for info in self.terminal_values.values():
            margins.append(max(0.0, 100.0 - info["occupancy"]))
        for info in self.process_values.values():
            occ = 100.0 * info["observed"] / info["limit"] if info["limit"] else 0.0
            margins.append(max(0.0, 100.0 - occ))
        self.margin_sum_pct = sum(margins)

    # ---------------- 层 3:派生列自洽 ----------------
    def check_self_consistency(self):
        off = self.official
        traj = self.traj
        r0 = None
        cols = {name: {"abs": 0.0, "rel": 0.0, "over": 0} for name in
                ("Altitude[m]", "VI[m/s]", "THEfg[deg]", "INC[deg]", "L[deg]", "B[deg]",
                 "Downrange[km]", "Ma", "Q[kPa]", "P[kN]", "Drag[kN]", "DM[kg/s]",
                 "PHI[deg]", "PSI[deg]", "过载合成[g]")}
        for i, s in enumerate(traj):
            r = [s["XI[m]"], s["YI[m]"], s["ZI[m]"]]
            v = [s["VXI[m/s]"], s["VYI[m/s]"], s["VZI[m/s]"]]
            t = s["T[s]"]
            if r0 is None:
                r0 = vec_unit(r)
            radius = vec_norm(r)
            speed = vec_norm(v)
            alt = radius - off.re
            v_rel = vec_sub(v, vec_cross([0.0, 0.0, off.omega], r))
            vr = vec_norm(v_rel)
            _p, _tc, rho, sound = off.atmos.state(alt)
            q = 0.5 * rho * vr * vr
            mach = vr / sound if rho > 0 else 0.0
            alp = s["ALP[deg]"] or 0.0
            cx, _cy = off.aero.coefs(mach, alp)
            drag = cx * q * off.s_ref
            phase = self.phase_of(t)
            thr = self.throttle_at(t)
            # 事件 ±1.0 s 内为相位/采样边界区,推力与秒流量口径存在关机/点火歧义,跳过模型核对
            near_boundary = any(abs(t - tev) <= 1.0 for tev in self.event_time_set)
            if phase == "burn1":
                t_pred = off.thrust_stage1(alt, thr) / 1000
                dm_pred = off.mdot1 * thr
            elif phase in ("burn2a", "burn2b"):
                t_pred = off.thrust_stage2(thr) / 1000
                dm_pred = off.mdot2 * thr
            else:
                t_pred, dm_pred = 0.0, 0.0
                if (s["P[kN]"] or 0) > 1.0:
                    t_pred = None  # 点火时刻行的相位歧义,容后核对
            if near_boundary:
                t_pred = None
                dm_pred = None
            hvec = vec_cross(r, v)
            inc = math.degrees(math.acos(hvec[2] / vec_norm(hvec))) if vec_norm(hvec) > 0 else 0.0
            gamma = math.degrees(math.asin(vec_dot(r, v) / (radius * speed))) if speed > 0 else 0.0
            ang = math.acos(max(-1.0, min(1.0, vec_dot(r0, vec_unit(r)))))
            downrange = off.re * ang / 1000
            th = off.omega * t
            r_f = [math.cos(th) * r[0] + math.sin(th) * r[1],
                   -math.sin(th) * r[0] + math.cos(th) * r[1], r[2]]
            lon = math.degrees(math.atan2(r_f[1], r_f[0]))
            lat = math.degrees(math.asin(max(-1.0, min(1.0, r_f[2] / vec_norm(r_f)))))
            phi_pred = self.interp_program(t, "phi")
            psi_pred = self.interp_program(t, "psi")
            predicted = {"Altitude[m]": alt, "VI[m/s]": speed, "THEfg[deg]": gamma,
                         "INC[deg]": inc, "L[deg]": lon, "B[deg]": lat,
                         "Downrange[km]": downrange, "Ma": mach, "Q[kPa]": q / 1000,
                         "Drag[kN]": drag / 1000, "DM[kg/s]": dm_pred,
                         "PHI[deg]": phi_pred, "PSI[deg]": psi_pred}
            if t_pred is not None:
                predicted["P[kN]"] = t_pred
            # 过载合成 |a-g|/g0(中心差分,不跨事件)
            if not self.straddles_event(i) and 0 < i < len(traj) - 1:
                dt = traj[i + 1]["T[s]"] - traj[i - 1]["T[s]"]
                if dt > 1e-9:
                    acc = [(traj[i + 1][k] - traj[i - 1][k]) / dt
                           for k in ("VXI[m/s]", "VYI[m/s]", "VZI[m/s]")]
                    gvec = vec_scale(r, -off.mu / radius ** 3)
                    n_mag = vec_norm(vec_sub(acc, gvec)) / off.g0
                    predicted["过载合成[g]"] = n_mag
            for name, mine in predicted.items():
                theirs = s.get(name if name != "过载合成[g]" else "NX[g]")
                if name == "过载合成[g]":
                    theirs = math.sqrt((s["NX[g]"] or 0) ** 2 + (s["NY[g]"] or 0) ** 2 + (s["NZ[g]"] or 0) ** 2)
                if mine is None or theirs is None:
                    continue
                dabs = abs(mine - theirs)
                drel = dabs / max(abs(theirs), 1e-9)
                tol_abs = TOL["col_abs"].get(name, 0.05)
                tol_rel = TOL["col_rel"].get(name, 0.02)
                if name == "DM[kg/s]":
                    # 与两种发动机秒流量模型任一口径匹配即通过;容差覆盖燃尽段闭环节流的采样插值误差
                    candidates = {off.mdot1 * thr, off.mdot2 * thr, 0.0}
                    ok = any(abs(theirs - cand) <= max(0.5, 0.01 * abs(cand)) for cand in candidates)
                    if not ok:
                        cols[name]["over"] += 1
                    cols[name]["abs"] = max(cols[name]["abs"], dabs)
                    cols[name]["rel"] = max(cols[name]["rel"], drel)
                    continue
                if dabs > tol_abs and drel > tol_rel:
                    cols[name]["over"] += 1
                cols[name]["abs"] = max(cols[name]["abs"], dabs)
                cols[name]["rel"] = max(cols[name]["rel"], drel)
            self._last_state = (alt, vr, rho, q, mach)
        total = max(len(traj), 1)
        rows = []
        for name, stat in cols.items():
            over = stat["over"]
            rows.append([name, "由 ECI 状态/官方模型独立复算", total,
                         f"{stat['abs']:.6g}", f"{stat['rel']:.6g}", over,
                         "一致" if over == 0 else ("轻微偏差" if over <= 0.02 * total else "超差")])
        self.selfcheck = rows
        self.selfcheck_over = {name: stat["over"] for name, stat in cols.items()}

    # ---------------- 层 4:物理一致性 ----------------
    def check_physics(self):
        off = self.official
        traj = self.traj
        n = len(traj)
        kin_rel = []
        vac_rel = []
        vac_dir = []
        atm_along = []
        atm_perp_in_band = []
        coast_rel = []
        energy_drift = []
        mass_resid = []
        for i in range(n):
            s = traj[i]
            t = s["T[s]"]
            r = [s["XI[m]"], s["YI[m]"], s["ZI[m]"]]
            v = [s["VXI[m/s]"], s["VYI[m/s]"], s["VZI[m/s]"]]
            radius = vec_norm(r)
            speed = vec_norm(v)
            # ---- 运动学:中心差分 r' = v ----
            if 0 < i < n - 1 and not self.straddles_event(i):
                dt = traj[i + 1]["T[s]"] - traj[i - 1]["T[s]"]
                if dt > 1e-9:
                    rdot = [(traj[i + 1][k] - traj[i - 1][k]) / dt
                            for k in ("XI[m]", "YI[m]", "ZI[m]")]
                    err = vec_norm(vec_sub(rdot, v))
                    kin_rel.append(err / max(speed, 1.0))
            # ---- 动力学:真空段/大气段 ----
            if 0 < i < n - 1 and not self.straddles_event(i):
                dt = traj[i + 1]["T[s]"] - traj[i - 1]["T[s]"]
                if dt > 1e-9:
                    acc = [(traj[i + 1][k] - traj[i - 1][k]) / dt
                           for k in ("VXI[m/s]", "VYI[m/s]", "VZI[m/s]")]
                    gvec = vec_scale(r, -off.mu / radius ** 3)
                    a_ng = vec_norm(vec_sub(acc, gvec))          # |a-g|
                    mass = s["M[kg]"]
                    alt = radius - off.re
                    phase = self.phase_of(t)
                    thr = self.throttle_at(t)
                    alp = abs(s["ALP[deg]"] or 0.0)
                    v_rel = vec_sub(v, vec_cross([0.0, 0.0, off.omega], r))
                    vr = vec_norm(v_rel)
                    if phase is None:
                        continue
                    if alt > off.aero_cutoff:
                        # 真空:|a-g| = T/m(燃烧) 或 0(滑行)
                        if self._burn_kind(phase):
                            t_pred = (off.thrust_stage1(alt, thr) if phase == "burn1"
                                      else off.thrust_stage2(thr)) / mass
                            if t_pred > 0:
                                vac_rel.append(abs(a_ng - t_pred) / t_pred)
                                # 推力方向核对(式 4-11 口径):重建方向 u_T 应满足
                                # u_T · r̂ = sin(PHI)(ϑ 为推力方向与当地水平面夹角)
                                a_vec = vec_sub(acc, gvec)
                                if vec_norm(a_vec) > 0:
                                    u_t = vec_unit(a_vec)
                                    rhat = vec_unit(r)
                                    phi_rad = math.radians(s["PHI[deg]"] or 0.0)
                                    vac_dir.append(abs(vec_dot(u_t, rhat) - math.sin(phi_rad)))
                    else:
                        if vr < 10.0:
                            continue
                        _p, _tc, rho, _snd = off.atmos.state(alt)
                        q = 0.5 * rho * vr * vr
                        mach = vr / _snd
                        cx, cy = off.aero.coefs(mach, s["ALP[deg]"] or 0.0)
                        drag = cx * q * off.s_ref
                        lift = abs(cy) * q * off.s_ref
                        t_mag = ((off.thrust_stage1(alt, thr) if phase == "burn1"
                                  else off.thrust_stage2(thr)) if self._burn_kind(phase) else 0.0)
                        u_rel = vec_unit(v_rel)
                        along = vec_dot(vec_sub(acc, gvec), u_rel)
                        along_pred = (t_mag * math.cos(math.radians(alp)) - drag) / mass
                        denom = max(t_mag / mass, 1.0)
                        atm_along.append(abs(along - along_pred) / denom)
                        perp = vec_norm(vec_sub(vec_sub(acc, gvec), vec_scale(u_rel, along)))
                        lo = max(0.0, t_mag * math.sin(math.radians(alp)) - lift) / mass
                        hi = (t_mag * math.sin(math.radians(alp)) + lift) / mass
                        tol = max(0.1, 0.2 * t_mag / mass)
                        atm_perp_in_band.append(1.0 if (perp >= lo - tol and perp <= hi + tol) else 0.0)
            # ---- 质量链路 ----
            if i + 1 < n:
                sn = traj[i + 1]
                dt = sn["T[s]"] - t
                if dt > 1e-9 and not self._near_event(t) and not self._near_event(sn["T[s]"]):
                    phase = self.phase_of(t)
                    if phase is not None and phase == self.phase_of(sn["T[s]"]):
                        if self._burn_kind(phase):
                            expect = s["M[kg]"] - 0.5 * ((s["DM[kg/s]"] or 0) + (sn["DM[kg/s]"] or 0)) * dt
                        else:
                            expect = s["M[kg]"]
                        mass_resid.append(abs(sn["M[kg]"] - expect))
        # ---- 滑行段二体外推闭合 + 能量守恒 ----
        coast_arcs = []
        for kind, t0, t1 in self.phases:
            if kind.startswith("coast"):
                idx = [i for i, s in enumerate(traj) if t0 - 1e-6 <= s["T[s]"] <= t1 + 1e-6]
                # 只取全弧段高于气动截断高度的真空滑行
                vacuum = [i for i in idx if (vec_norm([traj[i]["XI[m]"], traj[i]["YI[m]"], traj[i]["ZI[m]"]]) - off.re) > off.aero_cutoff]
                if len(vacuum) >= 3:
                    coast_arcs.append((kind, vacuum))
        for kind, idx in coast_arcs:
            s0 = traj[idx[0]]
            r0v = [s0["XI[m]"], s0["YI[m]"], s0["ZI[m]"]]
            v0v = [s0["VXI[m/s]"], s0["VYI[m/s]"], s0["VZI[m/s]"]]
            times = [traj[i]["T[s]"] - s0["T[s]"] for i in idx[1:]]
            prop = kepler_arc(r0v, v0v, times, off.mu)
            e0 = vec_norm(v0v) ** 2 / 2 - off.mu / vec_norm(r0v)
            for i, (rp, _vp) in zip(idx[1:], prop):
                s = traj[i]
                r_actual = [s["XI[m]"], s["YI[m]"], s["ZI[m]"]]
                v_actual = [s["VXI[m/s]"], s["VYI[m/s]"], s["VZI[m/s]"]]
                coast_rel.append(vec_norm(vec_sub(rp, r_actual)) / vec_norm(r_actual))
                e1 = vec_norm(v_actual) ** 2 / 2 - off.mu / vec_norm(r_actual)
                energy_drift.append(abs(e1 - e0) / abs(e0))
        # ---- 主动段能量上界:ΔE 不得超过推力做功上界 ∫(T/m)·v dt(方案表 3-2)----
        # 基准真实弹道该比值 0.93~0.998;>1 意味着数据声称的能量增益超出推进剂可提供的上限
        energy_gain = []
        for kind, t0, t1 in self.phases:
            if not self._burn_kind(kind):
                continue
            idx = [i for i, s in enumerate(traj) if t0 - 1e-6 <= s["T[s]"] <= t1 + 1e-6]
            if len(idx) < 2:
                continue
            s_first, s_last = traj[idx[0]], traj[idx[-1]]
            r_first = [s_first["XI[m]"], s_first["YI[m]"], s_first["ZI[m]"]]
            r_last = [s_last["XI[m]"], s_last["YI[m]"], s_last["ZI[m]"]]
            v_first = [s_first["VXI[m/s]"], s_first["VYI[m/s]"], s_first["VZI[m/s]"]]
            v_last = [s_last["VXI[m/s]"], s_last["VYI[m/s]"], s_last["VZI[m/s]"]]
            delta_e = (vec_norm(v_last) ** 2 / 2 - off.mu / vec_norm(r_last)
                       - (vec_norm(v_first) ** 2 / 2 - off.mu / vec_norm(r_first)))
            bound = 0.0
            for a, b in zip(idx, idx[1:]):
                sa, sb = traj[a], traj[b]
                dt = sb["T[s]"] - sa["T[s]"]
                if dt <= 0:
                    continue
                pa = [sa["XI[m]"], sa["YI[m]"], sa["ZI[m]"]]
                pb = [sb["XI[m]"], sb["YI[m]"], sb["ZI[m]"]]
                va = vec_norm([sa["VXI[m/s]"], sa["VYI[m/s]"], sa["VZI[m/s]"]])
                vb = vec_norm([sb["VXI[m/s]"], sb["VYI[m/s]"], sb["VZI[m/s]"]])
                alt_a = vec_norm(pa) - off.re
                alt_b = vec_norm(pb) - off.re
                if kind == "burn1":
                    thrust_a = off.thrust_stage1(alt_a, self.throttle_at(sa["T[s]"]))
                    thrust_b = off.thrust_stage1(alt_b, self.throttle_at(sb["T[s]"]))
                else:
                    thrust_a = off.thrust_stage2(self.throttle_at(sa["T[s]"]))
                    thrust_b = off.thrust_stage2(self.throttle_at(sb["T[s]"]))
                power_a = thrust_a / max(sa["M[kg]"], 1e-9) * va
                power_b = thrust_b / max(sb["M[kg]"], 1e-9) * vb
                bound += 0.5 * (power_a + power_b) * dt
            if bound > 0:
                energy_gain.append(delta_e / bound)
        kin_sorted = sorted(kin_rel)
        vac_sorted = sorted(vac_rel)
        rows = []
        stats = {
            "运动学一致性": (len(kin_rel), percentile(kin_sorted, 0.95), max(kin_rel) if kin_rel else 0.0, "中心差分位置速度相对偏差"),
            "真空段推力闭合": (len(vac_rel), percentile(vac_sorted, 0.95), max(vac_rel) if vac_rel else 0.0, "||a-g|-T/m|/(T/m)"),
            "真空段推力方向核对": (len(vac_dir), percentile(sorted(vac_dir), 0.95), max(vac_dir) if vac_dir else 0.0, "|u_T·r̂ − sin(PHI)|(式 4-11 口径)"),
            "大气段合力平衡(沿相对速度)": (len(atm_along), percentile(sorted(atm_along), 0.95), max(atm_along) if atm_along else 0.0, "沿相对速度分量相对偏差"),
            "大气段合力平衡(法向带)": (len(atm_perp_in_band), sum(atm_perp_in_band) / len(atm_perp_in_band) if atm_perp_in_band else 1.0, 1.0, "落入预测带比例"),
            "滑行段二体闭合": (len(coast_rel), percentile(sorted(coast_rel), 0.95), max(coast_rel) if coast_rel else 0.0, "二体外推位置相对偏差"),
            "能量闭合(滑行段能量漂移)": (len(energy_drift), percentile(sorted(energy_drift), 0.95), max(energy_drift) if energy_drift else 0.0, "|ΔE|/|E|"),
            "能量闭合(主动段推力做功上界)": (len(energy_gain), max(energy_gain) if energy_gain else 0.0,
                                            max(energy_gain) if energy_gain else 0.0,
                                            "ΔE/(∫(T/m)·v dt) 比值,>1 即超出推力做功上界"),
            "质量链路连续性": (len(mass_resid), percentile(sorted(mass_resid), 0.95), max(mass_resid) if mass_resid else 0.0, "逐段质量残差(kg)"),
        }
        verdicts = {}
        for name, (count, p95, worst, note) in stats.items():
            if name == "运动学一致性":
                verdict = "通过" if p95 < TOL["kin_rel_warn"] else ("边缘" if p95 < TOL["kin_rel_bad"] else "超差")
            elif name == "真空段推力闭合":
                verdict = "通过" if p95 < TOL["vac_rel_warn"] else ("边缘" if p95 < TOL["vac_rel_bad"] else "超差")
            elif name == "真空段推力方向核对":
                verdict = "通过" if p95 < TOL["vac_dir_warn"] else ("边缘" if p95 < TOL["vac_dir_bad"] else "超差")
            elif name.startswith("大气段合力平衡(沿"):
                verdict = "通过" if p95 < TOL["atm_along_warn"] else ("边缘" if p95 < TOL["atm_along_bad"] else "超差")
            elif name.startswith("大气段合力平衡(法"):
                verdict = "通过" if p95 >= TOL["atm_perp_ok"] else ("边缘" if p95 >= TOL["atm_perp_bad"] else "超差")
            elif name == "滑行段二体闭合":
                verdict = "通过" if worst < TOL["coast_rel_warn"] else ("边缘" if worst < TOL["coast_rel_bad"] else "超差")
            elif name.startswith("能量闭合(主动段"):
                verdict = "通过" if worst < TOL["energy_gain_warn"] else (
                    "边缘" if worst < TOL["energy_gain_bad"] else "超差")
            elif name.startswith("能量闭合"):
                verdict = "通过" if worst < TOL["energy_warn"] else ("边缘" if worst < TOL["energy_bad"] else "超差")
            else:
                verdict = "通过" if p95 < TOL["mass_kg_warn"] else ("边缘" if p95 < TOL["mass_kg_bad"] else "超差")
            verdicts[name] = verdict
            rows.append([name, f"{count}", f"{p95:.6g}", f"{worst:.6g}", verdict, note])
        # 合理性边界
        sanity_bad = 0
        for s in traj:
            r = [s["XI[m]"], s["YI[m]"], s["ZI[m]"]]
            alt = vec_norm(r) - off.re
            speed = vec_norm([s["VXI[m/s]"], s["VYI[m/s]"], s["VZI[m/s]"]])
            if alt < -1.0 or speed > 12000 or (s["M[kg]"] or 0) <= 0:
                sanity_bad += 1
        mono_bad = 0
        for a, b in zip(traj, traj[1:]):
            dt = b["T[s]"] - a["T[s]"]
            if dt > 1e-9 and b["M[kg]"] > a["M[kg]"] + 1e-6:
                mono_bad += 1
        # 时间单调(方案表 3-2:高度非负、时间单调、速度合理、质量非增)
        time_bad = sum(1 for a, b in zip(traj, traj[1:]) if b["T[s]"] < a["T[s]"] - 1e-9)
        boundary_ok = sanity_bad == 0 and mono_bad == 0 and time_bad == 0
        rows.append(["合理性边界(高度/速度/质量)", f"{len(traj)}", f"{sanity_bad}", f"{mono_bad}",
                     "通过" if boundary_ok else "超差",
                     "高度≥-1m、速度<12km/s、质量非增、时间单调"])
        verdicts["合理性边界(高度/速度/质量/时间)"] = "通过" if boundary_ok else "超差"
        self.time_order_bad = time_bad
        self.physics = rows
        self.physics_verdicts = verdicts
        self.phys_stats = stats
        if "超差" in verdicts.values():
            self.suspects.append("物理一致性检验存在超差项,数据可信性存疑,建议按 PPT 条款用参赛队代码复跑核验")

    # ---------------- 事件与固定时序 ----------------
    def check_events(self):
        off = self.official
        by_time = {}
        for s in self.traj:
            by_time.setdefault(round(s["T[s]"], 9), []).append(s)
        rows = []
        matched = 0
        for e in self.events:
            try:
                t, m, drop = (float(e["T[s]"]), float(e["M[kg]"]), float(e["dM[kg]"]))
            except (KeyError, TypeError, ValueError):
                rows.append([str(e.get("Event", "?")), "", "", "", "", "", "事件行解析失败"])
                continue
            matches = by_time.get(round(t, 9), [])
            ok = any(abs(x["M[kg]"] - m) < 0.011 for x in matches)
            if drop:
                ok = (len(matches) == 2 and abs(matches[0]["M[kg]"] - m) < 0.011
                      and abs(matches[0]["M[kg]"] - matches[1]["M[kg]"] - drop) < 0.011)
            state_ok = ""
            if matches:
                ref = matches[0]
                try:
                    d_alt = abs((ref["Altitude[m]"] or 0) - float(e.get("Altitude[m]") or 0))
                    d_vi = abs((ref["VI[m/s]"] or 0) - float(e.get("VI[m/s]") or 0))
                    d_the = abs((ref["THEfg[deg]"] or 0) - float(e.get("THEfg[deg]") or 0))
                    state_ok = "一致" if (d_alt < 1.0 and d_vi < 0.05 and d_the < 0.01) else "状态列不一致"
                except (TypeError, ValueError):
                    state_ok = "事件状态列解析失败"
            matched += 1 if ok else 0
            rows.append([str(e.get("Event", "?")), f"{t:.6f}", len(matches), f"{m:.6f}",
                         f"{drop:.6f}", "一致" if ok else "需复核", state_ok])
        self.event_check = rows
        # 事件匹配的分母固定为官方 8 类事件:少交事件不能再算出全员匹配
        required = len(REQUIRED_EVENTS)
        self.event_matched = (matched, required)
        self.event_missing = max(0, required - len(self.events))
        # 固定时序与抛罩高度
        et = self.event_times
        seq = off.params["sequence"]
        comp = []
        delay1 = delay2 = None
        if "一级关机" in et and "级间分离" in et:
            delay1 = et["级间分离"] - et["一级关机"]
            want1 = float(seq["一级关机至分离_s"])
            comp.append(("一级关机至分离", f"{delay1:.6f}", "s", f"{want1:.6f}",
                         "一致" if abs(delay1 - want1) <= 0.01 else "超差"))
        if "级间分离" in et and "二级一次点火" in et:
            delay2 = et["二级一次点火"] - et["级间分离"]
            want2 = float(seq["分离至二级一次点火_s"])
            comp.append(("分离至二级一次点火", f"{delay2:.6f}", "s", f"{want2:.6f}",
                         "一致" if abs(delay2 - want2) <= 0.01 else "超差"))
        fairing_ok = None
        if "抛整流罩" in et:
            want_h = float(off.params["fairing"]["抛罩高度_m"])
            try:
                row = next(e for e in self.events if str(e["Event"]).strip() == "抛整流罩")
                h_event = float(row["Altitude[m]"])
                fairing_ok = abs(h_event - want_h) <= 100.0
                # 方案 V1.1 表 4-5:±100 m 一致;100 m~1 km 记半分;超过 1 km 或低于约定记 0 分
                if fairing_ok:
                    verdict = "一致"
                elif want_h <= h_event <= want_h + 1000.0:
                    verdict = "提示"
                    self.suspects.append(
                        f"抛罩高度 {h_event / 1000:.3f} km 高于约定 100 km 但在 1 km 以内,记半分,请评委复核")
                elif h_event > want_h + 1000.0:
                    verdict = "超差"
                    self.suspects.append(
                        f"抛罩高度 {h_event / 1000:.3f} km 超过约定 1 km 以上,按方案 V1.1 记 0 分")
                else:
                    verdict = "超差"
                    self.suspects.append(f"抛罩高度 {h_event / 1000:.3f} km 低于约定 100 km,记 0 分")
                comp.append(("抛罩高度", f"{h_event:.3f}", "m", f"{want_h:.1f}", verdict))
            except StopIteration:
                pass
        # 节流范围
        thr_values = [p["thr"] for p in self.program if p["thr"] is not None]
        control = off.bounds["control"]
        thr_lo, thr_hi = map(float, control["节流范围"].split("~"))
        if thr_values:
            tmin, tmax = min(thr_values), max(thr_values)
            in_range = thr_lo <= tmin and tmax <= thr_hi
            comp.append(("节流范围", f"{tmin:.4f}~{tmax:.4f}", "-", f"{thr_lo}~{thr_hi}",
                         "一致" if in_range else "超差"))
            self.throttle_range = (tmin, tmax, in_range)
        # 节点数:以队方申报为准(方案表 4-5),检测值作佐证
        nodes = self.detect_program_nodes()
        node_limit = int(float(control.get("程序角节点数上限", "12")))
        detected = nodes["total"]
        declared = self.declared_nodes
        judged = declared if declared is not None else detected
        comp.append(("程序角节点数(检测)", f"{detected}", "个", f"≤{node_limit}",
                     "未超限" if detected <= node_limit else "超出上限"))
        if declared is not None:
            comp.append(("程序角节点数(申报)", f"{declared}", "个", f"≤{node_limit}",
                         "未超限" if declared <= node_limit else "超出上限"))
        self.node_info = dict(nodes, declared=declared, judged=judged)
        if detected > node_limit and declared is None:
            self.suspects.append(f"程序角检测节点数 {detected} 超上限 {node_limit},且未找到有效申报"
                                 "(报告/附表标注「节点数」);按方案表 4-5 记 0 分并列为疑点,请评委复核")
        elif detected > node_limit:
            self.suspects.append(f"程序角检测节点数 {detected} 超上限,但队方申报 {declared} 个;"
                                 "以申报为准,请评委复核报告中的参数化说明")
        if declared is not None and judged > node_limit:
            self.suspects.append(f"程序角申报节点数 {declared} 超上限 {node_limit},按方案表 4-5 记 0 分")
        self.compliance = comp
        self.node_info = dict(nodes, declared=declared, judged=judged)

    def detect_program_nodes(self):
        """程序角节点启发式检测。

        对去重后的程序表做贪心分段线性拟合(容差 0.02°):
        真节点参数化的采样表会精确恢复出拐点;采样网格不在节点时刻上时,
        相邻微段被合并为单一拐点,避免重复计数。连续曲线程序(非节点参数化)
        会给出偏大的段数,检测值仅供参考,以队方申报为准。
        """
        rows = [p for p in self.program if p["t"] is not None]
        dedup = []
        for p in rows:
            if dedup and p["t"] - dedup[-1]["t"] < 0.05:
                continue
            dedup.append(p)

        def fit_nodes(series, tol=0.02):
            if len(series) < 2:
                return [series[0][0]] if series else []
            nodes = []
            i = 0
            while i < len(series) - 1:
                t0, v0 = series[i]
                best = i + 1
                for j in range(i + 1, len(series)):
                    tj, vj = series[j]
                    ok = True
                    for k in range(i + 1, j):
                        tk, vk = series[k]
                        chord = v0 + (vj - v0) * (tk - t0) / (tj - t0)
                        if abs(vk - chord) > tol:
                            ok = False
                            break
                    if ok:
                        best = j
                    else:
                        break
                nodes.append(series[best][0])
                i = best
            return nodes

        phi_series = [(p["t"], p["phi"]) for p in dedup if p["phi"] is not None]
        psi_series = [(p["t"], p["psi"]) for p in dedup if p["psi"] is not None]
        phi_nodes = fit_nodes(phi_series)
        phi_breaks = max(len(phi_nodes) - 1, 0)
        psi_extra = 0
        if psi_series and any(abs(v) > 1e-9 for _t, v in psi_series):
            psi_nodes = fit_nodes(psi_series)
            psi_extra = max(len(psi_nodes) - 1, 0)
        elif psi_series:
            psi_extra = 0
        total = len(phi_nodes) + 1 + psi_extra  # 分段数+1 为定义节点数(含首尾)
        return {"total": total, "phi_breaks": phi_breaks, "psi_extra": psi_extra,
                "phi_node_times": [round(t, 3) for t in phi_nodes[:20]],
                "rows": len(rows), "dedup": len(dedup),
                "note": "贪心分段线性拟合(0.02°)估计的节点数;以队方申报为准,采样表检测为佐证"}

    # ---------------- 平滑性指标 ----------------
    def check_smoothness(self):
        traj = self.traj
        rows = []
        # PHI(traj 列)斜率反转
        phi = [(s["T[s]"], s["PHI[deg]"] or 0.0)
               for i, s in enumerate(traj) if not self.straddles_event(i)]
        segs = []
        for (t0, p0), (t1, p1) in zip(phi, phi[1:]):
            if t1 - t0 > 1e-9:
                segs.append((p1 - p0) / (t1 - t0))
        reversals = 0
        for a, b in zip(segs, segs[1:]):
            if a * b < 0 and abs(a - b) > 1e-3:
                reversals += 1
        max_rate = max((abs(x) for x in segs), default=0.0)
        rows.append(["程序角 PHI 斜率反转次数(全程)", f"{reversals}", "次", "品质参考:单调俯倾弹道应为 0~2 次"])
        rows.append(["程序角 PHI 最大变化率", f"{max_rate:.4f}", "°/s", "品质参考:与攻角变化率限值同量级"])
        # ALP 高通振荡:5 点滑动均值去除趋势后过零
        alps = [s["ALP[deg]"] or 0.0 for s in traj]
        oscillations = 0
        if len(alps) > 10:
            detrended = []
            for i in range(2, len(alps) - 2):
                detrended.append(alps[i] - sum(alps[i - 2:i + 3]) / 5)
            for a, b in zip(detrended, detrended[1:]):
                if a * b < 0 and abs(a - b) > 0.02:
                    oscillations += 1
        rows.append(["攻角 ALP 振荡计数(全程去趋势过零)", f"{oscillations}", "次", "品质参考:光滑弹道应接近 0"])
        atm_alp = [abs(s["ALP[deg]"] or 0.0) for s in traj if (s["Altitude[m]"] or 0) <= self.official.aero_cutoff]
        vac_alp = [abs(s["ALP[deg]"] or 0.0) for s in traj if (s["Altitude[m]"] or 0) > self.official.aero_cutoff]
        rows.append(["攻角 ALP 峰值(86 km 内大气段)", f"{max(atm_alp, default=0.0):.4f}", "°",
                     "受跨声速 3°/其他段 8° 限值约束,与约束复核口径一致"])
        rows.append(["ALP 峰值(86 km 以上,推力-速度夹角)", f"{max(vac_alp, default=0.0):.4f}", "°",
                     "气动已关闭、不受攻角限值,仅供姿态品质参考"])
        # 过载 jerk:事件窗外的加加速度突跳
        nx = [(s["T[s]"], math.sqrt((s["NX[g]"] or 0) ** 2 + (s["NY[g]"] or 0) ** 2 + (s["NZ[g]"] or 0) ** 2))
              for s in traj]
        spikes = 0
        for (t0, n0), (t1, n1) in zip(nx, nx[1:]):
            dt = t1 - t0
            if dt <= 1e-9:
                continue
            jerk = abs(n1 - n0) / dt
            if jerk > 1.0 and not any(abs(t0 - tev) < 1.5 or abs(t1 - tev) < 1.5 for tev in self.event_time_set):
                spikes += 1
        rows.append(["过载加加速度突跳(事件窗外,>1 g/s)", f"{spikes}", "次", "品质参考:真实推力连续,应接近 0"])
        # 高度二阶差分能量:仅在等间距且不含事件时刻的相邻三元组上计算
        # (事件行与均匀网格错位会产生间距差伪影,同刻双行同样剔除)
        mono = [(s["T[s]"], s["Altitude[m]"]) for i, s in enumerate(traj)
                if i == 0 or s["T[s]"] - traj[i - 1]["T[s]"] > 1e-9]
        second = []
        for j in range(1, len(mono) - 1):
            t0, a = mono[j - 1]
            t1, b = mono[j]
            t2, c = mono[j + 1]
            d1, d2 = t1 - t0, t2 - t1
            if None in (a, b, c) or d1 <= 1e-6 or d2 <= 1e-6:
                continue
            if abs(d1 - d2) / max(d1, d2) > 0.01:
                continue
            if any(t0 - 1e-6 < tev < t2 + 1e-6 for tev in self.event_time_set):
                continue
            second.append(abs(a - 2 * b + c))
        rows.append(["高度二阶差分最大值(等间距网格)", f"{max(second, default=0.0):.4f}", "m",
                     "品质参考:0.5 s 采样下爬升剖面应 < 数十米;已剔除事件错位与同刻双行样本"])
        # 节流抖动
        thr_series = [(p["t"], p["thr"]) for p in self.program if p["thr"] is not None]
        thr_jumps = 0
        for (t0, a), (t1, b) in zip(thr_series, thr_series[1:]):
            if t1 - t0 > 1e-9 and abs(b - a) > 0.05 and not any(abs(t1 - tev) < 1.0 for tev in self.event_time_set):
                thr_jumps += 1
        rows.append(["节流指令跳变(事件窗外,>0.05)", f"{thr_jumps}", "次", "品质参考:计划斜坡外应为 0"])
        self.smooth = rows
        self.smooth_summary = {"phi_reversals": reversals, "phi_max_rate": max_rate,
                               "alp_oscillations": oscillations, "overload_spikes": spikes,
                               "alt_second_diff": max(second, default=0.0),
                               "throttle_jumps": thr_jumps}

    def detect_declared_nodes(self):
        """读取队方申报的程序角节点数(方案表 4-5:以申报为准,检测为佐证)。

        在队目录的 txt/md/docx 文本中查找「节点数: N」或「程序角节点数 N」;
        docx 按 OOXML 解压取文本(仍为零第三方依赖)。找不到则返回 None。
        """
        pattern = re.compile(r"(?:程序角)?节点数\s*[:：=]?\s*(\d{1,3})")
        candidates = []
        for path in sorted(self.dir.rglob("*")):
            if not path.is_file() or path.suffix.lower() not in (".txt", ".md", ".docx"):
                continue
            try:
                if path.stat().st_size > 5 * 1024 * 1024:
                    continue
                if path.suffix.lower() == ".docx":
                    with zipfile.ZipFile(path) as zf:
                        if "word/document.xml" not in zf.namelist():
                            continue
                        root = ET.fromstring(zf.read("word/document.xml"))
                    text = "".join(t.text or "" for t in root.iter()
                                   if t.tag.endswith("}t"))
                else:
                    text = read_text_auto(path)
            except Exception:  # noqa: BLE001 —— 申报文件损坏不影响评测
                continue
            candidates.append((path.name, text))
        for name, text in candidates:
            match = pattern.search(text)
            if match:
                self.nodes_declared_from = name
                return int(match.group(1))
        return None

    # ---------------- 评分 ----------------
    def score_auto(self):
        rows = []
        # 模型正确性·自动
        verdicts = getattr(self, "physics_verdicts", {})
        cross_ok = all(self.cross_diffs.get(k, 0.0) <= tol
                       for k, tol in TOL["orbit_cross_pass"].items())
        model_items = [
            ("轨道根数交叉核对", 1.5, cross_ok, None),
            ("运动学一致性", 1.5, verdicts.get("运动学一致性") == "通过",
             verdicts.get("运动学一致性") != "超差"),
            ("真空段推力闭合", 1.5, verdicts.get("真空段推力闭合") == "通过"
             and verdicts.get("真空段推力方向核对") == "通过",
             verdicts.get("真空段推力闭合") != "超差"
             and verdicts.get("真空段推力方向核对") != "超差"),
            ("大气段合力平衡", 0.5, verdicts.get("大气段合力平衡(沿相对速度)") == "通过"
             and verdicts.get("大气段合力平衡(法向带)") == "通过",
             verdicts.get("大气段合力平衡(沿相对速度)") != "超差"
             and verdicts.get("大气段合力平衡(法向带)") != "超差"),
            ("滑行段二体闭合", 1.0, verdicts.get("滑行段二体闭合") == "通过",
             verdicts.get("滑行段二体闭合") != "超差"),
            ("能量闭合", 1.0,
             verdicts.get("能量闭合(滑行段能量漂移)") == "通过"
             and verdicts.get("能量闭合(主动段推力做功上界)") == "通过",
             verdicts.get("能量闭合(滑行段能量漂移)") != "超差"
             and verdicts.get("能量闭合(主动段推力做功上界)") != "超差"),
            ("质量链路与事件收支", 2.0, self.mass_budget["residual"] <= 0.05
             and self.event_matched[0] == self.event_matched[1]
             and verdicts.get("质量链路连续性") == "通过",
             self.mass_budget["residual"] <= 0.5
             and self.event_matched[0] >= self.event_matched[1] - 1),
        ]
        model_auto = 0.0
        for name, full, ok, marginal in model_items:
            score = full if ok else (full / 2 if marginal else 0.0)
            model_auto += score
            rows.append(["模型正确性(自动)", name, f"{full:.1f}", f"{score:.2f}",
                         "通过" if ok else ("边缘" if marginal else "超差")])
        self.scores["模型正确性-自动"] = model_auto
        # 约束满足
        term_score = 0.0
        for name, full in TERMINAL_ITEMS:
            info = self.terminal_values.get(name)
            if info is None:
                rows.append(["约束满足", name, f"{full:.1f}", "0.00", "缺数据"])
                continue
            occ = info["occupancy"]
            if info["dev"] is not None and abs(info["dev"]) > info["limit"]:
                score = 0.0
                note = "越界(判无效)"
            elif occ <= 10:
                score, note = full, "高精度(占用≤10%)"
            elif occ <= 50:
                score, note = full * 0.9333, "精度良(占用10~50%)"
            else:
                score, note = full * 0.8, "满足但裕度小(占用50~100%)"
            term_score += score
            rows.append(["约束满足", f"入轨精度·{name}", f"{full:.1f}", f"{score:.2f}", note])
        process_score = 0.0
        for name, full in PROCESS_ITEMS[:-1]:
            info = self.process_values.get(name)
            if info is None:
                rows.append(["约束满足", name, f"{full:.1f}", "0.00", "缺数据"])
                continue
            v = info["violation_pct"]
            # 方案 V1.1:≤0.2% 数值容差视同满足
            if v <= VIOLATION_TOLERANCE:
                score, note = full, ("满足" if v <= 1e-9 else f"容差内({v:.3f}%)")
            elif v <= VIOLATION_VALID:
                score, note = full * 0.5, f"越界 {v:.3f}%"
            elif v <= VIOLATION_DEFECT:
                score, note = full * 0.2, f"越界 {v:.3f}%"
            else:
                score, note = 0.0, f"越界 {v:.3f}%"
            process_score += score
            rows.append(["约束满足", f"过程约束·{name}", f"{full:.1f}", f"{score:.2f}", note])
        # P/DM 列自洽(方案 V1.1 表 4-4:质量收支与事件匹配归表 4-1,此处只核 P/DM 列)
        pdm_ok = (self.selfcheck_over.get("P[kN]", 0) <= 0.02 * max(self.traj_rows, 1)
                  and self.selfcheck_over.get("DM[kg/s]", 0) <= 0.02 * max(self.traj_rows, 1))
        qp_score = 1.0 if pdm_ok else 0.5
        process_score += qp_score
        rows.append(["约束满足", "过程约束·P/DM 列自洽", "1.0", f"{qp_score:.2f}",
                     "程序表节流×官方推力模型可还原 P/DM 列" if pdm_ok else "P/DM 列存在系统性偏差"])
        # 合规
        comp_score = 0.0
        self.compliance_violated = False   # 方案 V1.1 表 3-1:任一合规超差 → 带缺陷提交
        comp_map = {r[0]: r for r in self.compliance}
        thr_row = comp_map.get("节流范围")
        if thr_row:
            thr_ok = thr_row[-1] == "一致"
            comp_score += 0.5 if thr_ok else 0.0
            self.compliance_violated |= not thr_ok
            rows.append(["约束满足", "合规·节流范围", "0.5", f"{0.5 if thr_ok else 0.0:.2f}", thr_row[1]])
        # 节点数:以队方申报为准,检测为佐证(方案表 4-5);无申报时才用检测值
        node_row = comp_map.get("程序角节点数(申报)") or comp_map.get("程序角节点数(检测)")
        if node_row:
            ok = node_row[-1] == "未超限"
            declared = getattr(self, "node_info", {}).get("declared")
            comp_score += 0.5 if ok else 0.0
            self.compliance_violated |= not ok
            if declared is not None:
                basis = f"申报 {declared}(来源 {self.nodes_declared_from})"
            else:
                basis = f"未找到申报,按检测 {node_row[1]}"
            rows.append(["约束满足", "合规·程序角节点数", "0.5", f"{0.5 if ok else 0.0:.2f}", basis])
        comp_scores = {"一级关机至分离": ("合规·关机-分离时序", 0.25),
                       "分离至二级一次点火": ("合规·分离-点火时序", 0.25),
                       "抛罩高度": ("合规·抛罩高度", 0.5)}
        for key, (label, full) in comp_scores.items():
            row = comp_map.get(key)
            if not row:
                rows.append(["约束满足", label, f"{full:.2f}", "0.00", "缺数据"])
                self.compliance_violated = True
                continue
            score = full if row[-1] == "一致" else (full / 2 if row[-1] == "提示" else 0.0)
            comp_score += score
            if row[-1] not in ("一致", "提示"):
                self.compliance_violated = True
            rows.append(["约束满足", label, f"{full:.2f}", f"{score:.2f}", f"{row[1]} {row[2]}"])
        constraint_total = term_score + process_score + comp_score
        self.scores["约束满足"] = constraint_total
        self.score_rows = rows
        self.scores["模型正确性-自动小计"] = model_auto

    def classify_validity(self):
        if self.insertion.get("判定") != "成功":
            self.validity = "未入轨(无效)"
            return
        if "超差" in getattr(self, "physics_verdicts", {}).values():
            self.validity = "数据可信性存疑(待复跑核验)"
            return
        v = self.max_violation
        # 方案 V1.1:有效/带缺陷按 2%/10% 分档(0.2% 容差只影响表 4-4 计分,不改变有效性分类);
        # 合规任一项超差 → 带缺陷提交(载荷 ×0.8)
        if v <= VIOLATION_VALID and not getattr(self, "compliance_violated", False):
            self.validity = "有效提交"
        elif v <= VIOLATION_DEFECT:
            self.validity = "带缺陷提交"
            if getattr(self, "compliance_violated", False) and v <= VIOLATION_VALID:
                self.suspects.append("合规项超差(节流/节点/固定时序/抛罩),按方案 V1.1 判带缺陷提交,载荷分 ×0.8")
        else:
            self.validity = "过程越界超10%(不参与载荷评分)"

    # ---------------- 汇总输出 ----------------
    def summary_dict(self):
        return {
            "队名": self.name,
            "目录": str(self.dir),
            "入轨判定": self.insertion.get("判定", ""),
            "入轨理由": self.insertion.get("理由", ""),
            "有效性": self.validity,
            "载荷kg": round(self.payload, 3) if self.payload is not None else None,
            "相对基准增益kg": round(self.gain, 3) if self.gain is not None else None,
            "终端时刻s": self.insertion.get("terminal_time_s"),
            "轨迹行数": getattr(self, "traj_rows", None),
            "最大采样间隔s": getattr(self, "max_gap", None),
            "事件匹配": f"{getattr(self, 'event_matched', (0, 0))[0]}/{getattr(self, 'event_matched', (0, 0))[1]}",
            "质量收支残差kg": round(self.mass_budget["residual"], 3) if hasattr(self, "mass_budget") else None,
            "剩余推进剂m_rem_kg": round(getattr(self, "m_rem", 0.0), 3),
            "最大过程越界%": round(self.max_violation, 4),
            "约束裕度总和pct": round(getattr(self, "margin_sum_pct", 0.0), 2),
            "程序角节点数(检测)": getattr(self, "node_info", {}).get("total"),
            "提交指纹": self.submission_fingerprint(),
            "疑点": self.suspects,
            "问题": self.issues,
            "交付物": self.deliverables,
        }

    def submission_fingerprint(self):
        """四张数据表的合并 SHA-256 前 16 位(人工分与提交版本绑定用,方案 V1.1 6.2)。"""
        digest = hashlib.sha256()
        for kind in ("traj", "orbit", "events", "program"):
            entry = self.tables.get(kind)
            if not entry:
                continue
            path = entry[0]
            try:
                digest.update(path.read_bytes())
            except OSError:
                continue
        return digest.hexdigest()[:16] if self.tables else ""

    def run(self, out_dir: Path):
        try:
            self.load()
            if self.fatal:
                self.issues.append(self.fatal)
                return
            self.check_format()
            self.declared_nodes = self.detect_declared_nodes()
            self.build_phases()
            self.check_orbit()
            self.check_constraints()
            self.check_self_consistency()
            self.check_physics()
            self.check_events()
            self.check_smoothness()
            self.score_auto()
            self.classify_validity()
        except Exception as exc:  # noqa: BLE001 —— 单队异常不应中断整体
            import traceback
            self.fatal = f"评测中断:{exc}"
            self.issues.append(traceback.format_exc(limit=3))
            return
        self.write_outputs(out_dir)

    def write_outputs(self, out_dir: Path):
        team_dir = out_dir / self.name
        team_dir.mkdir(parents=True, exist_ok=True)
        save_rows(team_dir / "约束复核.csv",
                  ["指标", "观测值", "单位", "绝对上限", "剩余裕度", "时刻[s]", "判定", "统计口径", "限值占用率[%]"],
                  self.constraints)
        save_rows(team_dir / "终端轨道交叉核对.csv",
                  ["指标", "单位", "末行状态复算值", "根数表值", "差值(复算减表值)", "备注"], self.cross)
        save_rows(team_dir / "自洽性检查.csv",
                  ["数据列", "复算口径", "样本数", "最大绝对偏差", "最大相对偏差", "超差样本数", "判定"], self.selfcheck)
        save_rows(team_dir / "物理一致性检查.csv",
                  ["检验项", "样本数", "P95/比例", "最差值", "判定", "口径说明"], self.physics)
        save_rows(team_dir / "事件质量核对.csv",
                  ["事件", "时刻[s]", "同刻轨迹行数", "事件质量[kg]", "抛离质量[kg]", "轨迹对照", "状态列对照"], self.event_check)
        save_rows(team_dir / "合规检查.csv",
                  ["项目", "观测值", "单位", "约定", "判定"], self.compliance)
        save_rows(team_dir / "弹道姿态平滑性.csv",
                  ["指标", "数值", "单位", "参考口径"], self.smooth)
        save_rows(team_dir / "评分明细.csv",
                  ["维度", "子项", "满分", "得分", "依据"], self.score_rows)
        save_rows(team_dir / "提交文件指纹.csv", ["文件", "SHA256"], self.file_hashes)
        _write_locked(team_dir / "队摘要.json",
                      lambda target: target.write_text(
                          json.dumps(self.summary_dict(), ensure_ascii=False, indent=2), encoding="utf-8"))


# ----------------------------------------------------------------------------
# 载荷归一化与汇总
# ----------------------------------------------------------------------------
def _payload_provisional(e, factor):
    """平时暂记分(程序展示口径):得分 = 16 + 24×增益%/锚点%,线性不封顶。

    锚定官方基准,只看本队增益、与本地归一化池无关——同一队在任何评委机器上
    分数一致,便于独立预评横向比较。增益 ≤0 的有效提交保底 16;带缺陷 ×0.8;
    每队加「暂记」疑点注明口径,正式分以截止后 --merge 合并的 5.2 全量归一化为准。
    """
    gain_pct = (e.gain / e.baseline_payload * 100) if (e.gain is not None and e.baseline_payload) else 0.0
    base = 16.0 if gain_pct <= 0 else 16.0 + 24.0 * gain_pct / PAYLOAD_ANCHOR_GAIN_PCT
    score = round(base * factor, 3)
    e.suspects.insert(
        0, f"载荷分暂记(绝对规则):增益 {gain_pct:+.2f}% → {score:.2f} 分"
           f"(锚点 +{PAYLOAD_ANCHOR_GAIN_PCT:g}% = 40 分,线性不封顶);"
           f"正式分以截止后整合人工评分(--merge)的 5.2 全量归一化为准")
    return score


def payload_scores(evals, final=False):
    """载荷能力计分。final=True(--merge 最终统计)按赛题说明 5.2 归一化出正式分;
    final=False(平时运行)按锚定官方基准的绝对规则暂记(见 _payload_provisional)。

    归一化池仅由「有效提交」(入轨成功且过程越界均 ≤2%)构成:
      ≥3 队:得分 = 16 + 24×(m − m_min)/(m_best − m_min);
      恰 2 队:得分分别为 40 与 26;
      恰 1 队:该队 40 分;
      0 队:全部暂记 0 分,由评审组按终端偏差接近程度统一裁定 0~16 分。
    带缺陷提交(过程越界 2%~10%):按归一化池计算基准分后乘 0.8;
    过程越界 >10%、未入轨或数据可信性存疑的:0 分(两种模式下均不变)。
    """
    for e in evals:
        e.scores["载荷能力"] = 0.0
    valid = [e for e in evals if e.validity == "有效提交"]
    defective = [e for e in evals if e.validity == "带缺陷提交"]
    if not valid and not defective:
        for e in evals:
            e.suspects.append("无有效提交:载荷维度 0~16 分由评审组按终端偏差接近程度统一裁定(赛题说明 5.2)")
        return
    if not valid:
        for e in defective:
            e.suspects.append("无有效提交(仅有带缺陷提交):载荷维度由评审组统一裁定,程序暂记 0 分")
        return
    if not final:
        # 平时暂记:绝对规则,与本地归一化池无关,跨评委可比;疑点注明口径
        for e in valid:
            e.scores["载荷能力"] = _payload_provisional(e, 1.0)
        for e in defective:
            e.scores["载荷能力"] = _payload_provisional(e, 0.8)
        return
    payloads = [e.payload for e in valid]
    m_min, m_best = min(payloads), max(payloads)
    if len(valid) == 1:
        valid[0].scores["载荷能力"] = 40.0
    elif len(valid) == 2:
        first, second = sorted(valid, key=lambda e: -e.payload)
        first.scores["载荷能力"] = 40.0
        second.scores["载荷能力"] = 26.0 if second.payload < first.payload else 40.0
    elif m_best - m_min <= 1e-9:
        # 全体有效提交载荷相同:归一化公式分母为 0,按并列最高各计 40 分(同分并列,名次由同分裁决规则处理)
        for e in valid:
            e.scores["载荷能力"] = 40.0
            e.suspects.append("全部有效提交载荷相同,载荷维度按并列最高各计 40 分(赛题说明 5.2 归一化式分母为 0)")
    else:
        for e in valid:
            e.scores["载荷能力"] = round(16.0 + 24.0 * (e.payload - m_min) / (m_best - m_min), 3)
    for e in defective:
        if m_best > m_min:
            base = 16.0 + 24.0 * (e.payload - m_min) / (m_best - m_min)
        else:
            base = 16.0 if e.payload <= m_min else 40.0
        # 方案表 4-6:基准分保底 16、最高 40,再乘 0.8
        base = min(max(base, 16.0), 40.0)
        e.scores["载荷能力"] = round(base * 0.8, 3)


def build_summary(evals, human_scores=None, ranks=None, ordered=None):
    fields = ["名次", "队名", "入轨判定", "有效性", "载荷[kg]", "相对基准增益[kg]", "增益%",
              "约束裕度总和[%]", "模型正确性-自动(9)", "模型正确性-人工(6)", "约束满足(20)", "载荷能力(40)",
              "方法创新性(15)", "报告与代码质量(10)", "自动分合计", "人工分合计", "总分", "疑点"]
    rows = []
    for e in (ordered or evals):
        auto = e.scores.get("模型正确性-自动小计", 0.0) + e.scores.get("约束满足", 0.0) + e.scores.get("载荷能力", 0.0)
        human = None
        if human_scores and e.name in human_scores:
            human = human_scores[e.name]
        gain_pct = (e.gain / e.baseline_payload * 100) if (e.gain is not None and e.baseline_payload) else None
        # 人工分可能分批填写:按维度取值,未评的维度为 0(总分仍待全部评完才生效)
        model_human = human.get("模型正确性", 0.0) if human else None
        innov = human.get("方法创新性", 0.0) if human else None
        report = human.get("报告与代码质量", 0.0) if human else None
        human_total = sum(x for x in (model_human, innov, report) if x is not None) if human else None
        total = auto + human_total if human_total is not None else None
        suspect_text = " | ".join(e.suspects[:2]) if e.suspects else ""
        rows.append([ranks.get(e.name, "") if ranks else "",
                     e.name, e.insertion.get("判定", ""), e.validity,
                     fmt(e.payload, 3), fmt(e.gain, 3), fmt(gain_pct, 2),
                     fmt(getattr(e, "margin_sum_pct", 0.0), 2),
                     fmt(e.scores.get("模型正确性-自动小计", 0.0), 2), fmt(model_human, 2),
                     fmt(e.scores.get("约束满足", 0.0), 2), fmt(e.scores.get("载荷能力", 0.0), 2),
                     fmt(innov, 2), fmt(report, 2), fmt(auto, 2), fmt(human_total, 2), fmt(total, 2),
                     suspect_text])
    return fields, rows


# ----------------------------------------------------------------------------
# 人工评分模板(Excel 工作簿,纯标准库生成):生成、跨运行保留、合并
# ----------------------------------------------------------------------------
XLS_MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
TEMPLATE_NAME = "人工评分模板.xlsx"
TEMPLATE_SHEET = "人工评分表"
TEMPLATE_HEADERS = ["队名", "维度", "子项", "满分", "评委打分", "评语", "程序证据(自动生成,仅供参考)"]


def xml_escape(text):
    return str(text).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def col_letters(index):
    """1-based 列号 → A, B, ... Z, AA..."""
    out = ""
    while index:
        index, rem = divmod(index - 1, 26)
        out = chr(65 + rem) + out
    return out


def _cell_text(ref, style, text):
    return f'<c r="{ref}" t="inlineStr" s="{style}"><is><t xml:space="preserve">{xml_escape(text)}</t></is></c>'


def _cell_number(ref, style, value):
    return f'<c r="{ref}" s="{style}"><v>{value}</v></c>'


def _cell_formula(ref, style, formula):
    return f'<c r="{ref}" s="{style}"><f>{xml_escape(formula)}</f></c>'


def _cell_empty(ref, style):
    return f'<c r="{ref}" s="{style}"/>'


def read_template_rows(path: Path):
    """读取人工评分模板(Excel 或 CSV)为 dict 行;合并单元格留空的队名向下填充。"""
    if not path.exists():
        return []
    rows = []
    if path.suffix.lower() == ".xlsx":
        for header, body in read_xlsx_tables(path):
            if header[:2] == ["队名", "维度"]:
                rows = [dict(zip(header, r)) for r in body]
                break
    else:
        parsed = read_csv_table(path)
        if parsed:
            header, body = parsed
            rows = [dict(zip(header, r)) for r in body]
    last_team = ""
    for row in rows:
        team = (row.get("队名") or "").strip()
        if team:
            last_team = team
        else:
            row["队名"] = last_team
    return rows


def collect_filled_scores(rows):
    """从模板行提取已填写的 (队名, 子项) → (打分, 评语)。"""
    filled = {}
    for row in rows:
        score = (row.get("评委打分") or "").strip()
        key = ((row.get("队名") or "").strip(), (row.get("子项") or "").strip())
        if score and key[1]:
            filled[key] = (score, (row.get("评语") or "").strip())
    return filled


def template_evidence(e):
    """人工评分模板的证据列(程序自动生成,仅供参考)。"""
    matches = getattr(e, "event_matched", (0, 0))
    reports = ",".join(e.deliverables.get("报告", [])) or "未发现"
    figs = ",".join(e.deliverables.get("图表包", [])) or "未发现"
    code = ",".join(e.deliverables.get("代码包", [])) or "未发现(注意:未交代码将影响可复现性得分)"
    return {
        "坐标系与方程完整正确": "物理层判定:" + ";".join(
            f"{k}={v}" for k, v in getattr(e, "physics_verdicts", {}).items()),
        "单位制一致": f"自洽性超差列数:{sum(1 for v in getattr(e, 'selfcheck_over', {}).values() if v > 0)}",
        "积分与事件定位精度": f"事件匹配:{matches[0]}/{matches[1]};最大采样间隔:{getattr(e, 'max_gap', '?')}s",
        "自洽性论述": "见 自洽性检查.csv 与 技术报告",
        "参数化与优化算法": f"程序角节点检测:{getattr(e, 'node_info', {}).get('total', '?')}个(以申报为准);载荷 {fmt(e.payload, 2)} kg",
        "控制与弹道品质(含平滑性)": ";".join(f"{r[0]} {r[1]}{r[2]}" for r in e.smooth),
        "损失分解": f"报告文件:{reports}",
        "敏感性分析": f"报告文件:{reports}",
        "拓展模块成果": f"报告文件:{reports}",
        "结构完整": f"报告:{reports}",
        "图表规范": f"图表包:{figs}",
        "可复现性": f"代码包:{code}",
    }


_XLS_STYLES = (
    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
    f'<styleSheet xmlns="{XLS_MAIN_NS}">'
    '<fonts count="4">'
    '<font><sz val="11"/><name val="等线"/></font>'
    '<font><b/><sz val="11"/><color rgb="FFFFFFFF"/><name val="等线"/></font>'
    '<font><sz val="9"/><color rgb="FF7F7F7F"/><name val="等线"/></font>'
    '<font><b/><sz val="11"/><color rgb="FF303030"/><name val="等线"/></font>'
    '</fonts>'
    '<fills count="7">'
    '<fill><patternFill patternType="none"/></fill>'
    '<fill><patternFill patternType="gray125"/></fill>'
    '<fill><patternFill patternType="solid"><fgColor rgb="FFD4875A"/><bgColor indexed="64"/></patternFill></fill>'
    '<fill><patternFill patternType="solid"><fgColor rgb="FFFFF3C6"/><bgColor indexed="64"/></patternFill></fill>'
    '<fill><patternFill patternType="solid"><fgColor rgb="FFF7F3EF"/><bgColor indexed="64"/></patternFill></fill>'
    '<fill><patternFill patternType="solid"><fgColor rgb="FFEFF3F7"/><bgColor indexed="64"/></patternFill></fill>'
    '<fill><patternFill patternType="solid"><fgColor rgb="FFDCE4EE"/><bgColor indexed="64"/></patternFill></fill>'
    '</fills>'
    '<borders count="3">'
    '<border><left/><right/><top/><bottom/><diagonal/></border>'
    '<border>'
    '<left style="thin"><color rgb="FFD8CCC4"/></left>'
    '<right style="thin"><color rgb="FFD8CCC4"/></right>'
    '<top style="thin"><color rgb="FFD8CCC4"/></top>'
    '<bottom style="thin"><color rgb="FFD8CCC4"/></bottom>'
    '<diagonal/>'
    '</border>'
    '<border>'
    '<left style="thin"><color rgb="FFD8CCC4"/></left>'
    '<right style="thin"><color rgb="FFD8CCC4"/></right>'
    '<top style="medium"><color rgb="FF8FA3BC"/></top>'
    '<bottom style="thin"><color rgb="FFD8CCC4"/></bottom>'
    '<diagonal/>'
    '</border>'
    '</borders>'
    '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
    '<cellXfs count="21">'
    '<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
    '<xf numFmtId="0" fontId="1" fillId="2" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1" applyAlignment="1"><alignment vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="2" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="3" borderId="1" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="3" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="3" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="4" borderId="0" xfId="0" applyFill="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="3" fillId="4" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="5" borderId="1" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="5" borderId="2" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="0" borderId="2" xfId="0" applyBorder="1" applyAlignment="1"><alignment vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="2" fillId="5" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="2" fillId="5" borderId="2" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="2" fillId="0" borderId="2" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment vertical="top" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="5" borderId="1" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="5" borderId="2" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="0" borderId="2" xfId="0" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    '<xf numFmtId="0" fontId="0" fillId="3" borderId="2" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>'
    '<xf numFmtId="0" fontId="3" fillId="6" borderId="2" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>'
    '</cellXfs>'
    '<cellStyles count="1"><cellStyle name="常规" xfId="0" builtinId="0"/></cellStyles>'
    '</styleSheet>'
)


def _template_sheet1(entries, spans):
    """「人工评分表」页:冻结首行首列,黄色打分格带范围校验,证据灰字换行,队名纵向合并。

    多队可读性:各队评分块隔队交替淡底色(斑马纹),队块首行上加中粗分隔线,
    队名格加深突出——队伍界限一眼可辨;黄色打分格在两种底色下均保持黄色。
    """
    widths = [20, 18, 32, 7, 12, 30, 70]
    cols = "".join(f'<col min="{i}" max="{i}" width="{w}" customWidth="1"/>'
                   for i, w in enumerate(widths, start=1))
    xml = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           f'<worksheet xmlns="{XLS_MAIN_NS}">',
           '<sheetPr><pageSetUpPr fitToPage="1"/></sheetPr>',
           f'<dimension ref="A1:G{len(entries) + 1}"/>',
           '<sheetViews><sheetView workbookViewId="0"><pane xSplit="1" ySplit="1" topLeftCell="B2" '
           'activePane="bottomRight" state="frozen"/></sheetView></sheetViews>',
           '<sheetFormatPr defaultRowHeight="18"/>',
           f'<cols>{cols}</cols>', '<sheetData>',
           '<row r="1" ht="30" customHeight="1">']
    for ci, head in enumerate(TEMPLATE_HEADERS, start=1):
        xml.append(_cell_text(f"{col_letters(ci)}1", 1, head))
    xml.append('</row>')
    span_start_rows = {s + 2: t + 2 for _team, s, t in spans}
    # 行号 → (队块序号, 是否队块首行):用于斑马纹底色与队间分隔线
    block_of, first_of = {}, {}
    for bi, (_team, s, t) in enumerate(spans):
        for j in range(s, t + 1):
            block_of[j] = bi
            first_of[j] = (j == s)
    for i, (team, dim, item, full, score, comment, evidence) in enumerate(entries):
        r = i + 2
        tinted = block_of.get(i, 0) % 2 == 1
        first = first_of.get(i, True)
        # 样式选择(_XLS_STYLES 10~20 号为斑马纹/分隔线变体;E 列黄色两种底色下不变)
        text_s = (11 if tinted else 12) if first else (10 if tinted else 2)
        evid_s = (14 if tinted else 15) if first else (13 if tinted else 3)
        num_s = (17 if tinted else 18) if first else (16 if tinted else 5)
        yellow_s = 19 if first else 4
        xml.append(f'<row r="{r}" ht="44" customHeight="1">')
        if r in span_start_rows:
            xml.append(_cell_text(f"A{r}", 20, team))  # 队名锚点:加深底色 + 上分隔线
        else:
            xml.append(_cell_empty(f"A{r}", 7))       # 合并区内部,不参与渲染
        xml.append(_cell_text(f"B{r}", text_s, dim))
        xml.append(_cell_text(f"C{r}", text_s, item))
        try:
            float(full)
            xml.append(_cell_number(f"D{r}", num_s, full))
        except (TypeError, ValueError):
            xml.append(_cell_text(f"D{r}", num_s, str(full)))
        if str(score).strip():
            try:
                float(score)
                xml.append(_cell_number(f"E{r}", yellow_s, score))
            except ValueError:
                xml.append(_cell_text(f"E{r}", yellow_s, score))
        else:
            xml.append(_cell_empty(f"E{r}", yellow_s))
        if comment:
            xml.append(_cell_text(f"F{r}", text_s, comment))
        else:
            xml.append(_cell_empty(f"F{r}", text_s))
        xml.append(_cell_text(f"G{r}", evid_s, evidence))
        xml.append('</row>')
    xml.append('</sheetData>')
    merges = [(s + 2, t + 2) for _team, s, t in spans if t > s]
    if merges:
        xml.append(f'<mergeCells count="{len(merges)}">')
        xml.extend(f'<mergeCell ref="A{s}:A{t}"/>' for s, t in merges)
        xml.append('</mergeCells>')
    xml.append(f'<dataValidations count="{len(entries)}">')
    for i in range(len(entries)):
        r = i + 2
        xml.append(f'<dataValidation type="decimal" allowBlank="1" showInputMessage="1" '
                   f'showErrorMessage="1" promptTitle="打分范围" prompt="0 至同行满分列数值" '
                   f'errorTitle="打分超范围" error="打分不能为负,且不得超过同行满分" sqref="E{r}">'
                   f'<formula1>0</formula1><formula2>D{r}</formula2></dataValidation>')
    xml.append('</dataValidations>')
    xml.append('<pageMargins left="0.3" right="0.3" top="0.5" bottom="0.5" header="0.2" footer="0.2"/>')
    xml.append('<pageSetup paperSize="9" orientation="landscape" fitToWidth="1" fitToHeight="0"/>')
    xml.append('</worksheet>')
    return "".join(xml)


def _template_sheet2(evals, team_rows=None):
    """「汇总预览」页:自动评分项为静态值,人工项由公式实时汇总(打开时自动重算)。

    人工分按各队在「人工评分表」中的固定行区间直接 SUM——队名纵向合并后仅首行
    有值,按队名+维度做 SUMIFS 匹配会漏计非首行,导致填分后预览不动;
    team_rows: {队名: 该队评分块首行行号},由 write_template 按 entries 顺序传入。
    """
    headers = ["队名", "入轨判定", "有效性", "载荷[kg]", "模型-自动(9)", "约束满足(20)", "载荷能力(40)",
               "模型-人工(6)", "方法创新性(15)", "报告与代码(10)", "人工合计", "总分", "提交指纹(前16位)"]
    widths = [20, 10, 16, 11, 13, 14, 14, 13, 15, 16, 10, 9, 20]
    cols = "".join(f'<col min="{i}" max="{i}" width="{w}" customWidth="1"/>'
                   for i, w in enumerate(widths, start=1))
    last = max(len(evals) + 2, 3)
    xml = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           f'<worksheet xmlns="{XLS_MAIN_NS}">',
           '<sheetPr><pageSetUpPr fitToPage="1"/></sheetPr>',
           f'<dimension ref="A1:M{last}"/>',
           '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" '
           'activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>',
           '<sheetFormatPr defaultRowHeight="20"/>',
           f'<cols>{cols}</cols>', '<sheetData>',
           '<row r="1" ht="30" customHeight="1">']
    for ci, head in enumerate(headers, start=1):
        xml.append(_cell_text(f"{col_letters(ci)}1", 1, head))
    xml.append('</row>')
    for i, e in enumerate(evals):
        r = i + 2
        xml.append(f'<row r="{r}">')
        xml.append(_cell_text(f"A{r}", 2, e.name))
        xml.append(_cell_text(f"B{r}", 5, e.insertion.get("判定", "-")))
        xml.append(_cell_text(f"C{r}", 5, e.validity or "-"))
        xml.append(_cell_text(f"D{r}", 5, f"{e.payload:.3f}" if e.payload is not None else "-"))
        xml.append(_cell_number(f"E{r}", 5, fmt(e.scores.get("模型正确性-自动小计", 0.0), 2)))
        xml.append(_cell_number(f"F{r}", 5, fmt(e.scores.get("约束满足", 0.0), 2)))
        xml.append(_cell_number(f"G{r}", 5, fmt(e.scores.get("载荷能力", 0.0), 2)))
        start = (team_rows or {}).get(e.name, 2 + i * len(HUMAN_ITEMS))
        h_lo, h_hi = DIM_ITEM_OFFSETS["模型正确性"]
        i_lo, i_hi = DIM_ITEM_OFFSETS["方法创新性"]
        j_lo, j_hi = DIM_ITEM_OFFSETS["报告与代码质量"]
        xml.append(_cell_formula(f"H{r}", 5,
            f"SUM('人工评分表'!E{start + h_lo}:E{start + h_hi})"))
        xml.append(_cell_formula(f"I{r}", 5,
            f"SUM('人工评分表'!E{start + i_lo}:E{start + i_hi})"))
        xml.append(_cell_formula(f"J{r}", 5,
            f"SUM('人工评分表'!E{start + j_lo}:E{start + j_hi})"))
        xml.append(_cell_formula(f"K{r}", 7, f"SUM(H{r}:J{r})"))
        xml.append(_cell_formula(f"L{r}", 7, f"E{r}+F{r}+G{r}+K{r}"))
        xml.append(_cell_text(f"M{r}", 5, e.submission_fingerprint() or "-"))
        xml.append('</row>')
    note_r = len(evals) + 2
    xml.append(f'<row r="{note_r}" ht="34" customHeight="1">')
    xml.append(_cell_text(f"A{note_r}", 8,
        "注:模型-人工/方法创新性/报告与代码/人工合计/总分由公式实时汇总(打开时自动计算);"
        f"载荷能力为暂记分:按锚定官方基准的绝对规则计算(基准 16 分、增益 +{PAYLOAD_ANCHOR_GAIN_PCT:g}% = 40 分,线性不封顶、可超 40),"
        "与本地有几支队伍无关,多位评委独立评同一队结果一致;"
        "正式分以 --merge 合并时的 5.2 全量归一化(封顶 40)为准;"
        "「提交指纹」为四张数据表的合并 SHA-256 前 16 位,队伍重新提交后指纹变化,该队人工分须复核;"
        "最终总分以 --merge 合并后生成的 评分汇总.xlsx 为准。"))
    xml.append('</row>')
    xml.append('</sheetData>')
    xml.append(f'<mergeCells count="1"><mergeCell ref="A{note_r}:M{note_r}"/></mergeCells>')
    xml.append('<pageMargins left="0.3" right="0.3" top="0.5" bottom="0.5" header="0.2" footer="0.2"/>')
    xml.append('<pageSetup paperSize="9" orientation="landscape" fitToWidth="1" fitToHeight="0"/>')
    xml.append('</worksheet>')
    return "".join(xml)


def _template_sheet3():
    """「填写说明」页。"""
    lines = [
        (6, 26, "人工评分模板使用说明"),
        (8, 30, "1. 仅在「人工评分表」页的黄色「评委打分」列填写分数,可在「评语」列填写依据;其余列由程序自动生成,请勿修改。"),
        (8, 30, "2. 每项打分不得超过同行「满分」;输入时提示范围,超范围会被拒绝;空白表示尚未评分。"),
        (8, 30, "3. 多评委分工评分:每位评委把本文件另存为「人工评分模板_姓名.xlsx」(同目录即可),只填自己负责的队伍;各副本互不影响。"),
        (8, 30, "4. 支持各队分批提交、先后评审:每次重新运行评测,程序自动保留已填写的打分与评语,仅为新增队伍追加空白行;单队试评(--teams)时其余队伍的评分行原样保留。"),
        (8, 30, "5. 「汇总预览」页由公式实时汇总人工分与总分,便于评阅过程中随时查看进度。"),
        (8, 30, f"6. 载荷能力为暂记分:平时按锚定官方基准的绝对规则计算(基准 16 分、增益 +{PAYLOAD_ANCHOR_GAIN_PCT:g}% = 40 分,线性不封顶、可超 40),"
                "与本地有几支队伍无关,多位评委独立评同一队结果一致;"
                "正式分以截止后 --merge 合并时按 5.2 全量归一化(封顶 40)为准。"),
        (8, 30, "7. 提交截止后集中合并:运行 evaluate.py --merge <各评委文件或其所在目录>(可一次列多份),程序把所有表格整合成一张大表写回本文件,自动归一化并按总分生成名次与「评委打分来源」页。"),
        (8, 30, "8. 合并优先级(方案 V1.1 6.2):评委副本中已填的项覆盖主模板旧值,评委的修正能够生效;多份副本对同一项给出不同分值时只标注不合并——保留先出现副本的值并标「待裁决」,由组委会人工裁决后重跑。"),
        (8, 30, "9. 每队应填满 12 项;存在缺项的队伍在合并汇总中标注「人工分不完整」,不生成最终名次,待补填后重跑。"),
        (8, 30, "10. 「汇总预览」页的「提交指纹」为四张数据表的合并 SHA-256 前 16 位;队伍重新提交后指纹变化,该队人工分须复核后再沿用。"),
        (8, 30, "11. 「程序证据」列仅供参考;「数据可信性存疑」的提交按评分方案第 6.3 条由组委会复跑核验后再定。"),
    ]
    xml = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           f'<worksheet xmlns="{XLS_MAIN_NS}">',
           f'<dimension ref="A1:A{len(lines)}"/>',
           '<sheetViews><sheetView workbookViewId="0"/></sheetViews>',
           '<sheetFormatPr defaultRowHeight="20"/>',
           '<cols><col min="1" max="1" width="100" customWidth="1"/></cols>',
           '<sheetData>']
    for i, (style, ht, text) in enumerate(lines, start=1):
        xml.append(f'<row r="{i}" ht="{ht}" customHeight="1">')
        xml.append(_cell_text(f"A{i}", style, text))
        xml.append('</row>')
    xml.append('</sheetData>')
    xml.append('<pageMargins left="0.7" right="0.7" top="0.75" bottom="0.75" header="0.3" footer="0.3"/>')
    xml.append('</worksheet>')
    return "".join(xml)


def _package_xlsx(path: Path, sheets):
    """把 [(工作表名, worksheet XML)] 打包为 xlsx 文件;被占用时自动改写备用名。"""
    overrides = "".join(
        f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        for i in range(1, len(sheets) + 1))
    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        + overrides +
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
        '</Types>')
    root_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
        '</Relationships>')
    sheet_tags = "".join(
        f'<sheet name="{xml_escape(name)}" sheetId="{i}" r:id="rId{i}"/>'
        for i, (name, _xml) in enumerate(sheets, start=1))
    workbook = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<workbook xmlns="{XLS_MAIN_NS}" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        f'<sheets>{sheet_tags}</sheets>'
        '<calcPr calcId="171027" fullCalcOnLoad="1"/>'
        '</workbook>')
    rels = "".join(
        f'<Relationship Id="rId{i}" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
        f'Target="worksheets/sheet{i}.xml"/>'
        for i in range(1, len(sheets) + 1))
    rels += (f'<Relationship Id="rId{len(sheets) + 1}" '
             'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
             'Target="styles.xml"/>')
    wb_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + rels + '</Relationships>')

    def _write(target):
        with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("[Content_Types].xml", content_types)
            zf.writestr("_rels/.rels", root_rels)
            zf.writestr("xl/workbook.xml", workbook)
            zf.writestr("xl/_rels/workbook.xml.rels", wb_rels)
            zf.writestr("xl/styles.xml", _XLS_STYLES)
            for i, (_name, sheet_xml) in enumerate(sheets, start=1):
                zf.writestr(f"xl/worksheets/sheet{i}.xml", sheet_xml)

    _write_locked(path, _write)


# 评分汇总 Excel 版表头(带换行)与列宽;顺序与 build_summary 的 fields 一致
SUMMARY_XLSX_LAYOUT = [
    ("名次", 6, "num"),
    ("队名", 20, "bold"),
    ("入轨判定", 10, "center"),
    ("有效性", 14, "center"),
    ("载荷[kg]", 10, "num"),
    ("相对基准\n增益[kg]", 10, "num"),
    ("增益%", 8, "num"),
    ("约束裕度\n总和[%]", 10, "num"),
    ("模型正确性\n自动(9分)", 11, "num"),
    ("模型正确性\n人工(6分)", 11, "num"),
    ("约束满足\n(20分)", 10, "num"),
    ("载荷能力\n(40分)", 10, "num"),
    ("方法创新性\n(15分)", 11, "num"),
    ("报告与代码\n质量(10分)", 11, "num"),
    ("自动分\n合计", 9, "num"),
    ("人工分\n合计", 9, "num"),
    ("总分", 8, "num-bold"),
    ("疑点", 55, "note"),
]
_SUMMARY_STYLE = {"bold": 7, "center": 5, "num": 5, "num-bold": 9, "note": 3}


def _source_sheet(source_records):
    """「评委打分来源」页(合并模式):逐项标注打分来自哪份评委文件;重复评分行带备注。"""
    headers = ["队名", "维度", "子项", "满分", "来源文件", "打分", "备注"]
    widths = [20, 18, 32, 7, 30, 10, 60]
    ncols = len(headers)
    last_row = max(len(source_records) + 2, 2)
    cols = "".join(f'<col min="{i}" max="{i}" width="{w}" customWidth="1"/>'
                   for i, w in enumerate(widths, start=1))
    xml = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           f'<worksheet xmlns="{XLS_MAIN_NS}">',
           '<sheetPr><pageSetUpPr fitToPage="1"/></sheetPr>',
           f'<dimension ref="A1:{col_letters(ncols)}{last_row}"/>',
           '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" '
           'activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>',
           '<sheetFormatPr defaultRowHeight="20"/>',
           f'<cols>{cols}</cols>', '<sheetData>',
           '<row r="1" ht="30" customHeight="1">']
    for ci, head in enumerate(headers, start=1):
        xml.append(_cell_text(f"{col_letters(ci)}1", 1, head))
    xml.append('</row>')
    for ri, rec in enumerate(source_records, start=2):
        xml.append(f'<row r="{ri}">')
        for ci, value in enumerate(rec, start=1):
            ref = f"{col_letters(ci)}{ri}"
            style = 3 if ci == 7 else 2
            text = "" if value is None else str(value)
            if text:
                xml.append(_cell_text(ref, style, text))
            else:
                xml.append(_cell_empty(ref, style))
        xml.append('</row>')
    note_r = len(source_records) + 2
    xml.append(f'<row r="{note_r}" ht="34" customHeight="1">')
    xml.append(_cell_text(f"A{note_r}", 8,
        "注:本页逐项标注打分来源(文件名);来源为「主模板(此前已填)」的项是此前整合或保留的结果。"
        "「副本覆盖主模板」表示评委在副本中的修正已生效;「副本间冲突(待裁决)」表示不同评委对同一项"
        "给出了不同分值,主表保留先出现的副本值,请组委会人工裁决后重跑。"))
    xml.append('</row>')
    xml.append('</sheetData>')
    xml.append(f'<mergeCells count="1"><mergeCell ref="A{note_r}:G{note_r}"/></mergeCells>')
    xml.append('<pageMargins left="0.3" right="0.3" top="0.5" bottom="0.5" header="0.2" footer="0.2"/>')
    xml.append('<pageSetup paperSize="9" orientation="landscape" fitToWidth="1" fitToHeight="0"/>')
    xml.append('</worksheet>')
    return "".join(xml)


def write_summary_xlsx(fields, rows, path: Path, source_records=None):
    """生成评分汇总 Excel(唯一正式汇总):表头多行显示、加宽列、冻结首行、可筛选、横向适宽打印。

    source_records 非空时(合并模式)附「评委打分来源」页。
    """
    if len(fields) != len(SUMMARY_XLSX_LAYOUT):
        raise ValueError(f"汇总表列数 {len(fields)} 与排版布局 {len(SUMMARY_XLSX_LAYOUT)} 不一致")
    ncols = len(SUMMARY_XLSX_LAYOUT)
    last_row = max(len(rows) + 1, 2)
    cols = "".join(f'<col min="{i}" max="{i}" width="{w}" customWidth="1"/>'
                   for i, (_h, w, _k) in enumerate(SUMMARY_XLSX_LAYOUT, start=1))
    xml = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
           f'<worksheet xmlns="{XLS_MAIN_NS}">',
           '<sheetPr><pageSetUpPr fitToPage="1"/></sheetPr>',
           f'<dimension ref="A1:{col_letters(ncols)}{last_row}"/>',
           '<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" '
           'activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>',
           '<sheetFormatPr defaultRowHeight="20"/>',
           f'<cols>{cols}</cols>', '<sheetData>',
           '<row r="1" ht="40" customHeight="1">']
    for ci, (head, _w, _k) in enumerate(SUMMARY_XLSX_LAYOUT, start=1):
        xml.append(_cell_text(f"{col_letters(ci)}1", 1, head))
    xml.append('</row>')
    for ri, row in enumerate(rows, start=2):
        xml.append(f'<row r="{ri}">')
        for ci, (value, (_head, _w, kind)) in enumerate(zip(row, SUMMARY_XLSX_LAYOUT), start=1):
            ref = f"{col_letters(ci)}{ri}"
            style = _SUMMARY_STYLE[kind]
            text = "" if value is None else str(value)
            if kind in ("num", "num-bold") and text:
                try:
                    xml.append(_cell_number(ref, style, float(text)))
                    continue
                except ValueError:
                    pass
            if text:
                xml.append(_cell_text(ref, style, text))
            else:
                xml.append(_cell_empty(ref, style))
        xml.append('</row>')
    xml.append('</sheetData>')
    if rows:
        xml.append(f'<autoFilter ref="A1:{col_letters(ncols)}{last_row}"/>')
    xml.append('<pageMargins left="0.3" right="0.3" top="0.5" bottom="0.5" header="0.2" footer="0.2"/>')
    xml.append('<pageSetup paperSize="9" orientation="landscape" fitToWidth="1" fitToHeight="0"/>')
    xml.append('</worksheet>')
    sheets = [("评分汇总", "".join(xml))]
    if source_records:
        sheets.append(("评委打分来源", _source_sheet(source_records)))
    _package_xlsx(path, sheets)


def write_template(evals, path: Path, preserved=None, frozen_entries=None):
    """生成人工评分模板(Excel 工作簿)。

    preserved: {(队名, 子项): (打分, 评语)} —— 跨运行保留的已填内容;
    frozen_entries: 本轮未重新评测、沿用上次结果的队伍评分行(单队试评场景)。
    返回 (总行数, 已填行数)。
    """
    preserved = dict(preserved or {})
    entries = []
    for e in evals:
        evidence = template_evidence(e)
        for dim, item, full in HUMAN_ITEMS:
            score, comment = preserved.get((e.name, item), ("", ""))
            entries.append((e.name, dim, item, f"{full:g}", score, comment, evidence.get(item, "")))
    for team, dim, item, full, score, comment, evidence in (frozen_entries or []):
        key = ((team or "").strip(), str(item).strip())
        if key in preserved:
            score, comment = preserved[key]
        entries.append((team, dim, item, full, score, comment, evidence))
    # 各队评分块首行(汇总预览按行区间直接求和用);冻结队伍追加在本轮队伍之后,不进预览
    team_rows = {}
    _row = 2
    for e in evals:
        team_rows[e.name] = _row
        _row += len(HUMAN_ITEMS)
    spans = []
    for i, ent in enumerate(entries):
        if spans and spans[-1][0] == ent[0]:
            spans[-1][2] = i
        else:
            spans.append([ent[0], i, i])
    _package_xlsx(path, [
        (TEMPLATE_SHEET, _template_sheet1(entries, spans)),
        ("汇总预览", _template_sheet2(evals, team_rows)),
        ("填写说明", _template_sheet3()),
    ])
    filled = sum(1 for ent in entries if str(ent[4]).strip())
    return len(entries), filled


def validate_and_sum(rows):
    """校验人工评分填写行(打分须为数字且 0≤打分≤满分),并按队/维度求和。"""
    scores = {}
    problems = []
    for row in rows:
        team = (row.get("队名") or "").strip()
        dim = (row.get("维度") or "").strip()
        item = (row.get("子项") or "").strip()
        raw = (row.get("评委打分") or "").strip()
        if not team or not raw:
            continue
        try:
            full = float((row.get("满分") or "").strip())
        except ValueError:
            full = None
        try:
            value = float(raw)
        except ValueError:
            problems.append(f"{team}/{dim}/{item}:打分「{raw}」不是数字")
            continue
        if full is not None and (value < 0 or value > full + 1e-9):
            problems.append(f"{team}/{dim}/{item}:打分 {value} 超出满分 {full:g}")
            continue
        scores.setdefault(team, {}).setdefault(dim, 0.0)
        scores[team][dim] += value
    return scores, problems


def read_human_scores(path: Path):
    """读取评委填写的人工评分模板(Excel 或 CSV);逐项校验后按维度汇总。"""
    return validate_and_sum(read_template_rows(path))


def _is_template_file(path: Path):
    """判断文件是否为人工评分模板(表头前两列为「队名/维度」)。"""
    try:
        if path.suffix.lower() == ".csv":
            parsed = read_csv_table(path)
            tables = [parsed] if parsed else []
        else:
            tables = read_xlsx_tables(path)
        return any(header[:2] == ["队名", "维度"] for header, _rows in tables)
    except Exception:  # noqa: BLE001 —— 无法解析的文件按非模板处理
        return False


def discover_merge_files(paths):
    """展开 --merge 参数为模板文件列表;目录 → 扫描其中的模板文件(按文件名排序)。"""
    files = []
    for p in paths:
        if p.is_dir():
            files.extend(f for f in sorted(p.iterdir())
                         if f.is_file() and f.suffix.lower() in (".xlsx", ".csv")
                         and _is_template_file(f))
        elif p.is_file() and p.suffix.lower() in (".xlsx", ".csv") and _is_template_file(p):
            files.append(p)
    return files


def consolidate_scores(files, base_rows):
    """整合各评委模板成一张大表(方案 V1.1 6.2)。

    两阶段合并,保证「副本覆盖主模板、副本间冲突只标注」在反复合并时仍然成立:
      ① 先收集全部评委副本的填写值(按来源分组);
      ② 逐项裁决:副本只有一个值(或多份同值)→ 采用副本值(覆盖主模板旧值);
         副本之间出现不同值 → 保留先出现副本的值,记冲突并标「待裁决」;
         所有副本都未填该项 → 沿用主模板基底值。
    这样主模板写回后再合并,不会再把上一轮的副本值当成「主模板旧值」而覆盖新一轮的冲突。

    返回 (consolidated_rows, source_records, dup_records, problems):
      consolidated_rows: 合并后的填写行(每项一次),dict 列表,供校验与写回主模板;
      source_records: 评分来源明细 [队名, 维度, 子项, 满分, 来源文件, 打分, 备注];
      dup_records: 冲突记录 (队名, 子项, 采用值, 采用来源, 冲突值, 冲突来源);
      problems: 校验问题(非数字/超满分,带来源前缀)。
    """
    base_values = {}     # (队名, 子项) -> (行 dict, 来源)
    copy_values = {}     # (队名, 子项) -> [(行 dict, 来源), ...]  按文件处理顺序
    source_records = []
    dup_records = []
    problems = []

    def collect(rows, source, target):
        for row in rows:
            team = (row.get("队名") or "").strip()
            item = (row.get("子项") or "").strip()
            raw = (row.get("评委打分") or "").strip()
            if not team or not item or not raw:
                continue
            dim = (row.get("维度") or "").strip()
            full = (row.get("满分") or "").strip()
            comment = (row.get("评语") or "").strip()
            try:
                value = float(raw)
            except ValueError:
                problems.append(f"[{source}] {team}/{item}:打分「{raw}」不是数字")
                continue
            try:
                limit = float(full)
            except ValueError:
                limit = None
            if limit is not None and (value < 0 or value > limit + 1e-9):
                problems.append(f"[{source}] {team}/{item}:打分 {value} 超出满分 {limit:g}")
                continue
            entry = {"队名": team, "维度": dim, "子项": item,
                     "满分": full, "评委打分": raw, "评语": comment}
            key = (team, item)
            if target is base_values:
                base_values[key] = (entry, source)
            else:
                copy_values.setdefault(key, []).append((entry, source))

    collect(base_rows, "主模板(此前已填)", base_values)
    for f in files:
        collect(read_template_rows(f), f.name, copy_values)

    # 第二阶段:逐项裁决
    all_keys = list(base_values) + [k for k in copy_values if k not in base_values]
    consolidated = {}
    for key in all_keys:
        team, item = key
        entries = copy_values.get(key, [])
        if not entries:
            # 副本未填:沿用主模板基底
            entry, source = base_values[key]
            consolidated[key] = entry
            source_records.append([team, entry["维度"], item, entry["满分"], source,
                                   entry["评委打分"], "沿用主模板(本轮副本未填)"])
            continue
        first_entry, first_source = entries[0]
        first_value = float(first_entry["评委打分"])
        same = [e for e, _s in entries[1:] if abs(float(e["评委打分"]) - first_value) < 1e-9]
        conflict = [(e, s) for e, s in entries[1:] if abs(float(e["评委打分"]) - first_value) >= 1e-9]
        consolidated[key] = first_entry
        source_records.append([team, first_entry["维度"], item, first_entry["满分"],
                               first_source, first_entry["评委打分"], ""])
        if key in base_values:
            base_entry, base_source = base_values[key]
            if abs(float(base_entry["评委打分"]) - first_value) >= 1e-9:
                # 副本覆盖主模板:让评委的修正生效
                source_records[-1][6] = (f"副本覆盖主模板:原 {base_entry['评委打分']}"
                                         f"(来自 {base_source})")
        if conflict:
            remark = (f"副本间冲突(待裁决):保留 {first_entry['评委打分']}(来自 {first_source});"
                      f"另有 " + ";".join(f"{e['评委打分']}(来自 {s})" for e, s in conflict))
            source_records[-1][6] = remark
            for entry, src in conflict:
                source_records.append([team, entry["维度"], item, entry["满分"], src,
                                       entry["评委打分"], remark])
                dup_records.append((team, item, first_entry["评委打分"], first_source,
                                    entry["评委打分"], src))
        elif same:
            # 多份副本同值:静默去重,来源页只记首次出现
            pass

    consolidated_rows = list(consolidated.values())
    return consolidated_rows, source_records, dup_records, problems


def check_human_completeness(rows):
    """人工分完整性校验(方案 V1.1 6.2):每队应填满 12 项。

    返回 {队名: (已填项数, 应有项数)};仅统计模板中出现的队伍。
    """
    expected = {}
    filled = {}
    for row in rows:
        team = (row.get("队名") or "").strip()
        item = (row.get("子项") or "").strip()
        if not team or not item:
            continue
        expected.setdefault(team, set()).add(item)
        if (row.get("评委打分") or "").strip():
            filled.setdefault(team, set()).add(item)
    return {team: (len(filled.get(team, set())), len(items))
            for team, items in expected.items()}


def assign_ranks(evals, human_scores):
    """合并模式集中排名:按总分降序;同分按官方裁决顺序(方法创新性→约束裕度)分先后,
    其后仍并列者同名次(相对次序须按申报仿真运行时长人工终裁)。

    返回 (ordered_evals, ranks, tie_groups):tie_groups 为 [(名次, [队名...]), ...]。
    """
    def score_key(e):
        human = human_scores.get(e.name)
        if not human:
            return None
        auto = (e.scores.get("模型正确性-自动小计", 0.0) + e.scores.get("约束满足", 0.0)
                + e.scores.get("载荷能力", 0.0))
        innov = human.get("方法创新性", 0.0)
        total = auto + sum(human.values())
        return (total, innov, getattr(e, "margin_sum_pct", 0.0))

    scored, unscored = [], []
    for e in evals:
        key = score_key(e)
        (scored if key else unscored).append((key, e))
    scored.sort(key=lambda pair: (-pair[0][0], -pair[0][1], -pair[0][2]))
    ranks = {}
    groups = {}
    prev_key, prev_rank = None, 0
    for idx, (key, e) in enumerate(scored, start=1):
        composite = (key[0], key[1], key[2])
        if composite != prev_key:
            rank, prev_key = idx, composite
        else:
            rank = prev_rank
        prev_rank = rank
        ranks[e.name] = rank
        groups.setdefault(rank, []).append(e.name)
    ordered = [e for _k, e in scored] + [e for _k, e in unscored]
    tie_groups = [(rank, names) for rank, names in groups.items() if len(names) > 1]
    return ordered, ranks, tie_groups


def write_report(evals, out_dir: Path, run_info: dict, human_scores=None,
                 ranks=None, ordered=None, tie_groups=None, merge_note=""):
    lines = ["# 火箭弹道竞赛自动评测报告", ""]
    lines.append(f"- 生成时间:{run_info['time']}")
    lines.append(f"- 官方输入:{run_info['official']}")
    lines.append(f"- 官方基准载荷:{run_info['baseline']:.2f} kg")
    lines.append(f"- 官方输入指纹对账:{run_info['fingerprint']}")
    if merge_note:
        lines.append(f"- 人工评分合并:{merge_note}")
    lines.append("")
    lines.append("## 评分口径")
    lines.append("")
    lines.append("- 有效性:终端 4 项约束全满足且过程约束越界 ≤2% 为有效提交;越界 2%~10% 为带缺陷提交(载荷分 ×0.8);越界 >10% 不参与载荷评分。")
    lines.append("- 入轨判定:由终端 ECI 状态复算轨道根数,要求 e<1 且近地点高度 ≥86 km(气动截断高度)、终端 4 项全满足、根数表交叉核对一致。")
    lines.append("- 物理层:运动学(r'=v)、真空段推力闭合(|a−g|=T/m)、滑行段二体外推闭合、大气段合力平衡、质量链路;超差即标「数据可信性存疑」。")
    lines.append("- 触限(裕度恰为 0)按满足计,越界率 =max(0,观测−限值)/限值。")
    valid_count = sum(1 for e in evals if e.validity == "有效提交")
    if merge_note:
        lines.append(f"- 载荷归一化(最终统计):按赛题说明 5.2 基于全部 {valid_count} 支有效提交归一化,封顶 40 分。")
    else:
        lines.append(f"- 载荷分(暂记):按锚定官方基准的绝对规则计算(基准 16 分、增益 +{PAYLOAD_ANCHOR_GAIN_PCT:g}% = 40 分,"
                     f"线性不封顶),与本地队伍池无关,供多位评委独立预评横向比较;"
                     f"正式分以截止后整合人工评分(--merge)的 5.2 全量归一化(封顶 40)为准。本轮有效提交 {valid_count} 支。")
    lines.append("")
    for e in (ordered or evals):
        lines.append(f"## {e.name}")
        lines.append("")
        if e.fatal:
            lines.append(f"**评测失败**:{e.fatal}")
            lines.append("")
            continue
        lines.append(f"- 入轨判定:**{e.insertion.get('判定')}**({e.insertion.get('理由')})")
        lines.append(f"- 有效性分类:{e.validity};最大过程越界 {e.max_violation:.3f}%")
        lines.append(f"- 入轨载荷:**{e.payload:.2f} kg**(基准 {e.baseline_payload:.2f} kg,增益 {e.gain:+.2f} kg / {e.gain / e.baseline_payload * 100:+.2f}%)")
        if getattr(e, "m_rem", 0.0) > 0.5:
            lines.append(f"- 提前关机:按数据复算剩余二级推进剂 {e.m_rem:.2f} kg,已从载荷中扣除,请与报告申报值核对")
        lines.append(f"- 终端精度:高度 {e.insertion.get('altitude_km'):.4f} km,速度 {e.insertion.get('speed'):.3f} m/s,弹道倾角 {e.insertion.get('gamma'):.5f}°,轨道倾角 {e.insertion.get('inc'):.5f}°,e={e.insertion.get('e'):.6f}")
        lines.append(f"- 自动得分:模型正确性(自动) {e.scores.get('模型正确性-自动小计', 0):.2f}/9,约束满足 {e.scores.get('约束满足', 0):.2f}/20,载荷能力 {e.scores.get('载荷能力', 0):.2f}/40;约束裕度总和 {getattr(e, 'margin_sum_pct', 0.0):.2f}%(同分裁决证据)")
        if e.suspects:
            lines.append(f"- 疑点:{'; '.join(e.suspects)}")
        lines.append("")
    fields, rows = build_summary(evals, human_scores, ranks, ordered)
    lines.append("## 汇总")
    lines.append("")
    lines.append("| " + " | ".join(fields[:17]) + " |")
    lines.append("|" + "---|" * 17)
    for row in rows:
        lines.append("| " + " | ".join(str(x) for x in row[:17]) + " |")
    lines.append("")
    if human_scores:
        lines.append("已合并人工评分并集中排名(名次列生效;总分降序,同分按方法创新性、约束裕度总和裁决)。")
        if tie_groups:
            for rank, names in tie_groups:
                lines.append(f"- 第 {rank} 名并列:{', '.join(names)}——三项裁决依据均相同,相对次序须按申报仿真运行时长人工终裁。")
        lines.append("各打分项的来源文件与重复评分标注见 评分汇总.xlsx 的「评委打分来源」页。")
    else:
        lines.append("人工维度(方法创新性 15、报告与代码质量 10、模型正确性人工 6)待评委填写 `人工评分模板.xlsx`"
                     "(Excel 工作簿;已填内容跨运行自动保留)后运行 `--merge` 合并。")
    _write_locked(out_dir / "评分报告.md",
                  lambda target: target.write_text("\n".join(lines) + "\n", encoding="utf-8"))


# ----------------------------------------------------------------------------
# 队目录发现
# ----------------------------------------------------------------------------
def discover_teams(root: Path):
    """发现参赛队目录,返回 [Path, ...](自底向上单次遍历,三级识别规则)。

    ① 直接命中:目录的直接文件齐备四张表签名(原有规则);
    ② 聚合命中:目录的直接文件不全,但子树内聚合齐备(解压后数据表分散在
       多个子目录),且子树内不含 ① 命中的队伍、不含官方数据包文件;
    ③ 嵌套去重:队伍目录互相嵌套(内外各一套表)时保留外层——外层目录名
       通常才是队名——内层忽略并提示。

    排除:目录名 评分结果/评分程序/含「备份」、官方数据包目录
    (以 rocket_params.txt+constraints.txt 为标志,其上级同样排除,防止
    数据包内的基准 ref 表把上级目录误判为队伍)。
    """
    direct = {}      # 目录 -> 直接文件中的表签名集合
    children = {}    # 目录 -> 直接子目录列表
    is_pack = {}     # 目录 -> 子树内是否含官方数据包
    skipped_roots = set()

    def is_excluded(path: Path) -> bool:
        return path.name in ("评分结果", "评分程序") or "备份" in path.name

    dirs = []
    for path in sorted(root.rglob("*")):
        if not path.is_dir():
            continue
        dirs.append(path)
        children.setdefault(path.parent, []).append(path)
        if is_excluded(path):
            skipped_roots.add(path)
            continue
        if (path / "rocket_params.txt").exists() and (path / "constraints.txt").exists():
            skipped_roots.add(path)
            is_pack[path] = True     # 官方数据包:自身与上级均不参与聚合
            continue
        files = [p for p in path.iterdir() if p.is_file() and p.suffix.lower() in (".csv", ".xlsx")]
        kinds = set()
        for f in files:
            try:
                if f.suffix.lower() == ".csv":
                    parsed = read_csv_table(f)
                    tables = [parsed] if parsed else []
                else:
                    tables = read_xlsx_tables(f)
                for header, _rows in tables:
                    kinds.add(classify_table(header))
            except Exception:  # noqa: BLE001 —— 单文件损坏不应中断发现过程
                continue
        direct[path] = kinds

    # 自底向上(dirs 按 sorted 升序即父先于子;reverse 后子先于父)聚合子树信息
    REQUIRED = {"traj", "orbit", "events", "program"}
    union = {}        # 目录 -> 子树内聚合的表签名集合
    has_team = {}     # 目录 -> 子树内(含自身)是否已成为队伍
    teams = []
    team_set = set()
    for path in reversed(dirs):
        if path in skipped_roots:
            has_team[path] = False
            continue
        subtree = union.setdefault(path, set(direct.get(path, set())))
        for child in children.get(path, []):
            subtree |= union.get(child, set())
        pack_below = is_pack.get(path, False) or any(is_pack.get(c, False) for c in children.get(path, []))
        team_below = any(has_team.get(c, False) for c in children.get(path, []))
        if REQUIRED <= direct.get(path, set()):
            # ① 直接命中;若子树内已有队伍(内外各一套表的重复解压),保留外层
            if team_below:
                inner = [t for t in teams if t != path and t.is_relative_to(path)]
                if inner:
                    team_set.difference_update(inner)
                    teams = [t for t in teams if t not in inner]
                    print(f"[注意] {path.name}:子目录内含重复的数据表,已按外层目录识别为参赛队,内层忽略。")
            teams.append(path)
            team_set.add(path)
            has_team[path] = True
        elif (REQUIRED <= subtree and not team_below and not pack_below
              and not any(t.is_relative_to(path) for t in teams)):
            # ② 聚合命中:数据表分散在多个子目录
            teams.append(path)
            team_set.add(path)
            has_team[path] = True
            print(f"[注意] {path.name}:四张数据表分散在多个子目录,已聚合识别为参赛队。")
        else:
            has_team[path] = False

    # ③ 兜底去重(理论上下方循环已处理,防遗漏):去掉位于其他队伍内部的目录
    deduped = [t for t in teams if not any(o != t and t.is_relative_to(o) for o in teams)]
    if len(deduped) != len(teams):
        print("[注意] 存在嵌套的队目录,已保留外层目录作为参赛队。")
    return sorted(set(deduped))


def resolve_team_names(team_dirs, root: Path | None = None):
    """队名 = 队目录名;重名时统一改用相对根目录的路径,避免汇总与明细互相覆盖。

    返回 {目录路径: 队名};--teams 显式指定且不在 root 下时回退完整路径。
    """
    by_name = {}
    for d in team_dirs:
        by_name.setdefault(d.name, []).append(d)
    names = {}
    for d in team_dirs:
        if len(by_name[d.name]) == 1:
            names[d] = d.name
            continue
        try:
            names[d] = str(d.relative_to(root)) if root else str(d)
        except ValueError:
            names[d] = str(d)
    for d, name in names.items():
        if name != d.name:
            print(f"[注意] 发现重名的队目录,「{d.name}」改用相对路径「{name}」作为队名以示区分。")
    return names


# ----------------------------------------------------------------------------
# 自检:官方基准数据包对账
# ----------------------------------------------------------------------------
def selftest(official_dir: Path, official: OfficialInputs, out_dir: Path, quiet=False):
    published_summary = companion_file(official_dir, "基准摘要.json")
    published_constraints = companion_file(official_dir, "约束复核.csv")
    baseline_payload = 8214.70
    if published_summary.exists():
        try:
            baseline_payload = float(json.loads(published_summary.read_text(encoding="utf-8"))["payload_kg"])
        except Exception:  # noqa: BLE001
            pass
    ev = TeamEval("官方基准自检", official_dir, official, baseline_payload)
    ev.run(out_dir)
    if ev.fatal:
        print(f"[自检失败] {ev.fatal}")
        for issue in ev.issues:
            print(f"  --- {issue}")
        return False
    ok = True
    checks = []
    if published_summary.exists():
        data = json.loads(published_summary.read_text(encoding="utf-8"))
        pairs = [("载荷kg", ev.payload, 0.005), ("终端速度", ev.insertion.get("speed"), 0.002),
                 ("轨道倾角", ev.insertion.get("inc"), 1e-6), ("弹道倾角", ev.insertion.get("gamma"), 1e-6),
                 ("近地点高度km", ev.insertion.get("hp_km"), 0.002), ("远地点高度km", ev.insertion.get("ha_km"), 0.002)]
        expect = {"载荷kg": data["payload_kg"], "终端速度": data["speed_m_s"],
                  "轨道倾角": data["inc_deg"], "弹道倾角": data["gamma_deg"],
                  "近地点高度km": data["hp_km"], "远地点高度km": data["ha_km"]}
        for name, mine, tol in pairs:
            want = expect[name]
            good = mine is not None and abs(mine - want) <= tol
            # 基准根数表仅 6 位小数,近/远地点对照放宽容差
            if name in ("近地点高度km", "远地点高度km") and abs(mine - want) <= 0.002:
                good = True
            ok &= good
            checks.append((name, want, mine, "一致" if good else "超差"))
    if published_constraints.exists():
        published = {}
        with published_constraints.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                published[row["指标"]] = float(row["观测值"])
        for name, info in ev.process_values.items():
            want = published.get(name)
            if want is None:
                continue
            good = abs(info["observed"] - want) <= max(1e-5, 1e-6 * abs(want))
            ok &= good
            checks.append((f"过程约束·{name}", want, info["observed"], "一致" if good else "超差"))
        for name, info in ev.terminal_values.items():
            want = published.get(name)
            if want is None:
                continue
            good = abs(info["dev"] - want) <= 1e-5
            ok &= good
            checks.append((name, want, info["dev"], "一致" if good else "超差"))
    # 官方基准自身物理层必须全部通过
    for name, verdict in getattr(ev, "physics_verdicts", {}).items():
        good = verdict != "超差"
        ok &= good
        checks.append((f"物理层·{name}", "通过/边缘", verdict, "一致" if good else "超差"))
    print("[自检] 官方基准数据包对账:")
    for name, want, mine, verdict in checks:
        mark = "√" if verdict == "一致" else "×"
        print(f"  {mark} {name}: 官方 {want} / 复算 {fmt(mine, 6)} -> {verdict}")
    print(f"[自检] 结论:{'全部一致' if ok else '存在超差,请检查口径'}")
    return ok


# ----------------------------------------------------------------------------
# 主流程
# ----------------------------------------------------------------------------
def main(argv=None):
    parser = argparse.ArgumentParser(description="火箭弹道竞赛自动评测程序")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent / "竞赛结果",
                        help="竞赛结果根目录(默认自动发现参赛队)")
    parser.add_argument("--teams", type=Path, nargs="*", help="显式指定参赛队目录")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "评分结果",
                        help="评分结果输出目录")
    parser.add_argument("--pack", type=Path, default=None,
                        help="官方输入数据包目录(含 rocket_params.txt/constraints.txt/aero_table.csv);"
                             "默认优先使用程序内置 基准数据 文件夹,缺失时在 --root 内自动查找")
    parser.add_argument("--allow-tampered-pack", action="store_true",
                        help="官方输入指纹不符时仍继续评测(默认中止;仅在核对基准改动影响时使用)")
    parser.add_argument("--selftest", action="store_true", help="以官方基准数据包运行自检对账")
    parser.add_argument("--merge", type=Path, nargs="+",
                        help="集中合并人工评分:可列多份评委模板或其所在目录(Excel/CSV 均可),"
                             "整合成一张大表写回主模板并按总分生成名次")
    args = parser.parse_args(argv)

    root = args.root.resolve()
    out_dir = args.out.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.pack:
        official_dir = args.pack.resolve()
        pack_missing = [name for name in PACK_MARKER_FILES
                        if not (official_dir / name).exists()]
        if pack_missing:
            print(f"指定的官方数据包缺少文件:{','.join(pack_missing)}(目录:{official_dir})")
            return 2
    elif builtin_pack_ok():
        # 默认:使用程序内置基准数据(评分程序\基准数据),与竞赛结果目录解耦
        official_dir = BUILTIN_PACK
    else:
        official_dir = find_official_pack(root)
    if official_dir is None:
        print("未找到官方输入数据包(已检查程序内置 基准数据 文件夹与 --root 目录内搜索),无法评测。"
              "可用 --pack 目录 显式指定官方数据包位置。")
        return 2
    official = OfficialInputs(official_dir)
    fingerprint_csv = companion_file(official_dir, "输入指纹.csv")
    fp_ok, fp_rows = official.verify_fingerprint(fingerprint_csv)
    fp_text = "一致" if fp_ok else ("未提供" if fp_ok is None else "不一致(官方输入疑被改动!)")
    if fp_ok is False:
        print("[警告] 官方输入文件与 输入指纹.csv 不一致,评测基准可能被改动:")
        for row in fp_rows:
            if row[-1] != "一致":
                print(f"  - {row[0]}")
        # 方案表 5-2:官方输入文件指纹不符 → 本轮评测无效,恢复官方数据包后重评
        # 自检例外:继续算完并把指纹计入结论,便于定位差异
        if not args.allow_tampered_pack and not args.selftest:
            print("[中止] 官方输入指纹不符,本轮评测无效(评分方案表 5-2)。"
                  "请恢复官方数据包后重新运行;确需在核对基准改动影响的情况下出分,"
                  "可加 --allow-tampered-pack 强制继续(结果须在报告中注明)。")
            return 2
    # 基准载荷
    baseline_payload = 8214.70
    summary_json = companion_file(official_dir, "基准摘要.json")
    if summary_json.exists():
        try:
            baseline_payload = float(json.loads(summary_json.read_text(encoding="utf-8"))["payload_kg"])
        except Exception:  # noqa: BLE001
            pass

    import datetime
    run_info = {"time": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                "official": str(official_dir), "baseline": baseline_payload,
                "fingerprint": fp_text}

    if args.selftest:
        ok = selftest(official_dir, official, out_dir)
        # 方案 1.2:自检须确认官方输入指纹未被改动,指纹不符不能报「全部一致」
        if fp_ok is False:
            print("[自检] 结论:官方输入指纹不一致,自检不通过(详见上方警告)")
            ok = False
        return 0 if ok else 1

    team_dirs = [t.resolve() for t in (args.teams or discover_teams(root))]
    team_dirs = sorted(set(team_dirs))
    if not team_dirs:
        print(f"在 {root} 下未发现包含四张数据表(traj/orbit/events/program)的参赛队目录。")
        return 2
    team_names = resolve_team_names(team_dirs, root)
    print(f"发现 {len(team_dirs)} 支参赛队:{', '.join(team_names[p] for p in team_dirs)}")
    evals = []
    for team_dir in team_dirs:
        name = team_names[team_dir]
        ev = TeamEval(name, team_dir, official, baseline_payload)
        ev.run(out_dir)
        evals.append(ev)
        if ev.fatal:
            print(f"[{name}] 评测失败:{ev.fatal}")
        else:
            print(f"[{name}] 入轨:{ev.insertion.get('判定')} | 有效性:{ev.validity} | "
                  f"载荷:{ev.payload:.2f} kg(增益 {ev.gain:+.2f}) | "
                  f"自动分:模型 {ev.scores.get('模型正确性-自动小计', 0):.1f}/9 + 约束 {ev.scores.get('约束满足', 0):.1f}/20")
    payload_scores(evals, final=bool(args.merge))
    valid_count = sum(1 for e in evals if e.validity == "有效提交")
    if args.merge:
        print(f"[提示] 最终统计:载荷分按方案 5.2 全量归一化确定(本轮 {valid_count} 支有效提交,封顶 40 分)。")
    else:
        print(f"[信息] 载荷分暂记:按绝对规则锚定官方基准 {baseline_payload:.2f} kg"
              f"(增益 +{PAYLOAD_ANCHOR_GAIN_PCT:g}% = 40 分,线性不封顶,与本地队伍池无关);"
              f"正式分以截止后「整合人工评分」(--merge)的 5.2 全量归一化为准。")

    human_scores = None
    source_records = None
    dup_records = []
    merge_files = []
    if args.merge:
        missing = [str(p) for p in args.merge if not p.exists()]
        if missing:
            print(f"人工评分模板路径不存在:{','.join(missing)}")
            return 2
        merge_files = discover_merge_files(args.merge)
        if not merge_files:
            print(f"在指定路径未找到人工评分模板(表头须为「队名/维度」):"
                  f"{' '.join(str(p) for p in args.merge)}")
            return 2
        template_path = out_dir / TEMPLATE_NAME
        legacy_template = out_dir / "人工评分模板.csv"
        base_rows = read_template_rows(template_path)
        if legacy_template.exists():
            base_rows = base_rows + read_template_rows(legacy_template)
        consolidated_rows, source_records, dup_records, problems = consolidate_scores(merge_files, base_rows)
        for p in problems:
            print(f"[人工分问题] {p}")
        if problems:
            return 1
        if dup_records:
            print(f"[注意] 发现 {len(dup_records)} 项副本间冲突(不同评委对同一项给出不同分值):"
                  f"按方案 V1.1 只标注不合并,保留先出现副本的值并标「待裁决」,"
                  f"明细见 评分汇总.xlsx「评委打分来源」页。")
            for team, item, first_val, first_src, later_val, later_src in dup_records[:8]:
                print(f"  - {team}/{item}:保留 {first_val}(来自 {first_src}),另有 {later_val}(来自 {later_src})")
            if len(dup_records) > 8:
                print(f"  ...(其余 {len(dup_records) - 8} 项见来源页)")
        # 人工分完整性(方案 V1.1 6.2):缺项队伍标注,不生成最终名次
        completeness = check_human_completeness(consolidated_rows)
        incomplete = {team: (got, total) for team, (got, total) in completeness.items() if got < total}
        if incomplete:
            print(f"[注意] 人工分不完整:{len(incomplete)} 支队伍存在缺项,"
                  f"这些队伍暂不生成最终名次,请补填后重跑。")
            for team, (got, total) in list(incomplete.items())[:8]:
                print(f"  - {team}:已填 {got}/{total} 项")
            for e in evals:
                if e.name in incomplete:
                    e.suspects.append(
                        f"人工分不完整(已填 {incomplete[e.name][0]}/{incomplete[e.name][1]} 项),暂不生成最终名次")
        human_scores, _ = validate_and_sum(consolidated_rows)
        if incomplete:
            human_scores = {team: score for team, score in human_scores.items() if team not in incomplete}

    ranks, ordered, tie_groups = None, None, []
    if human_scores:
        ordered, ranks, tie_groups = assign_ranks(evals, human_scores)

    fields, rows = build_summary(evals, human_scores, ranks, ordered)
    write_summary_xlsx(fields, rows, out_dir / "评分汇总.xlsx", source_records)
    # 旧版曾输出 评分汇总.csv;现已统一为 xlsx,顺手清理历史文件避免两份并存
    _unlink_quiet(out_dir / "评分汇总.csv")

    # 人工评分模板:merge 模式 = 把整合成的大表写回主模板;普通模式 = 跨运行保留已填内容
    template_path = out_dir / TEMPLATE_NAME
    legacy_template = out_dir / "人工评分模板.csv"
    old_rows = read_template_rows(template_path)
    current_teams = {e.name for e in evals}
    extra_rows = []
    if args.merge:
        old_keys = {((r.get("队名") or "").strip(), (r.get("子项") or "").strip()) for r in old_rows}
        extra_rows = [r for r in consolidated_rows
                      if ((r.get("队名") or "").strip()) not in current_teams
                      and ((r.get("队名") or "").strip(), (r.get("子项") or "").strip()) not in old_keys]
    frozen_entries = []
    frozen_team_set = set()
    frozen_keys = set()
    for row in old_rows + extra_rows:
        team = (row.get("队名") or "").strip()
        item = (row.get("子项") or "").strip()
        if not team or team in current_teams or (team, item) in frozen_keys:
            continue
        frozen_keys.add((team, item))
        frozen_team_set.add(team)
        frozen_entries.append((team, row.get("维度", ""), item,
                               (row.get("满分") or "").strip(),
                               (row.get("评委打分") or "").strip(),
                               (row.get("评语") or "").strip(),
                               row.get("程序证据(自动生成,仅供参考)", "") or ""))
    frozen_teams = sorted(frozen_team_set)
    if args.merge:
        # 整合成一张大表:consolidated_rows 已含主模板基底与各评委副本(重合只标注、取先出现值)
        preserved = {(r["队名"], r["子项"]): (r["评委打分"], r["评语"]) for r in consolidated_rows}
        total_items, filled_count = write_template(evals, template_path, preserved, frozen_entries)
        sources = sorted({f.name for f in merge_files})
        print(f"已把 {len(merge_files)} 份评委表格整合成一张大表并写回:{template_path}"
              f"(来源:{', '.join(sources[:5])}{' 等' if len(sources) > 5 else ''};"
              f"共 {total_items} 项,已填 {filled_count} 项)")
    else:
        preserved = collect_filled_scores(old_rows)
        if legacy_template.exists():
            for key, value in collect_filled_scores(read_template_rows(legacy_template)).items():
                preserved.setdefault(key, value)
        total_items, filled_count = write_template(evals, template_path, preserved, frozen_entries)
        if legacy_template.exists():
            _unlink_quiet(legacy_template)  # 旧版 CSV 模板的已填内容已并入 Excel 模板
        print(f"人工评分模板已更新:{template_path}(共 {total_items} 项,保留评委已填 {filled_count} 项)")
    if frozen_teams:
        print(f"注意:本轮未重新评测 {','.join(frozen_teams)},其评分行原样保留;正式汇总请全量运行评测。")

    merge_note = ""
    if args.merge:
        sources = sorted({f.name for f in merge_files})
        merge_note = (f"{len(merge_files)} 份评委表格整合为一张大表"
                      f"({', '.join(sources[:5])}{' 等' if len(sources) > 5 else ''})")
        if dup_records:
            merge_note += f";{len(dup_records)} 项副本冲突已标注,待人工裁决"
    write_report(evals, out_dir, run_info, human_scores, ranks, ordered, tie_groups, merge_note)
    print(f"评分完成,结果已写入 {out_dir}")
    if not human_scores:
        print("下一步:评委在 人工评分模板.xlsx 中填写打分(黄色单元格;多人分工可各存一份副本只填负责队伍),"
              "截止后运行 evaluate.py --merge <各评委文件或其所在目录> 整合出最终汇总与名次。")
    else:
        print("人工分已整合合并并集中排名,最终结果见 评分汇总.xlsx / 评分报告.md。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
