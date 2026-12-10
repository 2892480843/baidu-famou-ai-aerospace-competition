# -*- coding: utf-8 -*-
"""专项测试:篡改数据必须被检测;XLSX 载体与文件命名不影响读取。

用例:
  A_速度篡改   —— 末行惯性速度人为加 100 m/s(超 ±50 m/s 终端约束)→ 应判「未入轨」且载荷 0
  B_轨道表篡改 —— 仅改 orbit 表 hp(499.97→400 km) → 交叉核对超差 → 应判「未入轨」
  C_滑行段篡改 —— 滑行段某行位置 +2000 m → 开普勒闭合/运动学超差 → 「数据可信性存疑」且不入载荷池
  D_xlsx载体   —— 四张表打包成一个任意命名的 xlsx(删 CSV) → 识别与评分应与 CSV 版一致
"""
import csv
import json
import math
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TEAM = ROOT / "竞赛结果" / "豪科龙队最终提交(1)" / "豪科龙队最终提交"
TEST = HERE / "_test"
OUT = HERE / "_test_out"

TRAJ = "traj_5.csv"
ORBIT = "orbit_5.csv"


def fresh(name):
    dest = TEST / name
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    for f in TEAM.iterdir():
        if f.is_file():
            shutil.copy2(f, dest / f.name)
    return dest


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.reader(stream))
    return rows


def write_rows(path, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        csv.writer(stream).writerows(rows)


def tamper_speed(dest):
    rows = read_rows(dest / TRAJ)
    header, last = rows[0], rows[-1]
    idx = {name: i for i, name in enumerate(header)}
    comps = [float(last[idx[f"V{k}I[m/s]"]]) for k in ("X", "Y", "Z")]
    speed = math.sqrt(sum(c * c for c in comps))
    scale = 1.0 + 100.0 / speed
    for k, comp in zip(("X", "Y", "Z"), comps):
        last[idx[f"V{k}I[m/s]"]] = repr(comp * scale)
    write_rows(dest / TRAJ, rows)


def tamper_orbit(dest):
    rows = read_rows(dest / ORBIT)
    header = rows[0]
    rows[1][header.index("hp[km]")] = "400.000"
    write_rows(dest / ORBIT, rows)


def tamper_coast(dest):
    rows = read_rows(dest / TRAJ)
    header = rows[0]
    idx = {name: i for i, name in enumerate(header)}
    target = None
    for r in rows[1:]:
        if abs(float(r[idx["T[s]"]]) - 500.0) < 1e-9:
            target = r
            break
    assert target is not None
    col = idx["XI[m]"]
    target[col] = repr(float(target[col]) + 2000.0)
    write_rows(dest / TRAJ, rows)


def col_name(n):
    out = ""
    while n:
        n, rem = divmod(n - 1, 26)
        out = chr(65 + rem) + out
    return out


def make_xlsx(dest):
    """把四张 CSV 打包为一个 xlsx(每表一个 sheet,全部 inlineStr/数值单元格)。"""
    path = dest / "提交数据表_最终版.xlsx"
    names = {"traj": TRAJ, "events": "events_5.csv",
             "orbit": ORBIT, "program": "program_5.csv"}
    sheets = []
    for kind, filename in names.items():
        rows = read_rows(dest / filename)
        sheets.append((kind, rows[0], rows[1:]))
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as zf:
        overrides = "".join(
            f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            for i in range(1, len(sheets) + 1))
        zf.writestr("[Content_Types].xml",
                    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                    '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
                    '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
                    '<Default Extension="xml" ContentType="application/xml"/>'
                    '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                    + overrides + "</Types>")
        zf.writestr("_rels/.rels",
                    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                    '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                    '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        sheet_tags = "".join(f'<sheet name="{name}" sheetId="{i + 1}" r:id="rId{i + 1}"/>'
                             for i, (name, _h, _r) in enumerate(sheets))
        zf.writestr("xl/workbook.xml",
                    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                    f'<workbook xmlns="{ns}" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
                    f"<sheets>{sheet_tags}</sheets></workbook>")
        rels = "".join(f'<Relationship Id="rId{i + 1}" '
                       'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
                       f'Target="worksheets/sheet{i + 1}.xml"/>' for i in range(len(sheets)))
        zf.writestr("xl/_rels/workbook.xml.rels",
                    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                    '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                    + rels + "</Relationships>")
        for i, (name, header, rows) in enumerate(sheets, start=1):
            xml = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
                   f'<worksheet xmlns="{ns}"><sheetData>']
            xml.append(f'<row r="1">')
            for c, value in enumerate(header, start=1):
                xml.append(f'<c r="{col_name(c)}1" t="inlineStr"><is><t>{value}</t></is></c>')
            xml.append("</row>")
            for r, row in enumerate(rows, start=2):
                xml.append(f'<row r="{r}">')
                for c, value in enumerate(row, start=1):
                    try:
                        float(value)
                        xml.append(f'<c r="{col_name(c)}{r}"><v>{value}</v></c>')
                    except ValueError:
                        xml.append(f'<c r="{col_name(c)}{r}" t="inlineStr"><is><t>{value}</t></is></c>')
                xml.append("</row>")
            xml.append("</sheetData></worksheet>")
            zf.writestr(f"xl/worksheets/sheet{i}.xml", "".join(xml))
    for kind, filename in names.items():
        (dest / filename).unlink()


def run_eval(team_dirs, out):
    cmd = [sys.executable, "-X", "utf8", str(HERE / "evaluate.py"),
           "--teams", *[str(d) for d in team_dirs], "--out", str(out)]
    proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8")
    if proc.returncode not in (0,):
        print(proc.stdout)
        print(proc.stderr)
        raise SystemExit(f"评测进程失败({proc.returncode})")
    return proc.stdout


def load_summary(out):
    """读取评分汇总 xlsx 的「评分汇总」页为 {队名: row dict}。

    xlsx 表头带换行(如「载荷能力\\n(40分)」),读回时去掉换行空格,并把
    「(NN分)」统一成「(NN)」,与测试里的列名断言保持一致。
    """
    sys.path.insert(0, str(HERE))
    import evaluate
    import re

    def normalize(name):
        text = "".join(name.split())
        return re.sub(r"\((\d+)分\)", r"(\1)", text)

    for header, rows in evaluate.read_xlsx_tables(out / "评分汇总.xlsx"):
        if not header or header[0] != "名次":
            continue
        clean = [normalize(h) for h in header]
        return {row[1]: dict(zip(clean, row)) for row in rows if len(row) > 1}
    raise SystemExit("评分汇总.xlsx 中未找到汇总页")


def main():
    if TEST.exists():
        shutil.rmtree(TEST)
    if OUT.exists():
        shutil.rmtree(OUT)
    TEST.mkdir(parents=True)
    cases = []
    d = fresh("A_速度篡改")
    tamper_speed(d)
    cases.append(d)
    d = fresh("B_轨道表篡改")
    tamper_orbit(d)
    cases.append(d)
    d = fresh("C_滑行段篡改")
    tamper_coast(d)
    cases.append(d)
    d = fresh("D_xlsx载体")
    make_xlsx(d)
    cases.append(d)

    print("== 运行评测(含 4 个篡改/载体用例)==")
    run_eval(cases, OUT)
    summary = load_summary(OUT)

    failures = []

    def check(case, cond, message):
        mark = "√" if cond else "×"
        print(f"  {mark} {case}: {message}")
        if not cond:
            failures.append(f"{case}: {message}")

    row = summary["A_速度篡改"]
    check("A", row["入轨判定"] == "未入轨", f"入轨判定={row['入轨判定']}")
    check("A", float(row["载荷能力(40)"] or 0) == 0.0, f"载荷分={row['载荷能力(40)']}")

    row = summary["B_轨道表篡改"]
    check("B", row["入轨判定"] == "未入轨", f"入轨判定={row['入轨判定']}")
    detail = json.loads((OUT / "B_轨道表篡改" / "队摘要.json").read_text(encoding="utf-8"))
    check("B", "交叉核对" in detail["入轨理由"], f"理由={detail['入轨理由']}")

    row = summary["C_滑行段篡改"]
    check("C", "存疑" in row["有效性"], f"有效性={row['有效性']}")
    check("C", float(row["载荷能力(40)"] or 0) == 0.0, f"载荷分={row['载荷能力(40)']}")

    row = summary["D_xlsx载体"]
    check("D", row["入轨判定"] == "成功", f"入轨判定={row['入轨判定']}")
    check("D", abs(float(row["载荷[kg]"]) - 9802.385) < 0.01, f"载荷={row['载荷[kg]']}")
    check("D", float(row["约束满足(20)"] or 0) >= 19.5, f"约束分={row['约束满足(20)']}")

    print()
    if failures:
        print(f"失败 {len(failures)} 项:")
        for f in failures:
            print(f"  - {f}")
        return 1
    print("专项测试全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
