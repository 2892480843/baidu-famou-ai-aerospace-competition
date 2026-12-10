# -*- coding: utf-8 -*-
"""合并链路测试:多评委分工评分 → 整合成一张大表 → 归一化排名。

覆盖:
  1. 分工合并(目录方式):12 项打分拆到两份评委文件 → --merge 目录 →
     总分与整份填写一致;主模板整合为一张大表(12 项已填);名次=1;
     「评委打分来源」页逐项标注来源且无重复评分;
     汇总预览公式须按行区间直接求和(队名纵向合并后 SUMIFS 漏计,填分后预览不动);
  2. 重合标注:第三份文件对同队部分子项重复打分(同值 1 项 + 不同值 1 项)→
     仅不同值 1 项被标注为「副本间冲突」;保留先出现副本的值;整合写回后再次合并不产生误报噪声;
  3. 单文件合并回归;4. 重跑保留已填;5. 恢复空白模板;
  6. 载荷分双模式:平时运行按锚定基准的绝对规则暂记(≈39.19,疑点列注明),
     --merge 按 5.2 归一化出正式分(40,无暂记注)。
"""
import csv
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from evaluate import (TEMPLATE_NAME, collect_filled_scores, read_template_rows,
                      read_xlsx_tables)

OUT = HERE.parent / "评分结果"
TEMPLATE = OUT / TEMPLATE_NAME
TEAM = "豪科龙队最终提交"
# 固定单队试评,与竞赛结果目录中队伍数量解耦(用户随时可能增删队伍)
TEAM_DIR = HERE.parent / "竞赛结果" / "豪科龙队最终提交(1)" / TEAM
MERGE_DIR = HERE / "_merge_evals"

# 模拟评委打分:模型人工 5.4/6,创新 9.5/15,报告 6/10
SCORES = {
    "坐标系与方程完整正确": "1.8",
    "单位制一致": "0.9",
    "积分与事件定位精度": "1.8",
    "自洽性论述": "0.9",
    "参数化与优化算法": "3.5",
    "控制与弹道品质(含平滑性)": "1.5",
    "损失分解": "2.5",
    "敏感性分析": "2.0",
    "拓展模块成果": "0",
    "结构完整": "2.5",
    "图表规范": "2.5",
    "可复现性": "1",
}
ITEMS = list(SCORES)
EVAL_A = {i: SCORES[i] for i in ITEMS[:6]}   # 评委A:前 6 项
EVAL_B = {i: SCORES[i] for i in ITEMS[6:]}   # 评委B:后 6 项
EXPECT_HUMAN = 5.4 + 9.5 + 6.0
EXPECT_TOTAL = 69.0 + EXPECT_HUMAN


def run(args):
    proc = subprocess.run([sys.executable, "-X", "utf8", str(HERE / "evaluate.py"),
                            "--teams", str(TEAM_DIR), *args],
                           capture_output=True, text=True, encoding="utf-8")
    if proc.returncode != 0:
        print(proc.stdout)
        print(proc.stderr)
        raise SystemExit(f"命令失败({proc.returncode}):evaluate.py {' '.join(map(str, args))}")
    return proc.stdout


def fill_template(src: Path, dest: Path, scores):
    """模拟评委在黄色单元格填写打分:直接改写 sheet1 的 E 列单元格 XML。"""
    rows = read_template_rows(src)
    with zipfile.ZipFile(src) as zf:
        names = zf.namelist()
        contents = {n: zf.read(n) for n in names}
    sheet = contents["xl/worksheets/sheet1.xml"].decode("utf-8")
    filled = 0
    for i, row in enumerate(rows, start=2):
        if (row.get("队名") or "").strip() != TEAM:
            continue
        item = (row.get("子项") or "").strip()
        if item not in scores:
            continue
        # E 列黄色格样式:普通行 s=4,队块首行(带上分隔线)s=19;替换时保留原样式号
        pattern = f'<c r="E{i}" s="(4|19)"(?:/>|>.*?</c>)'
        repl = f'<c r="E{i}" s="\\1"><v>{scores[item]}</v></c>'
        sheet, n = re.subn(pattern, repl, sheet, count=1)
        filled += n
    contents["xl/worksheets/sheet1.xml"] = sheet.encode("utf-8")
    with zipfile.ZipFile(dest, "w", zipfile.ZIP_DEFLATED) as zf:
        for name in names:
            zf.writestr(name, contents[name])
    return filled


def fresh_blank():
    """删除主模板并全量运行,恢复空白模板。"""
    if TEMPLATE.exists():
        TEMPLATE.unlink()
    run([])
    rows = read_template_rows(TEMPLATE)
    blank = not any((r.get("评委打分") or "").strip() for r in rows)
    assert len(rows) == 12 and blank, f"空白模板生成异常:{len(rows)} 行,空白={blank}"


def read_summary():
    """读取评分汇总 xlsx;当正本被占用时程序会改写 _重跑输出 副本,按修改时间取最新。"""
    candidates = [OUT / "评分汇总.xlsx", OUT / "评分汇总_重跑输出.xlsx"]
    existing = [p for p in candidates if p.exists()]
    path = max(existing, key=lambda p: p.stat().st_mtime)
    for header, rows in read_xlsx_tables(path):
        if header and header[0] == "名次":
            table = {}
            for row in rows:
                if len(row) < 2:
                    continue
                # 表头换行与“(40分)”写法归一:载荷能力\n(40分) → 载荷能力(40)
                record = {re.sub(r"\((\d+)分\)", r"(\1)", k.replace("\n", "")): v
                          for k, v in zip(header, row)}
                # xlsx 单元格读回时数值列是数字字符串,名次统一成整数文本便于断言
                rank = record.get("名次", "").strip()
                if rank:
                    try:
                        record["名次"] = str(int(float(rank)))
                    except ValueError:
                        pass
                table[row[1]] = record
            return table
    raise AssertionError(f"{path.name} 中未找到汇总页")


def read_source_sheet():
    records = []
    for header, rows in read_xlsx_tables(OUT / "评分汇总.xlsx"):
        if "来源文件" not in header:
            continue
        for r in rows:
            row = dict(zip(header, r))
            if (row.get("来源文件") or "").strip():  # 过滤底部合并注释行
                records.append(row)
    return records


def team_filled(template=TEMPLATE):
    kept = collect_filled_scores(read_template_rows(template))
    return {item: score for (t, item), (score, _c) in kept.items() if t == TEAM}


def main():
    failures = []

    def check(name, cond, message):
        mark = "√" if cond else "×"
        print(f"  {mark} {name}: {message}")
        if not cond:
            failures.append(f"{name}: {message}")

    print("== 1. 分工合并:评委A/B 各填 6 项,以目录方式一次整合 ==")
    fresh_blank()
    # 汇总预览公式须按行区间直接求和:队名纵向合并后仅首行有值,
    # 若按队名 SUMIFS 匹配,填非首行分数时预览不动(修复回归项)
    with zipfile.ZipFile(TEMPLATE) as zf:
        s2 = zf.read("xl/worksheets/sheet2.xml").decode("utf-8")

    def preview_formula(ref):
        m = re.search(rf'<c r="{ref}"[^>]*>\s*<f>([^<]*)</f>', s2)
        return m.group(1) if m else None

    fh, fi, fj = preview_formula("H2"), preview_formula("I2"), preview_formula("J2")
    check("预览公式·模型-人工", fh == "SUM('人工评分表'!E2:E5)", str(fh))
    check("预览公式·方法创新性", fi == "SUM('人工评分表'!E6:E10)", str(fi))
    check("预览公式·报告与代码", fj == "SUM('人工评分表'!E11:E13)", str(fj))
    if MERGE_DIR.exists():
        shutil.rmtree(MERGE_DIR)
    MERGE_DIR.mkdir()
    fa = fill_template(TEMPLATE, MERGE_DIR / "人工评分模板_张老师.xlsx", EVAL_A)
    fb = fill_template(TEMPLATE, MERGE_DIR / "人工评分模板_李老师.xlsx", EVAL_B)
    print(f"   评委A 填 {fa} 项、评委B 填 {fb} 项")
    stdout = run(["--merge", str(MERGE_DIR)])
    summary = read_summary()[TEAM]
    total = float(summary["总分"])
    print(f"   总分 {total},名次 {summary['名次']}")
    check("整合后总分", abs(total - EXPECT_TOTAL) < 1e-6, f"{total} (期望 {EXPECT_TOTAL})")
    check("名次列", summary["名次"] == "1", f"名次={summary['名次']}")
    check("合并正式载荷分", abs(float(summary["载荷能力(40)"]) - 40.0) < 1e-6,
          f"{summary['载荷能力(40)']} (--merge 按 5.2 归一化,恰 1 支有效提交计 40)")
    check("正式分无暂记注", "暂记" not in (summary.get("疑点") or ""), f"疑点列:{(summary.get('疑点') or '')[:40]}")
    filled = team_filled()
    same = all(abs(float(filled.get(k, "-1")) - float(v)) < 1e-9 for k, v in SCORES.items())
    check("主模板为一张大表", len(filled) == 12 and same, f"已填 {len(filled)}/12 项且与两份文件一致")
    check("无冲突警告", "副本间冲突" not in stdout, "控制台干净")
    source = read_source_sheet()
    check("来源页记录", len(source) == 12
          and not any("副本间冲突" in (r.get("备注") or "") for r in source),
          f"{len(source)} 条来源记录,备注均正常")
    src_names = {r.get("来源文件") for r in source}
    check("来源文件名", src_names == {"人工评分模板_张老师.xlsx", "人工评分模板_李老师.xlsx"},
          f"来源:{','.join(sorted(str(s) for s in src_names))}")

    print("== 2. 重合标注:评委C 对同队重复打分(同值+不同值各 1 项)==")
    fresh_blank()
    fa = fill_template(TEMPLATE, MERGE_DIR / "人工评分模板_张老师.xlsx", EVAL_A)
    fb = fill_template(TEMPLATE, MERGE_DIR / "人工评分模板_李老师.xlsx", EVAL_B)
    fc = fill_template(TEMPLATE, MERGE_DIR / "人工评分模板_王老师.xlsx",
                       {"损失分解": "2.5", "敏感性分析": "1.2"})
    stdout = run(["--merge", str(MERGE_DIR)])
    check("仅不同值被标注", "1 项副本间冲突" in stdout,
          f"控制台:{'1 项副本间冲突' in stdout and '标注 1 项' or '见输出'}")
    filled = team_filled()
    check("保留先出现副本的值", abs(float(filled.get("敏感性分析", "-1")) - 2.0) < 1e-9
          and abs(float(filled.get("损失分解", "-1")) - 2.5) < 1e-9,
          f"敏感性分析={filled.get('敏感性分析')}(期望2.0),损失分解={filled.get('损失分解')}(期望2.5)")
    source = read_source_sheet()
    dups = [r for r in source if "副本间冲突" in (r.get("备注") or "")]
    check("来源页冲突标注", any(r.get("子项") == "敏感性分析" and r.get("打分") == "1.2" for r in dups),
          f"{len(dups)} 行「副本间冲突」含敏感性分析=1.2")
    print("== 2b. 整合写回后再次合并:不产生同值误报 ==")
    stdout2 = run(["--merge", str(MERGE_DIR)])
    filled = team_filled()
    check("再合并无同值噪声", "1 项副本间冲突" in stdout2 and "14 项" not in stdout2,
          f"再次合并仍仅标注真实冲突 1 项")
    check("再合并后主表不变", abs(float(filled.get("敏感性分析", "-1")) - 2.0) < 1e-9,
          f"敏感性分析={filled.get('敏感性分析')}")

    print("== 3. 单文件合并回归 ==")
    fresh_blank()
    single = HERE / "_merge_single.xlsx"
    fill_template(TEMPLATE, single, SCORES)
    run(["--merge", str(single)])
    summary = read_summary()[TEAM]
    check("单文件总分", abs(float(summary["总分"]) - EXPECT_TOTAL) < 1e-6,
          f"{summary['总分']} (期望 {EXPECT_TOTAL})")
    check("单文件名次", summary["名次"] == "1", f"名次={summary['名次']}")

    print("== 4. 重跑评测保留已填内容 ==")
    shutil.copy2(single, TEMPLATE)
    run([])
    kept = team_filled()
    same = all(abs(float(kept.get(k, "-1")) - float(v)) < 1e-9 for k, v in SCORES.items())
    check("重跑保留", len(kept) == 12 and same, f"保留 {len(kept)}/12 项且数值一致")
    summary = read_summary()[TEAM]
    prov = float(summary["载荷能力(40)"])
    check("平时暂记载荷分", abs(prov - 39.19) < 0.011,
          f"{prov} (绝对规则 16+24×19.33%/20%,与本地队伍池无关)")
    check("平时疑点含暂记注", "暂记" in (summary.get("疑点") or ""),
          f"疑点列:{(summary.get('疑点') or '')[:44]}")

    print("== 5. 恢复空白模板交付状态 ==")
    fresh_blank()
    print("   已恢复空白模板与未合并汇总。")

    shutil.rmtree(MERGE_DIR, ignore_errors=True)
    single.unlink(missing_ok=True)
    print()
    if failures:
        print(f"失败 {len(failures)} 项:")
        for f in failures:
            print(f"  - {f}")
        return 1
    print("合并链路测试全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
