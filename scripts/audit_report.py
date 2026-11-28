"""报告数字对照 (单独运行): 从交付的四份 CSV 与结果文件里独立取关键数字, 到报告的逐页文字里检索并记页码,
写 results/report_number_audit.md 与 .json. 一键流程出完报告后也会自动做同一项对照 (src/audit.py); 改过报告、想单独复查时用本脚本.

用法: python scripts/audit_report.py <results 目录> <队号> <数据包目录> [报告 PDF]
退出码: 0 全部一致 (先要跑过一键流程, results/report_text.json 是排报告时记下的).
"""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import audit  # noqa: E402


def main():
    res, team, data = sys.argv[1], sys.argv[2], sys.argv[3]
    pdf = pathlib.Path(sys.argv[4]) if len(sys.argv) > 4 else pathlib.Path(res) / "submission" / ("report_%s.pdf" % team)
    out = audit.run(res, team, data, pdf)
    print("报告 %d 页; %d 项关键数字, 一致 %d 项; 按 traj 表列复算的约束峰值与独立校验器%s; 对照表: %s" % (
        out["pages"], out["items"], out["consistent"], "逐项相同" if all(z["same"] for z in out["peak_rows"]) else "有不一致项",
        pathlib.Path(res) / "report_number_audit.md"))
    for r in out["rows"]:
        if not r["ok"]:
            print("  不一致: %s 应写作 %s (独立取值 %.7g)" % (r["name"], r["report"], r["value"]))
    for z in out["peak_rows"]:
        if not z["same"]:
            print("  峰值不一致: %s 本模块 %.6f, 校验器 %.6f" % (z["name"], z["mine"], z["verify"]))
    if not out["pdf_consistent"]:
        print("  交叉核对不一致: pdftotext 抽出的 PDF 文本与排版记录对不上 (页数 %s, 排版记录 %s 页)" % (out["pages"], out["pages_logged"]))
    return 0 if out["strict_ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
