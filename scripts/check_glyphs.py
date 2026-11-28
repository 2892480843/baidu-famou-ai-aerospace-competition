"""字体覆盖自检 (单独运行): 重新画一遍全部报告用图、重新排一遍报告, 收集实际画出来的文字, 核对非 ASCII 字符都在随包字体子集里.

改了报告正文、图上的标注或表里的文字之后运行. 一键流程出完报告后也会自动做同一项核对 (src/glyphs.py).
缺字时用 scripts/build_fonts.py 重新生成字体子集, 或者换一个子集里有的说法.

用法: python scripts/check_glyphs.py <results 目录> <队号> <数据包目录> [设计存档目录]
退出码: 0 不缺字.
"""
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import glyphs, pipeline, report_build, stages  # noqa: E402


def main():
    res, team, data = sys.argv[1], sys.argv[2], sys.argv[3]
    design_dir = sys.argv[4] if len(sys.argv) > 4 else None
    rec = glyphs.Recorder().start()
    try:
        stages.figures_stage(data, ROOT / "design" / "final.json", ROOT / "design" / "candidates", res, pipeline.Log(pathlib.Path(tempfile.gettempdir()) / "_check_glyphs_log.json"))
        with tempfile.TemporaryDirectory() as tmp:
            report_build.build(res, pathlib.Path(tmp) / "report.pdf", team, data, design_dir)
    finally:
        audit = rec.stop()
    print(glyphs.Recorder().summary(audit))
    for m in audit["missing"]:
        examples = " | ".join(s if len(s) <= 40 else s[:40] + "…" for s in m["examples"])
        print("  %s %s  例: %s" % (m["codepoint"], m["char"], examples))
    for s in audit["math_with_non_ascii"]:
        print("  公式里的非 ASCII 字符: %s" % s)
    return 0 if audit["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
