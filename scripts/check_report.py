"""报告自检: 先出图、再重新排一遍报告 (与一键流程同样的顺序, PDF 写到临时文件), 核对图号、表号在页面上是否按顺序出现,
每一页都是 A4, 页数是否不超过 25.

先出图再排报告, 是因为出图会改全局绘图设置. 以前出图时设过全局的 savefig.bbox = "tight", 报告的每一页就被裁掉了页边距 (498~514 pt 宽,
不是 A4); 只重新排报告、不出图的话看不出来.

用法: python scripts/check_report.py <results 目录> <队号> <数据包目录>
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import pipeline, report, report_build, stages  # noqa: E402

A4_PT = (report.A4[0] * 72.0, report.A4[1] * 72.0)       # 595.3 × 841.9 pt


def page_sizes(path):
    """PDF 各页的 MediaBox 宽高 (pt). 直接读文件里的 /MediaBox [x0 y0 x1 y1]: 页字典不压缩, 不依赖 PDF 库."""
    data = pathlib.Path(path).read_bytes()
    return [(float(w), float(h)) for w, h in re.findall(rb"/MediaBox\s*\[\s*[\d.]+\s+[\d.]+\s+([\d.]+)\s+([\d.]+)\s*\]", data)]


def main():
    res, team, data = sys.argv[1], sys.argv[2], sys.argv[3]
    order = []
    draw_table, draw_figure = report.Doc._draw_table, report.Doc._draw_figure

    def table(self, num, *a, **k):
        order.append((len(self.pages) + 1, "表", num))
        return draw_table(self, num, *a, **k)

    def figure(self, num, *a, **k):
        order.append((len(self.pages) + 1, "图", num))
        return draw_figure(self, num, *a, **k)

    report.Doc._draw_table, report.Doc._draw_figure = table, figure
    stages.figures_stage(data, ROOT / "design" / "final.json", ROOT / "design" / "candidates", res, pipeline.Log(pathlib.Path("/tmp/_check_report_log.json")))
    out = "/tmp/_report_check.pdf"
    pages = report_build.build(res, out, team, data, None, None)
    ok = True
    for kind in ("表", "图"):
        nums = [num for _, k, num in order if k == kind]
        good = nums == list(range(1, len(nums) + 1))
        ok = ok and good
        print("%s: 共 %d 个, 页面上按 1..N 顺序出现: %s" % (kind, len(nums), "是" if good else "否 -> %s" % nums))
    sizes = page_sizes(out)
    a4 = len(sizes) == pages and all(abs(w - A4_PT[0]) < 0.5 and abs(h - A4_PT[1]) < 0.5 for w, h in sizes)
    print("页面: %d 页都是 A4 (%.1f × %.1f pt): %s%s" % (pages, A4_PT[0], A4_PT[1], "是" if a4 else "否",
                                                    "" if a4 else " -> %s" % sorted(set((round(w, 1), round(h, 1)) for w, h in sizes))))
    print("页数: %d (上限 25): %s" % (pages, "是" if pages <= 25 else "否"))
    return 0 if ok and a4 and pages <= 25 else 1


if __name__ == "__main__":
    sys.exit(main())
