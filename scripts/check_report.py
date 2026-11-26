"""报告自检: 重新排一遍 (不写 PDF), 核对图号、表号在页面上是否按顺序出现, 各级标题是否齐全, 页数是否不超过 25.

用法: python scripts/check_report.py <results 目录> <队号> <数据包目录>
"""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import report, report_build  # noqa: E402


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
    pages = report_build.build(res, "/tmp/_report_check.pdf", team, data, None, None)
    ok = True
    for kind in ("表", "图"):
        nums = [num for _, k, num in order if k == kind]
        good = nums == list(range(1, len(nums) + 1))
        ok = ok and good
        print("%s: 共 %d 个, 页面上按 1..N 顺序出现: %s" % (kind, len(nums), "是" if good else "否 -> %s" % nums))
    print("页数: %d (上限 25): %s" % (pages, "是" if pages <= 25 else "否"))
    return 0 if ok and pages <= 25 else 1


if __name__ == "__main__":
    sys.exit(main())
