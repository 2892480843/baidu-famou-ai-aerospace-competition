"""开发侧检查: 重新排一遍报告 (与一键流程同样的内容), 量每个表格单元的文字宽度, 列出超出所在列宽的单元.

表格单元不折行, 超出了就压到旁边的列上, 页面缩略图上不容易看出来 (第三轮通读时表 25 的第一列就是这样漏掉的).
只在这里跑, 不进打包路径: 文字宽度与字体渲染有关, 不能让它在别的机器上拦住打包.

用法: python devtools/table_overflow.py <results 目录> <队号> <数据包目录>
"""
import pathlib
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import report, report_build  # noqa: E402


def main():
    res, team, data = sys.argv[1:4]
    over = []
    draw = report.Doc._draw_table

    def table(self, num, cap_lines, header, rows, widths, size, align, note_lines, h):
        widths = widths or [1.0 / len(header)] * len(header)
        if len(header) != len(widths) or len(align) != len(header) or any(len(r) != len(header) for r in rows):
            over.append((num, 0, 0, "表头 %d 列、列宽 %d 个、对齐 %d 个、各行 %s" % (len(header), len(widths), len(align), sorted({len(r) for r in rows})), 0.0, 0.0))
        for r, row in enumerate([header] + rows):
            for c, cell in enumerate(row):
                if c >= len(widths):
                    continue
                w = sum(self._width(report.Token(t.text, t.bold or r == 0, t.math), size) for t in report.tokenize(str(cell)))   # 与排版器同一套量法
                avail = widths[c] * report.W_TEXT * (1.0 - 2.0 * report.CELL_PAD)   # 单元格两侧各留内边距 (Cell.PAD, 相对单元格宽度)
                if w > avail + 0.005:                              # 留 5 毫英寸, 免得列宽恰好够的单元报成浮点噪声
                    over.append((num, r, c, str(cell), w, avail))
        return draw(self, num, cap_lines, header, rows, widths, size, align, note_lines, h)

    report.Doc._draw_table = table
    with tempfile.TemporaryDirectory() as tmp:
        n = report_build.build(res, str(pathlib.Path(tmp) / "report.pdf"), team, data)
    for num, r, c, cell, w, avail in over:
        print("表 %d 第 %d 行第 %d 列: %-40s 文字宽 %.3f 英寸, 可用 %.3f 英寸, 超出 %.3f" % (num, r, c + 1, cell[:40], w, avail, w - avail))
    print("报告 %d 页; 超出所在列宽 (或行列数不一致) 的单元 %d 个" % (n, len(over)))
    return 1 if over else 0


if __name__ == "__main__":
    sys.exit(main())
