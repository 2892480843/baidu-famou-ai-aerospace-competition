"""排版器自检: 生成一份两页的示例 PDF (标题、段落、公式、三线表、图片), 每页另存 PNG 供目视检查.

用法: python scripts/diag_report.py <输出目录> [<图片 png>]
"""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import report  # noqa: E402


def main():
    out = pathlib.Path(sys.argv[1])
    fam = report.setup_fonts()
    print("字体:", fam)
    doc = report.Doc(out / "diag.pdf", header="排版自检", title="排版自检", png_dir=out / "pages")
    doc.h1("1  排版自检")
    doc.para("这是一段中文正文，用来检查折行、首行缩进与 **粗体**，以及行内公式 $m_{pl}$、$t_{b1}$ 和数字 9943.4 kg 的混排效果。"
             "标点（括号、引号“引号”）不应出现在行首或行尾；English words such as trajectory optimization and SLSQP are kept whole; "
             "较长的英文词组在空格处折行。负载荷提升的来源是重力损失下降，一级动力段、二级一次点火段的重力损失分别下降。")
    doc.para("第二段：不缩进的段落。", indent=False)
    doc.items(["第一条要点，含 $\\Delta v$ 与数字 12345.678；", "第二条要点，稍长一些，用来检查悬挂缩进在折行之后是否仍然对齐，继续写一些文字使它超过一行的宽度再看看效果。"])
    doc.h2("1.1  公式")
    doc.equation(r"$\dfrac{\mathrm{d}\boldsymbol{v}}{\mathrm{d}t}=\dfrac{P\,\boldsymbol{b}+\boldsymbol{A}}{m}+\boldsymbol{g},\quad \dfrac{\mathrm{d}\boldsymbol{r}}{\mathrm{d}t}=\boldsymbol{v},\quad \dfrac{\mathrm{d}m}{\mathrm{d}t}=-\dot m_e(t)$")
    doc.equation(r"$q=\dfrac{1}{2}\rho\,V_{rel}^{2},\qquad \mathrm{Ma}=V_{rel}/a,\qquad \alpha=\arccos(\boldsymbol{b}\cdot\hat{\boldsymbol{v}}_{rel})$")
    doc.table("过程约束峰值与规则限值（示例）", ["约束", "峰值", "限值", "裕度"],
              [["动压", "39.79 kPa", "40 kPa", "+0.52%"], ["跨声速攻角", "2.895°", "3°", "+3.50%"], ["一级轴向过载", "3.979 g", "4 g", "+0.52%"]],
              widths=[0.3, 0.22, 0.2, 0.28], align="lccl", note="裕度 = 1 − 峰值 / 限值。")
    if len(sys.argv) > 2:
        doc.figure(sys.argv[2], "高度 - 速度、高度与速度时间历程（示例图题）", width=report.W_TEXT)
    doc.para("表和图之后的段落。")
    print("页数:", doc.save())


if __name__ == "__main__":
    main()
