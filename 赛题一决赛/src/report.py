"""报告排版: 只用 Matplotlib 把文字、公式、表格和图片排成 A4 的 PDF, 不依赖 Word / LaTeX / pandoc.

每一页是一张 A4 尺寸的 Figure. 内容 (标题、段落、公式、表格、图、题注) 从上往下流式放置, 放不下就换页.
文字宽度用渲染器实测后折行: 中文按字折行, 西文尽量在空格处折, 行首不出现收尾类标点.
表格单元不折行: 某一列最宽的文字放不下时, 从有余量的列里匀宽度过来 (总宽不变).
段落里可以用 **粗体** 与 $行内公式$ (Matplotlib 的 mathtext).

字体: 优先用随代码附带的开源中文字体 (assets/fonts, 思源黑体, SIL OFL 许可), 其次按常见系统中文字体回退.
公式用 Matplotlib 自带的 STIX 字体, 不依赖系统.
"""
import logging
import re
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.font_manager import FontProperties, fontManager  # noqa: E402

from .glyphs import FONT_DIR, FONTS  # noqa: E402

A4 = (8.268, 11.693)                       # inch
ML, MR, MT, MB = 0.82, 0.72, 0.80, 0.72    # 页边距 (inch)
HEAD = "0.42"                              # 页眉页脚位置 (自页底, inch)
W_TEXT = A4[0] - ML - MR                   # 正文宽 (inch) = 6.728 ≈ 17.1 cm
HALF = 0.5 * (W_TEXT - 0.16)               # 半宽图 (并排两图时每张的宽度, inch)
BUNDLED = ["Noto Sans CJK SC"]             # 随代码附带的字体族名
FALLBACK = ["PingFang SC", "Heiti SC", "Songti SC", "Microsoft YaHei", "SimHei", "SimSun", "Noto Sans CJK SC",
            "Source Han Sans SC", "WenQuanYi Micro Hei", "Droid Sans Fallback", "Arial Unicode MS", "DejaVu Sans"]
CLOSE = "，。、；：？！）》」』”’%℃…—～)"     # 不能出现在行首
OPEN = "（《「『“‘("                          # 不能出现在行尾 (西文括号跟住后面的内容)
DARK = "#0b3d6e"
CAP_LEAD = 9.0 * 1.5 / 72.0                  # 表题每行的行高 (inch): 9 pt 字, 1.5 倍行距
CELL_PAD = 0.05                              # 表格单元两侧的内边距 (相对单元格宽度的比例)


def _quiet_font_log():
    """滤掉"回退字体没有粗体字重"的提示: 回退字体只在随包字体缺字时才轮得到, 这条提示只是噪声 (系统里每装一种中文字体就刷三行);
    真正缺字时 Matplotlib 另有 "Glyph ... missing from font(s)" 警告, 不受影响."""
    logger = logging.getLogger("matplotlib.font_manager")
    if not any(isinstance(flt, _WeightNoise) for flt in logger.filters):
        logger.addFilter(_WeightNoise())


class _WeightNoise(logging.Filter):
    def filter(self, record):
        return not record.getMessage().startswith("findfont: Failed to find font weight")


def setup_fonts(font_dir=None):
    """登记随代码附带的字体 (如果有) 并设置全局字体. 返回实际使用的首选字体族名."""
    _quiet_font_log()
    font_dir = Path(font_dir) if font_dir else Path(__file__).resolve().parents[1] / "assets" / "fonts"
    bundled = set()
    if font_dir.is_dir():
        for p in sorted(font_dir.glob("*.otf")) + sorted(font_dir.glob("*.ttf")):
            try:
                fontManager.addfont(str(p))
                bundled.add(str(p.resolve()))
            except Exception:  # noqa: BLE001
                pass
        if bundled:                             # 系统里装有同名字体时, 这几个族名只认随包的文件 (渲染不依赖机器)
            fontManager.ttflist = [f for f in fontManager.ttflist
                                   if f.name not in BUNDLED or str(Path(f.fname).resolve()) in bundled]
    have = {f.name for f in fontManager.ttflist}
    family = [f for f in BUNDLED + FALLBACK if f in have] or ["DejaVu Sans"]
    matplotlib.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": family, "axes.unicode_minus": False,
        "mathtext.fontset": "stix", "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 110,
    })
    return family[0]


def _pdf_font_files(directory):
    """Matplotlib 的 PDF 后端按 TrueType 嵌入字体。将随包字体的 CFF 轮廓转换为 TrueType，保留字宽和字符映射。"""
    from fontTools.fontBuilder import FontBuilder
    from fontTools.pens.cu2quPen import Cu2QuPen
    from fontTools.pens.ttGlyphPen import TTGlyphPen
    from fontTools.ttLib import TTFont

    files = {}
    for name in FONTS:
        source = FONT_DIR / name
        if not source.is_file():
            continue
        target = Path(directory) / source.with_suffix(".ttf").name
        with TTFont(source, recalcTimestamp=False) as font:
            outlines = font.getGlyphSet()
            glyphs = {}
            for glyph_name in font.getGlyphOrder():
                pen = TTGlyphPen(None)
                outlines[glyph_name].draw(Cu2QuPen(pen, max_err=1.0, reverse_direction=True))
                glyphs[glyph_name] = pen.glyph()
            builder = FontBuilder(font=font)
            builder.isTTF = True
            builder.setupGlyf(glyphs)
            builder.setupMaxp()
            del font["CFF "]
            if "VORG" in font:
                del font["VORG"]
            font.sfntVersion = "\x00\x01\x00\x00"
            font.save(target)
        files[source.resolve()] = target
    return files


class Token:
    __slots__ = ("text", "bold", "math", "kind", "w")

    def __init__(self, text, bold=False, math=False, kind="cjk"):
        self.text, self.bold, self.math, self.kind, self.w = text, bold, math, kind, 0.0


def tokenize(text):
    """把一段文字切成不可再分的片段: 中文单字、西文单词 / 数字、空格、$公式$."""
    tokens, i, bold = [], 0, False
    word = re.compile(r"[A-Za-z0-9_\-+./%×°^]+")
    while i < len(text):
        if text.startswith("**", i):
            bold = not bold
            i += 2
        elif text[i] == "$":
            j = text.index("$", i + 1)
            tokens.append(Token(text[i:j + 1], bold, True, "word"))
            i = j + 1
        elif text[i] == " ":
            tokens.append(Token(" ", bold, False, "space"))
            i += 1
        else:
            m = word.match(text, i) if ord(text[i]) < 0x3000 else None
            if m and not (text[i] == "-" and i + 1 < len(text) and text[i + 1] == "-"):
                tokens.append(Token(m.group(0), bold, False, "word"))
                i = m.end()
            else:
                ch = text[i]
                tokens.append(Token(ch, bold, False, "close" if ch in CLOSE else "open" if ch in OPEN else "cjk"))
                i += 1
    return tokens


_FONTS_READY = False


class Doc:
    """一份流式排版的文档. 纵坐标 y 一律自页顶向下量 (inch)."""

    def __init__(self, path, header="", title="", png_dir=None, log=None):
        global _FONTS_READY
        if not _FONTS_READY:                        # 字体只登记一次 (出图模块 plots.setup 也会登记, 重复登记无害)
            setup_fonts()
            _FONTS_READY = True
        self.path, self.header, self.title = Path(path), header, title
        self.png_dir = Path(png_dir) if png_dir else None       # 给出时每一页另存一张 PNG (检查排版用)
        self.log = log                               # 给出时是一个列表: 逐条记下 (页码, 文字), 正文每行与表格的每个单元各一条 (数字对照用)
        self.pages, self.fig, self.y = [], None, MT
        self.n_fig = self.n_tab = self.n_eq = 0
        self.pending = []                           # 放不下、排到后面页首的图表: (估计高度, 绘制函数, "表" 或 "图")
        self.head = []                              # 待画的标题 [(文字, 级别)]: 等后面的内容确定落在哪一页再按顺序画
        self.new_page()

    # ------------------------------------------------------------ 页
    def new_page(self):
        self._finish_page()
        self.fig = plt.figure(figsize=A4)
        self.y = MT
        self.renderer = self.fig.canvas.get_renderer()
        while self.pending and (self.y <= MT + 1e-9 or self.room >= self.pending[0][0]):
            self.pending.pop(0)[1]()                # 页首先放排队的图表 (编号按插入时的顺序)

    def page_break(self):
        self._place_head()
        self.flush()
        self.new_page()

    def defer(self, kind, need, draw):
        """图表放不下时排队 (排到下一页页首), 返回 True; 同一类图表已有排队的, 自己也排队, 保证表号、图号在页面上按顺序出现."""
        if any(p[2] == kind for p in self.pending) or (self.y > MT + 1e-9 and self.room < need):
            self.pending.append((need, draw, kind))
            return True
        return False

    def flush(self):
        """把排队的图表放下来: 本页还放得下就接着放, 放不下就另起一页 (排在页首)."""
        while self.pending:
            if self.y > MT + 1e-9 and self.room < self.pending[0][0]:
                self.new_page()
            else:
                self.pending.pop(0)[1]()

    def _finish_page(self):
        if self.fig is None:
            return
        n = len(self.pages) + 1
        self.fig.text(ML / A4[0], 0.40 / A4[1], self.header, ha="left", va="bottom", fontsize=7.5, color="0.45")
        self.fig.text((A4[0] - MR) / A4[0], 0.40 / A4[1], "第 %d 页" % n, ha="right", va="bottom", fontsize=8.0, color="0.3")
        if self.png_dir is not None:
            self.png_dir.mkdir(parents=True, exist_ok=True)
            self.fig.savefig(self.png_dir / ("page_%02d.png" % n), dpi=100, bbox_inches=self.fig.bbox_inches)
        self.pages.append(self.fig)

    def save(self):
        """写出 PDF, 返回页数 (还排着队的图表另起一页放完). 每一页都是完整的 A4 (显式用整页画布, 不受 savefig.bbox 设置的影响)."""
        while self.pending:
            self.new_page()
        self._finish_page()
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory() as directory, ExitStack() as restore:
            fonts = _pdf_font_files(directory)
            if fonts:
                # PDF 的正文和公式内文字都通过字体管理器找字体，在输出期间统一使用 TrueType 版本。
                registered = fontManager.ttflist
                fontManager.ttflist = [entry for entry in registered if Path(entry.fname).resolve() not in fonts]
                restore.callback(fontManager._findfont_cached.cache_clear)
                restore.callback(setattr, fontManager, "ttflist", registered)
                for target in fonts.values():
                    fontManager.addfont(str(target))
            with PdfPages(str(self.path), metadata=dict(Title=self.title, Creator="Matplotlib")) as pdf:
                for f in self.pages:
                    pdf.savefig(f, bbox_inches=f.bbox_inches)
        n = len(self.pages)
        plt.close("all")
        return n

    @property
    def room(self):
        return A4[1] - MB - self.y

    def ensure(self, height):
        """剩下的高度不够就换页 (页首不放空页; 比一整页还高的内容不换页, 原地放)."""
        if self.y > MT + 1e-9 and self.room < height <= A4[1] - MT - MB:
            self.new_page()

    # ------------------------------------------------------------ 度量
    def _prop(self, size, bold=False):
        return FontProperties(family=matplotlib.rcParams["font.sans-serif"], weight="bold" if bold else "normal", size=size)

    def _width(self, tok, size):
        if not tok.w:
            tok.w = self.renderer.get_text_width_height_descent(tok.text, self._prop(size, tok.bold), tok.math)[0] / self.fig.dpi
        return tok.w

    def _layout(self, text, size, width, first_width=None, *, bold=False):
        """折行 -> [(行内各片段, 行宽)], 并给片段填上实测宽度. first_width: 首行可用宽 (比其余行少一个缩进)."""
        tokens = tokenize(text)
        for t in tokens:
            t.bold = t.bold or bold
            self._width(t, size)
        lines, cur, w = [], [], 0.0
        limit = width if first_width is None else first_width
        for t in tokens:
            if t.kind == "space" and not cur:
                continue
            if cur and w + t.w > limit and t.kind != "close":
                while cur and cur[-1].kind == "space":          # 行尾空格去掉
                    w -= cur.pop().w
                carry = []
                if cur and cur[-1].kind == "open":              # 行尾不留开括号 / 开引号: 带到下一行
                    o = cur.pop()
                    w -= o.w
                    carry = [o]
                lines.append((cur, w))
                cur, w, limit = list(carry), sum(o.w for o in carry), width
                if t.kind == "space":
                    continue
            cur.append(t)
            w += t.w
        while cur and cur[-1].kind == "space":
            w -= cur.pop().w
        if cur:
            lines.append((cur, w))
        return lines or [([], 0.0)]

    def _text(self, x, y, s, size, bold=False, color="k", ha="left"):
        if self.log is not None:
            self.log.append((len(self.pages) + 1, s))
        self._raw(x, y, s, size, bold, color, ha)

    def _raw(self, x, y, s, size, bold, color, ha="left"):
        self.fig.text(x / A4[0], 1.0 - y / A4[1], s, fontproperties=self._prop(size, bold), color=color, va="top", ha=ha)

    def _draw_line(self, toks, x, y, size, color="k"):
        if self.log is not None:                           # 一行文字记成一条 (逐片记的话, 汉字之间会隔开, 短语搜不到)
            self.log.append((len(self.pages) + 1, "".join(t.text for t in toks)))
        for t in toks:
            self._raw(x, y, t.text, size, t.bold, color)
            x += t.w

    # ------------------------------------------------------------ 文字
    def h1(self, text):
        """一级标题. 不立刻画: 等后面的内容确定落在哪一页之后再画, 标题不会孤零零留在页尾."""
        self.head.append((text, 1))

    def h2(self, text):
        self.head.append((text, 2))

    def _head_h(self):
        """待画的标题 (可以连着两级, 含第一项上方的间距) 要占的高度."""
        if not self.head:
            return 0.0
        first = self.head[0][1]
        return sum(0.41 if lv == 1 else 0.27 for _, lv in self.head) + (0.14 if first == 1 else 0.05) * (self.y > MT + 1e-9)

    def _place_head(self):
        heads, self.head = self.head, []
        for k, (text, level) in enumerate(heads):
            if k == 0 and self.y > MT + 1e-9:
                self.y += 0.14 if level == 1 else 0.05
            if level == 1:
                self._text(ML, self.y, text, 14.5, True, DARK)
                self.y += 0.30
                self.fig.add_artist(plt.Line2D([ML / A4[0], (A4[0] - MR) / A4[0]], [1.0 - self.y / A4[1]] * 2, color=DARK, lw=0.9))
                self.y += 0.11
            else:
                self._text(ML, self.y, text, 11.5, True, DARK)
                self.y += 0.27

    def para(self, text, size=10.0, indent=True, width=W_TEXT, lead=1.62, after=0.07, color="k", align="left", bold=False):
        """一段文字. indent: 首行缩进两个字; bold: 整段粗体 (段内的 **标记** 仍然有效)."""
        ind = 2.0 * size / 72.0 if indent else 0.0
        lines = self._layout(text, size, width, width - ind)
        lh = size * lead / 72.0
        self.ensure(self._head_h() + 2.0 * lh)        # 标题下面至少跟上两行
        self._place_head()
        for k, (toks, w) in enumerate(lines):
            self.ensure(lh)
            dx = ind if k == 0 else 0.0
            if align == "center":
                dx = 0.5 * (width - w)
            for t in toks:
                t.bold = t.bold or bold
            self._draw_line(toks, ML + dx, self.y, size, color)
            self.y += lh
        self.y += after

    def rule(self, color="0.6", lw=0.6, after=0.08):
        self.fig.add_artist(plt.Line2D([ML / A4[0], (A4[0] - MR) / A4[0]], [1.0 - self.y / A4[1]] * 2, color=color, lw=lw))
        self.y += after

    def items(self, entries, size=10.0, lead=1.55, after=0.02, numbered=False):
        """条目: 悬挂缩进. entries 为字符串列表 (或 (标记, 文本) 列表)."""
        for k, entry in enumerate(entries):
            mark, text = entry if isinstance(entry, (tuple, list)) else (("%d." % (k + 1)) if numbered else "•", entry)
            lines = self._layout(text, size, W_TEXT - 0.30)
            lh = size * lead / 72.0
            self.ensure(self._head_h() + 2.0 * lh)
            self._place_head()
            for j, (toks, w) in enumerate(lines):
                self.ensure(lh)
                if j == 0:
                    self._text(ML + 0.02, self.y, mark, size)
                self._draw_line(toks, ML + 0.30, self.y, size)
                self.y += lh
            self.y += after

    def spacer(self, h=0.08):
        self.y += h

    def note(self, text, size=8.5, after=0.06):
        """小一号的说明文字 (如表注、申报事项)."""
        lines = self._layout(text, size, W_TEXT)
        lh = size * 1.5 / 72.0
        for toks, w in lines:
            self.ensure(lh)
            self._draw_line(toks, ML, self.y, size, "0.2")
            self.y += lh
        self.y += after

    # ------------------------------------------------------------ 公式
    def equation(self, mathtext, size=10.5):
        """独立成行、居中的公式, 右侧带编号. mathtext 形如 r"$\\dot{r} = v$"."""
        w, h, _ = self.renderer.get_text_width_height_descent(mathtext, FontProperties(size=size), True)
        h = h / self.fig.dpi
        self.ensure(self._head_h() + h + 0.18)
        self._place_head()
        y = self.y + 0.09 + 0.5 * h
        self.fig.text(0.5 * (ML + A4[0] - MR) / A4[0], 1.0 - y / A4[1], mathtext, fontsize=size, va="center", ha="center")
        self.n_eq += 1
        self.fig.text((A4[0] - MR) / A4[0], 1.0 - y / A4[1], "(%d)" % self.n_eq, fontsize=size, va="center", ha="right")
        self.y += h + 0.18

    # ------------------------------------------------------------ 表
    def _fit_widths(self, header, rows, widths, size):
        """列宽自适应 -> 调整后的各列宽 (占正文宽的比例). 每列不小于该列最宽的文字 (表头按粗体量) 加内边距; 不够的部分从各列的余量里按比例匀出来,
        总宽不变. 都放得下时原样返回; 怎么匀都不够时 (各列文字总宽超过正文宽) 按需要的比例分配, 并打印提示."""
        widths = list(widths or [1.0 / len(header)] * len(header))
        if len(widths) != len(header):
            return widths
        need = []
        for c in range(len(widths)):
            wmax = 0.0
            for r, row in enumerate([header] + rows):
                if c < len(row):                       # 一个单元的宽度是它各个片段宽度之和 (公式按渲染后的宽度算)
                    wmax = max(wmax, sum(self._width(Token(t.text, t.bold or r == 0, t.math), size) for t in tokenize(str(row[c]))))
            need.append(wmax / (1.0 - 2.0 * CELL_PAD) / W_TEXT)
        short = [max(0.0, n - w) for n, w in zip(need, widths)]
        if not any(short):
            return widths
        slack = [max(0.0, w - n) for n, w in zip(need, widths)]
        total = sum(short)
        if total > sum(slack) + 1e-9:
            print("提示: 表 %d 各列的文字总宽超过正文宽度, 列宽按需要的比例分配 (文字会略挤出各自的列): %s" % (self.n_tab + 1, header), flush=True)
            return [n / sum(need) for n in need]
        return [w + sh - sl * total / sum(slack) for n, w, sh, sl in zip(need, widths, short, slack)]

    def table(self, caption, header, rows, widths=None, size=8.0, align=None, note=None):
        """三线表: 表题在上, 注在下. widths 为各列宽 (占正文宽的比例, 缺省均分); align 为各列对齐方式 (l / c / r).

        本页放不下时排到下一页页首, 后面的正文接着排; 同类的表还有排队的时自己也排队, 所以表号在页面上始终按顺序出现.
        紧跟在标题后面的表不往后排, 而是连同标题一起换页.
        """
        n = len(rows) + 1
        h = n * (size * 2.0 / 72.0) + 0.02
        note_lines = self._layout("注：" + note, 7.5, W_TEXT) if note else []
        cap_lines = self._layout("表 %d  %s" % (self.n_tab + 1, caption), 9.0, W_TEXT, bold=True)
        widths = self._fit_widths(header, rows, widths, size)       # 单元不折行: 放不下文字的列从有余量的列里匀宽度
        need = len(cap_lines) * CAP_LEAD + h + 0.03 + len(note_lines) * 7.5 * 1.5 / 72.0 + (0.08 if note else 0.10)
        self.n_tab += 1
        draw = lambda num=self.n_tab, caps=cap_lines: self._draw_table(num, caps, header, rows, widths, size, align, note_lines, h)  # noqa: E731
        if self.head:                                # 紧跟标题的表不往后排; 同类图表还有排队的, 先把它们放下
            if any(p[2] == "表" for p in self.pending):
                self.flush()
            if self.y > MT + 1e-9 and self.room < need + self._head_h():
                self.new_page()
        elif self.defer("表", need, draw):
            return
        self._place_head()
        self._draw_table(self.n_tab, cap_lines, header, rows, widths, size, align, note_lines, h)

    def _draw_table(self, num, cap_lines, header, rows, widths, size, align, note_lines, h):
        if self.log is not None:                            # 表格的单元不是经 _text 画的: 在这里逐格记下
            self.log.extend((len(self.pages) + 1, str(c)) for row in [header] + rows for c in row)
        for toks, w in cap_lines:                          # 表题 (粗体), 逐行画
            self._draw_line(toks, ML, self.y, 9.0)
            self.y += CAP_LEAD
        self.y += 0.03
        n = len(rows) + 1
        ax = self.fig.add_axes([ML / A4[0], 1.0 - (self.y + h) / A4[1], W_TEXT / A4[0], h / A4[1]])
        ax.axis("off")
        align = align or "c" * len(header)
        tb = ax.table(cellText=[[str(c) for c in r] for r in rows], colLabels=header, colWidths=widths or [1.0 / len(header)] * len(header),
                      loc="upper center", bbox=[0.0, 0.0, 1.0, 1.0])
        tb.auto_set_font_size(False)
        tb.set_fontsize(size)
        for (r, c), cell in tb.get_celld().items():
            cell.set_edgecolor("0.2")
            cell.set_linewidth(0.8)
            cell.visible_edges = "BT" if r == 0 else ("B" if r == n - 1 else "")
            col = c if 0 <= c < len(header) else c + 1            # 旧版本 Matplotlib 的表体列号从 -1 起算
            ha = {"l": "left", "c": "center", "r": "right"}[align[col]]
            cell.set_text_props(ha=ha)
            cell._loc = ha
            cell.PAD = CELL_PAD
            if r == 0:
                cell.get_text().set_fontweight("bold")
                cell.set_facecolor("#eaf1f8")
        self.y += h + 0.03
        for toks, w in note_lines:
            self._draw_line(toks, ML, self.y, 7.5, "0.2")
            self.y += 7.5 * 1.5 / 72.0
        self.y += 0.08 if note_lines else 0.10

    # ------------------------------------------------------------ 图
    def figure(self, path, caption, width=W_TEXT, size_cap=9.0):
        """插入图片 (按宽度等比缩放), 图题在下、居中. 排队规则同 table: 本页放不下就排到下一页页首; 紧跟在标题后面的图连同标题一起换页."""
        img = mpimg.imread(str(path))
        h = width * img.shape[0] / img.shape[1]
        self.n_fig += 1
        need = h + 0.03 + len(self._layout("图 %d  %s" % (self.n_fig, caption), size_cap, W_TEXT)) * size_cap * 1.45 / 72.0 + 0.10
        draw = lambda num=self.n_fig: self._draw_figure(num, path, caption, width, size_cap, h)  # noqa: E731
        if self.head:
            if any(p[2] == "图" for p in self.pending):
                self.flush()
            if self.y > MT + 1e-9 and self.room < need + self._head_h():
                self.new_page()
        elif self.defer("图", need, draw):
            return
        self._place_head()
        self._draw_figure(self.n_fig, path, caption, width, size_cap, h)

    def _draw_figure(self, num, path, caption, width, size_cap, h):
        x = ML + 0.5 * (W_TEXT - width)
        ax = self.fig.add_axes([x / A4[0], 1.0 - (self.y + h) / A4[1], width / A4[0], h / A4[1]])
        ax.imshow(mpimg.imread(str(path)), interpolation="lanczos")
        ax.axis("off")
        self.y += h + 0.03
        for toks, w in self._layout("图 %d  %s" % (num, caption), size_cap, W_TEXT):
            self._draw_line(toks, ML + 0.5 * (W_TEXT - w), self.y, size_cap)
            self.y += size_cap * 1.45 / 72.0
        self.y += 0.10
