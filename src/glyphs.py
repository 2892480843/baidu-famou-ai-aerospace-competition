"""字体覆盖自检: 收集一次运行里实际画出来的全部文字 (报告用图与报告的每一页), 核对其中的非 ASCII 字符都在随包字体子集里.

随代码附带的中文字体子集只含代码里用到的字符 (scripts/build_fonts.py 生成). 新加的文字里若有子集没有的字, 在装有系统中文字体的机器上
会被悄悄顶替, 看不出来; 换到没有中文字体的机器上就是豆腐块. 一键流程出完报告后调用, 结果写 <结果目录>/glyph_check.json.

收集办法: 给 Matplotlib 两个后端渲染器 (Agg 画 PNG, Pdf 排报告) 的 draw_text 挂一层包装, 记下每个真正被画出来的字符串.
公式 (mathtext) 由 Matplotlib 自带的 STIX 字体渲染, 不核对覆盖, 但其中的非 ASCII 字符同样显示不出来, 一并报出.
"""
from pathlib import Path

FONT_DIR = Path(__file__).resolve().parents[1] / "assets" / "fonts"
FONTS = ("NotoSansCJKsc-Regular-Subset.otf", "NotoSansCJKsc-Bold-Subset.otf")


def coverage():
    """随包两个字重共有的码位集合; 字体文件缺失时返回 None."""
    from matplotlib import ft2font
    cmaps = []
    for name in FONTS:
        if not (FONT_DIR / name).is_file():
            return None
        cmaps.append(set(ft2font.FT2Font(str(FONT_DIR / name)).get_charmap()))
    return cmaps[0] & cmaps[1]


def non_ascii(s):
    return {ch for ch in s if ord(ch) > 0x7E}


def split_math(s):
    """按 $ 拆分一个带行内公式的字符串 -> (公式之外的文字, 公式之内的文字). Matplotlib 把这种混合串整个交给 mathtext,
    其中公式之外的文字仍用正文字体画, 公式之内只用 STIX."""
    parts = s.split("$")
    return "".join(parts[0::2]), "".join(parts[1::2])


class Recorder:
    """挂在渲染器上的文字记录器: start() 开始记录, stop() 恢复渲染器并返回核对结果."""

    def __init__(self):
        self.texts, self.math = set(), set()
        self._undo, self._hooked = [], False

    def start(self):
        import inspect
        from matplotlib.backends import backend_agg, backend_pdf

        def wrap(cls):
            orig = cls.draw_text
            if getattr(orig, "_glyph_recorder", False):   # 已经挂过 (同一个进程里第二次调用)
                return None
            names = frozenset(inspect.signature(orig).parameters)     # 各版本 Matplotlib 的可选参数不同 (mflags / mtext), 原样透传

            def draw_text(self, gc, x, y, s, prop, angle, ismath=False, _orig=orig, _names=names, **extra):
                try:
                    (rec.math if ismath else rec.texts).add(s)
                except Exception:  # noqa: BLE001  记录失败不影响画图
                    pass
                return _orig(self, gc, x, y, s, prop, angle, ismath, **{k: v for k, v in extra.items() if k in _names})

            draw_text._glyph_recorder = True
            cls.draw_text = draw_text
            return cls, orig

        rec = self
        try:                                              # 这两个方法是 Matplotlib 的内部接口: 挂不上就不做核对, 如实报告
            self._undo = [w for w in map(wrap, (backend_agg.RendererAgg, backend_pdf.RendererPdf)) if w]
        except (AttributeError, TypeError, ValueError):
            self._undo = []
        self._hooked = bool(self._undo)
        return self

    def stop(self):
        for cls, orig in self._undo:
            cls.draw_text = orig
        self._undo = []
        return self.report(hooked=self._hooked)

    def report(self, hooked=None):
        cov = coverage()
        plain, formulas = set(self.texts), set()
        for s in self.math:                               # 混合串: 公式之外的文字同样要在随包字体里
            text, math = split_math(s)
            plain.add(text)
            formulas.add(math)
        chars = set()
        for s in plain:
            chars |= non_ascii(s)
        missing = [] if cov is None else [
            dict(char=ch, codepoint="U+%04X" % ord(ch), examples=sorted(s for s in plain if ch in s)[:3]) for ch in sorted(chars) if ord(ch) not in cov]
        math_bad = sorted(s for s in formulas if non_ascii(s))
        hooked = bool(hooked if hooked is not None else self._hooked)
        ran = cov is not None and hooked and bool(self.texts)      # 核对是不是真的做了 (渲染器挂上了、字体文件在、记到了文字)
        return dict(fonts=list(FONTS), covered=0 if cov is None else len(cov), hooked=hooked, ran=ran,
                    strings=len(self.texts) + len(self.math), non_ascii_chars=len(chars),
                    missing=missing, missing_chars="".join(m["char"] for m in missing), math_with_non_ascii=math_bad,
                    ok=ran and not missing and not math_bad)

    def summary(self, audit):
        """一行文字的结论 (控制台与报错信息用)."""
        if not audit["hooked"]:
            return "没能挂上渲染器, 未核对"
        if not audit["covered"]:
            return "随包字体文件缺失"
        if not audit.get("ran"):
            return "没有记录到任何文字, 未核对"
        s = "画出 %d 个字符串, 非 ASCII 字符 %d 个, 随包字体 (%d 个字) 缺 %d 个" % (
            audit["strings"], audit["non_ascii_chars"], audit["covered"], len(audit["missing"]))
        if audit["missing"]:
            s += ": " + audit["missing_chars"]
        if audit["math_with_non_ascii"]:
            s += "; 公式里有非 ASCII 字符 %d 处" % len(audit["math_with_non_ascii"])
        return s
