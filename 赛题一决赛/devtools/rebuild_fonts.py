"""重建随包的中文字体子集, 并核对没有改动原有的字. 只在改了报告文字或图上的标注、字体覆盖自检报缺字之后运行.

做法: 先在临时目录里生成新子集 -> 与现有子集逐码位比对 (现有的每个字都必须还在, 字形、步进、度量逐个不变, 只允许新增)
-> 比对通过才装进 assets/fonts/, 不通过就不动现有文件.

随包子集只含代码里实际用到的字符 (scripts/build_fonts.py 扫描 src/、scripts/、README.md、run_all.py), 所以新加的文字要重建子集.
原有的字如果变了, 已经逐页核对过的报告渲染就会跟着变, 这一步核对就是为了挡住这种情况.

原始字体 (Noto Sans CJK SC, 思源黑体, 与原子集同一个上游) 默认从 <项目>/.fonts_src/ 读; 那个目录没有时, 按 scripts/build_fonts.py
里的地址下载两个 OTF 放进去. 本脚本直接用到 fontTools (Matplotlib 的依赖), 运行与出报告都不需要它.

用法: python devtools/rebuild_fonts.py [项目目录] [原始字体目录]
"""
import pathlib
import shutil
import subprocess
import sys
import tempfile

SOURCE_FILES = ("NotoSansCJKsc-Regular.otf", "NotoSansCJKsc-Bold.otf")
SUBSET_FILES = ("NotoSansCJKsc-Regular-Subset.otf", "NotoSansCJKsc-Bold-Subset.otf")


def metrics(font):
    """影响排版与渲染的字体级度量: 每米格数、上升与下降、典型度量、字高、字重、族名."""
    head, os2 = font["head"], font["OS/2"]
    return (head.unitsPerEm, font["hhea"].ascent, font["hhea"].descent, os2.sTypoAscender, os2.sTypoDescender, os2.sxHeight, os2.sCapHeight,
            os2.usWeightClass, font["name"].getDebugName(1))


def compare(old_dir, new_dir):
    """旧子集的每个码位都要在新子集里, 且字形 (CFF charstring 字节码) 与步进逐个相同, 字体级度量相同 -> (是否通过, 逐字重的说明)."""
    from fontTools.ttLib import TTFont
    ok, lines = True, []
    for name in SUBSET_FILES:
        old, new = TTFont(str(old_dir / name)), TTFont(str(new_dir / name))
        cmap_old, cmap_new = old.getBestCmap(), new.getBestCmap()
        chars_old = old["CFF "].cff.topDictIndex[0].CharStrings
        chars_new = new["CFF "].cff.topDictIndex[0].CharStrings
        gone = [c for c in cmap_old if c not in cmap_new]
        changed = [c for c in cmap_old if c in cmap_new and (
            chars_old[cmap_old[c]].bytecode != chars_new[cmap_new[c]].bytecode or old["hmtx"][cmap_old[c]] != new["hmtx"][cmap_new[c]])]
        same_metrics = metrics(old) == metrics(new)
        ok = ok and not gone and not changed and same_metrics
        lines.append("%s: 旧 %d 个字, 新 %d 个字 (新增 %d); 旧有而新缺 %d, 字形或步进变了 %d, 字体级度量%s" % (
            name, len(cmap_old), len(cmap_new), len(set(cmap_new) - set(cmap_old)), len(gone), len(changed), "相同" if same_metrics else "不同"))
        if gone or changed:
            lines.append("  码位: " + " ".join("U+%04X" % c for c in sorted(set(gone) | set(changed))[:40]))
    return ok, lines


def main():
    root = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else pathlib.Path(__file__).resolve().parents[1]
    src = pathlib.Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else root / ".fonts_src"
    missing = [name for name in SOURCE_FILES if not (src / name).is_file()]
    if missing:
        raise SystemExit("原始字体目录 %s 里缺少 %s; 请按 scripts/build_fonts.py 里的地址下载后放进去" % (src, "、".join(missing)))
    fonts = root / "assets" / "fonts"
    with tempfile.TemporaryDirectory() as tmp:
        before, new = pathlib.Path(tmp) / "before", pathlib.Path(tmp) / "new"
        shutil.copytree(fonts, before)
        new.mkdir()
        subprocess.check_call([sys.executable, str(root / "scripts" / "build_fonts.py"), str(src), str(new)], stdout=subprocess.DEVNULL)
        ok, lines = compare(before, new)
        print("\n".join(lines))
        if not ok:
            raise SystemExit("比对没有通过: 现有子集里有字变了或丢了, 没有改动 assets/fonts/. 先查清原因 (是不是换了上游字体的版本)")
        for p in new.iterdir():
            shutil.copy(p, fonts / p.name)
    print("已装入 assets/fonts/: 原有的字逐个不变")


if __name__ == "__main__":
    main()
