"""生成报告用的中文字体子集: 思源黑体 (Noto Sans CJK SC) 只保留代码里实际用到的字符.

字体许可是 SIL Open Font License 1.1 (见 assets/fonts/OFL.txt), 允许随代码再分发与子集化.
原始字体文件不随代码分发: 需要重新生成时, 先把 FILES 里的两个文件从 URL 下载到某个目录, 再运行本脚本.
运行与出报告都不需要本脚本, 只有改了要渲染的文字 (图上的标注、报告正文) 之后才用得上.
用法: python scripts/build_fonts.py <原始字体目录> [输出目录]
"""
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
URL = "https://github.com/notofonts/noto-cjk/raw/main/Sans/OTF/SimplifiedChinese/"
FILES = ("NotoSansCJKsc-Regular.otf", "NotoSansCJKsc-Bold.otf")


def main():
    src = pathlib.Path(sys.argv[1])
    out = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "assets" / "fonts"
    missing = [name for name in FILES if not (src / name).is_file()]
    if missing:
        raise SystemExit("原始字体目录 %s 里缺少 %s; 请先从 %s 下载" % (src, "、".join(missing), URL))
    out.mkdir(parents=True, exist_ok=True)
    chars = set(chr(c) for c in range(0x20, 0x7F))                    # 可见 ASCII
    for p in list((ROOT / "src").glob("*.py")) + list((ROOT / "scripts").glob("*.py")) + [ROOT / "README.md", ROOT / "run_all.py"]:
        if p.exists():
            chars |= {ch for ch in p.read_text(encoding="utf-8") if ord(ch) > 0x7E}
    listing, part = out / "_glyphs.txt", out / "_subset.tmp"
    try:
        listing.write_text("".join(sorted(chars)), encoding="utf-8")
        for name in FILES:
            dst = out / name.replace(".otf", "-Subset.otf")
            subprocess.check_call([sys.executable, "-m", "fontTools.subset", str(src / name), "--text-file=%s" % listing,
                                   "--output-file=%s" % part, "--layout-features=*", "--no-hinting", "--desubroutinize",
                                   "--name-IDs=1,2,4,6", "--drop-tables+=DSIG"])
            part.replace(dst)                     # 成功后才覆盖旧子集, 失败时留下的是原来那份
            print("%s: %.0f KB" % (dst.name, dst.stat().st_size / 1024))
        print("共 %d 个字符" % len(chars))
    finally:
        for p in (listing, part):
            p.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
