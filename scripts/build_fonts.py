"""生成报告用的中文字体子集: 思源黑体 (Noto Sans CJK SC) 只保留代码里实际用到的字符.

字体许可是 SIL Open Font License 1.1 (见 assets/fonts/OFL.txt), 允许随代码再分发与子集化.
原始字体文件不随代码分发: 需要重新生成时先下载 (见 README), 再运行本脚本.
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
    out.mkdir(parents=True, exist_ok=True)
    chars = set(chr(c) for c in range(0x20, 0x7F))                    # 可见 ASCII
    for p in list((ROOT / "src").glob("*.py")) + list((ROOT / "scripts").glob("*.py")) + [ROOT / "README.md", ROOT / "run_all.py"]:
        if p.exists():
            chars |= {ch for ch in p.read_text(encoding="utf-8") if ord(ch) > 0x7E}
    text = "".join(sorted(chars))
    listing = out / "_glyphs.txt"
    listing.write_text(text, encoding="utf-8")
    for name in FILES:
        dst = out / name.replace(".otf", "-Subset.otf")
        subprocess.check_call([sys.executable, "-m", "fontTools.subset", str(src / name), "--text-file=%s" % listing,
                               "--output-file=%s" % dst, "--layout-features=*", "--no-hinting", "--desubroutinize",
                               "--name-IDs=1,2,4,6", "--drop-tables+=DSIG"])
        print("%s: %.0f KB" % (dst.name, dst.stat().st_size / 1024))
    listing.unlink()
    print("共 %d 个字符" % len(chars))


if __name__ == "__main__":
    main()
