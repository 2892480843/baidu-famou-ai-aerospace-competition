"""把两次优化运行目录里的结果整理成 design/ 存档 (交付前做一次): 可复现性证据与差分进化结果.

用法: python scripts/make_archive.py <运行目录 A> <运行目录 B>
"""
import pathlib
import shutil
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src import run, stages  # noqa: E402


def main():
    a, b = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
    ddir = ROOT / "design"
    out = stages.reproducibility(a / "candidates", b / "candidates", ddir / "reproducibility.json",
                                 method="本机两次从零优化 (并行 8 进程) 得到的候选设计逐位比较", kind="two_runs",
                                 machine=run.environment()["处理器"])
    print("可复现性: %d 项, 不一致 %d 项 -> %s" % (out["items"], out["mismatch"], out["differing"]))
    shutil.copy(a / "de_check.json", ddir / "de_check.json")
    print("差分进化结果已拷贝到 design/de_check.json")


if __name__ == "__main__":
    main()
