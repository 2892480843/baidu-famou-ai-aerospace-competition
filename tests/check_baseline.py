"""基准弹道回放核验 (验收门 G1) 的命令行入口. 实现在 src/baseline.py.

用法: python tests/check_baseline.py <数据包目录> [输出 json]
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src import baseline  # noqa: E402

if __name__ == "__main__":
    sys.exit(baseline.main(sys.argv[1] if len(sys.argv) > 1 else "../千亿航天/数据包",
                           sys.argv[2] if len(sys.argv) > 2 else "results/baseline_replay.json"))
