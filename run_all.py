"""赛题一决赛 · 一键运行入口. 用法: python run_all.py --data <数据包目录> --id <队号> [--mode replay|full|verify]

实现见 src/run.py (模块说明里写了三种模式的差别). 入口单独成文件, 是因为多进程 (spawn) 需要一个带 __main__ 保护的顶层脚本.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from src.run import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
