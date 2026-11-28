"""赛题一决赛 · 一键运行入口. 用法: python run_all.py --data <数据包目录> --id <队号> [--mode replay|full|verify]

实现见 src/run.py (模块说明里写了三种模式的差别). 入口单独成文件, 是因为多进程 (spawn) 需要一个带 __main__ 保护的顶层脚本.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

for _s in (sys.stdout, sys.stderr):           # 控制台编码 (如 Windows 的 GBK) 里没有的字符用问号代替, 不让一行打印中断整个流程
    if hasattr(_s, "reconfigure"):
        _s.reconfigure(errors="replace")

from src.run import main  # noqa: E402

if __name__ == "__main__":
    sys.exit(main())
