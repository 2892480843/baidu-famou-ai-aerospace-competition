# -*- coding: utf-8 -*-
"""验证两个 cmd 文件为纯 ASCII(任何代码页下解析一致)。"""
from pathlib import Path

here = Path(__file__).resolve().parent
ok = True
for name in ("评分界面.cmd", "运行评分.cmd"):
    raw = (here / name).read_bytes()
    non_ascii = [(i, b) for i, b in enumerate(raw) if b > 127]
    status = "纯ASCII" if not non_ascii else f"含 {len(non_ascii)} 个非 ASCII 字节"
    print(f"{name}: {len(raw)} bytes, {status}")
    if non_ascii:
        ok = False
        print("  首个非 ASCII 位置:", non_ascii[:3])
print("PASS" if ok else "FAIL")
