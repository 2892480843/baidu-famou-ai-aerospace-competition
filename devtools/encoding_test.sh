#!/bin/zsh
# 编码模拟测试: Windows 中文系统的控制台与管道常用 GBK, 有些机器的区域设置是 C (ASCII). 在本机模拟这两种环境跑默认方式,
# 看流程会不会因为一行打印、一处解码而中断. 用独立的输出目录, 不动正式的 results/ 与 submission/.
# 用法: zsh devtools/encoding_test.sh <项目目录> <数据包目录>
set -u
ROOT="$1"; DATA="$2"
cd "$ROOT" || exit 2
PY="$ROOT/.venv/bin/python"; [ -x "$PY" ] || PY=python3
OUT="$ROOT/results_enc"; SUB="$ROOT/submission_enc"; LOG="$ROOT/.clean/encoding.log"
rm -rf "$OUT" "$SUB"; mkdir -p "$ROOT/.clean"
echo "== GBK (PYTHONIOENCODING=gbk)"
PYTHONIOENCODING=gbk "$PY" run_all.py --data "$DATA" --out "$OUT" --submit "$SUB" > "$LOG.gbk" 2>&1; RC=$?
echo "  退出码 $RC"; iconv -f GBK -t UTF-8 "$LOG.gbk" 2>/dev/null | grep -n "单元测试\]\|\[报告\]\|\[字体\]\|\[数字对照\]\|完成\|Traceback\|Error" | cut -c1-150 | sed 's/^/  /'
for n in traj orbit events program; do
  if cmp -s "$ROOT/submission/${n}_XXXX.csv" "$OUT/submission/${n}_XXXX.csv"; then echo "  $n CSV: 逐字节相同"; else echo "  $n CSV: **不同**"; fi
done
rm -rf "$OUT" "$SUB"
echo "== C 区域设置 (LC_ALL=C, 不做区域设置转换)"
LC_ALL=C LANG=C PYTHONCOERCECLOCALE=0 "$PY" run_all.py --data "$DATA" --out "$OUT" --submit "$SUB" > "$LOG.c" 2>&1; RC=$?
echo "  退出码 $RC"; grep -n "单元测试\]\|\[报告\]\|\[字体\]\|\[数字对照\]\|完成\|Traceback\|Error" "$LOG.c" | cut -c1-150 | sed 's/^/  /'
for n in traj orbit events program; do
  if cmp -s "$ROOT/submission/${n}_XXXX.csv" "$OUT/submission/${n}_XXXX.csv"; then echo "  $n CSV: 逐字节相同"; else echo "  $n CSV: **不同**"; fi
done
rm -rf "$OUT" "$SUB"
