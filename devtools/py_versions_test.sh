#!/bin/zsh
# 多版本 Python 复测: 对每个版本新建虚拟环境, 只装 requirements.txt, 解压代码包, 用默认方式跑一遍, 再与项目的提交版比对四份 CSV.
# 各版本并行运行. 临时目录在项目的 .clean/py<版本>/ 下 (已 gitignore).
# 用法: zsh py_versions_test.sh <项目目录> <数据包目录> <代码包> 3.10 3.11 ...
set -u
ROOT="$(cd "$1" && pwd)"; DATA="$2"; ZIP="$3"; shift 3     # 路径都转成绝对路径: 子进程会进到解压目录里去跑, 相对路径会找不到
case "$DATA" in /*) ;; *) DATA="$PWD/$DATA";; esac
case "$ZIP" in /*) ;; *) ZIP="$PWD/$ZIP";; esac
cd "$ROOT" || exit 2
for V in "$@"; do
  (
    D="$ROOT/.clean/py$V"; rm -rf "$D"; mkdir -p "$D/unzip"
    uv venv "$D/venv" --python "$V" -q > "$D/install.log" 2>&1
    if ! uv pip install --python "$D/venv/bin/python" -r requirements.txt -q >> "$D/install.log" 2>&1; then   # 装依赖失败 (如网络出错) 要说出来并判失败
      echo "== Python $V: 依赖安装失败 (见 $D/install.log)"; tail -4 "$D/install.log" | cut -c1-200; echo 1 > "$D/status"; exit 1
    fi
    unzip -q "$ZIP" -d "$D/unzip"
    cd "$D/unzip" || exit 2
    START=$(date +%s)
    "$D/venv/bin/python" run_all.py --data "$DATA" > "$D/run.log" 2>&1; RC=$?
    END=$(date +%s); BAD=0; [ $RC -eq 0 ] || BAD=1
    INFO=$("$D/venv/bin/python" -c "import sys, numpy, scipy, matplotlib, pandas; print('Python %s | numpy %s | scipy %s | matplotlib %s | pandas %s' % (sys.version.split()[0], numpy.__version__, scipy.__version__, matplotlib.__version__, pandas.__version__))" 2>&1 | tail -1)
    echo "== Python $V: 退出码 $RC, 用时 $((END-START)) s; $INFO"
    if [ $RC -ne 0 ]; then tail -12 "$D/run.log" | cut -c1-200; fi
    grep -n "单元测试\]\|\[报告\]\|\[字体\]\|\[数字对照\]\|Traceback\|Error" "$D/run.log" | cut -c1-170 | sed 's/^/   /'
    cd "$ROOT" || exit 2
    for n in traj orbit events program; do
      if cmp -s "submission/${n}_XXXX.csv" "$D/unzip/results/submission/${n}_XXXX.csv"; then echo "   $n CSV: 逐字节相同"; else echo "   $n CSV: **不同**"; BAD=1; fi
    done
    SAME=0; DIFF=0
    for f in results/figs/report/*.png results/figs/candidates/*.png; do
      if cmp -s "$f" "$D/unzip/$f"; then SAME=$((SAME+1)); else DIFF=$((DIFF+1)); fi
    done
    echo "   报告用图与候选概览图: $SAME 张逐字节相同, $DIFF 张不同"     # 图在不同版本的 Matplotlib 下渲染可能略有差别, 只报不判
    ls "$D/unzip/submission" 2>/dev/null | tr '\n' ' '; echo
    echo $BAD > "$D/status"
  ) > "$ROOT/.clean/py$V.out" 2>&1 &
done
wait
FAIL=0
for V in "$@"; do
  cat "$ROOT/.clean/py$V.out"
  [ "$(cat "$ROOT/.clean/py$V/status" 2>/dev/null)" = "0" ] || { echo "== Python $V: **未通过**"; FAIL=1; }
done
echo "== 结论: $([ "$FAIL" -eq 0 ] && echo "全部通过" || echo "**有版本未通过**")"
exit $FAIL
