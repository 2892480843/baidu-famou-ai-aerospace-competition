#!/bin/zsh
# 干净环境复现测试 (最终验收): 新建虚拟环境, 只装 requirements.txt, 解压提交目录里的代码包, 用一条命令 (默认方式) 重新生成全部交付物,
# 再与项目里的提交版逐项比对. 临时目录在项目的 .clean/ 下 (已 gitignore), 测完保留供查看, 下次运行先清掉.
# 用法: zsh clean_env_test.sh <项目目录> <数据包目录>
set -u
ROOT="$1"; DATA="$2"
CLEAN="$ROOT/.clean"; OUT="$CLEAN/unzip"; LOG="$CLEAN/run.log"
rm -rf "$CLEAN"; mkdir -p "$OUT"
cd "$ROOT" || exit 2
echo "== 1. 新建虚拟环境并安装依赖清单"
uv venv "$CLEAN/venv" --python 3.12 -q 2>&1 | tail -2
uv pip install --python "$CLEAN/venv/bin/python" -r requirements.txt -q 2>&1 | tail -3
"$CLEAN/venv/bin/python" -c "import sys, numpy, scipy, matplotlib, pandas; print('Python', sys.version.split()[0], '| numpy', numpy.__version__, '| scipy', scipy.__version__, '| matplotlib', matplotlib.__version__, '| pandas', pandas.__version__)"
"$CLEAN/venv/bin/python" -m pip list 2>/dev/null | wc -l | xargs echo "环境里的包数 (含 pip):"
echo "== 2. 解压代码包"
unzip -q "$ROOT/submission/code_XXXX.zip" -d "$OUT"
ls "$OUT" | tr '\n' ' '; echo
echo "== 3. 一条命令 (默认方式, 带页面图), 计时"
cd "$OUT" || exit 2
START=$(date +%s)
"$CLEAN/venv/bin/python" run_all.py --data "$DATA" --png > "$LOG" 2>&1; RC=$?
END=$(date +%s)
echo "退出码 $RC, 用时 $((END-START)) s ($(( (END-START)/60 )) 分 $(( (END-START)%60 )) 秒)"
grep -n "单元测试\]\|\[报告\]\|\[字体\]\|\[数字对照\]\|完成\|中断\|注意:" "$LOG" | cut -c1-200
echo "== 4. 与提交版比对 (任何一处不同都以非零状态退出)"
cd "$ROOT" || exit 2
FAIL=0
for n in traj orbit events program; do
  if cmp -s "submission/${n}_XXXX.csv" "$OUT/results/submission/${n}_XXXX.csv"; then echo "  $n CSV: 逐字节相同"; else echo "  $n CSV: **不同**"; FAIL=1; fi
done
# 报告: 页数, 以及逐页页面图是否逐字节相同 (PDF 带生成时间, 不比 PDF 本身)
A=$(pdfinfo submission/report_XXXX.pdf 2>/dev/null | awk '/^Pages:/{print $2}'); B=$(pdfinfo "$OUT/results/submission/report_XXXX.pdf" 2>/dev/null | awk '/^Pages:/{print $2}')
echo "  报告页数: 提交版 $A, 干净环境 $B"
SAME=0; DIFF=0
for f in results/figs/pages/page_*.png; do
  b="$OUT/results/figs/pages/$(basename $f)"
  if cmp -s "$f" "$b"; then SAME=$((SAME+1)); else DIFF=$((DIFF+1)); echo "    页面图不同: $(basename $f)"; fi
done
echo "  报告页面图: $SAME 页逐字节相同, $DIFF 页不同"; [ "$A" = "$B" ] && [ "$DIFF" -eq 0 ] || FAIL=1
# 图表包: 逐个条目比对内容
SAME=0; DIFF=0
for f in results/figs/report/*.png results/figs/candidates/*.png; do
  b="$OUT/$f"
  if cmp -s "$f" "$b"; then SAME=$((SAME+1)); else DIFF=$((DIFF+1)); echo "    图不同: $f"; fi
done
echo "  报告用图与候选概览图: $SAME 张逐字节相同, $DIFF 张不同"; [ "$DIFF" -eq 0 ] || FAIL=1
# 交付的两个压缩包: 逐个条目比对 (图表包必须完全相同; 代码包只允许差文档). 第三轮出过一次事: 改了图名之后, 结果目录里
# 留着的两张旧图被打进了图表包, 散图比对只报成 "2 张不同", 这里以前也不看退出码
echo "  压缩包逐条目比对:"
"$CLEAN/venv/bin/python" - "$ROOT" "$OUT" <<'PY'
import sys, zipfile
from pathlib import Path
root, out, bad = Path(sys.argv[1]), Path(sys.argv[2]), False
for name, ignore in (("figs_XXXX.zip", ()), ("code_XXXX.zip", ("README.md", "决策记录.md", "AI协作日志.md"))):
    a, b = zipfile.ZipFile(root / "submission" / name), zipfile.ZipFile(out / "submission" / name)
    na, nb = set(a.namelist()), set(b.namelist())
    diff = sorted(n for n in na & nb if n not in ignore and a.read(n) != b.read(n))
    ok = na == nb and not diff
    bad = bad or not ok
    print("    %s: 提交版 %d 个条目, 干净环境 %d 个; 只在一边有的 %s; 内容不同 %s -> %s" % (
        name, len(na), len(nb), sorted(na ^ nb), diff, "相同" if ok else "**不同**"))
sys.exit(1 if bad else 0)
PY
[ $? -eq 0 ] || FAIL=1
echo "== 5. 干净环境里单独跑独立校验器"
(cd "$OUT" && "$CLEAN/venv/bin/python" verify.py --data "$DATA" --dir results/submission --id XXXX 2>/dev/null | tail -1; echo "  verify.py 退出码 ${pipestatus[1]}"; [ "${pipestatus[1]}" -eq 0 ] || exit 1) || FAIL=1
echo "== 结论: $([ "$FAIL" -eq 0 ] && echo "通过, 与提交版逐项相同" || echo "**有不同, 见上面**")"
exit $FAIL
