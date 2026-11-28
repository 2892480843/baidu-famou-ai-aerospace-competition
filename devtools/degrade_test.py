"""降级路径测试: 模拟两道自检都无法执行 (字体自检挂不上渲染器、数字对照抛异常), 一键流程应当照常打包并以 0 退出.

自检的原则是"确实查出问题才拦截"; 没法执行只提示. 评委的机器上 Matplotlib 的版本、有没有 pdftotext 都不确定,
不能因为一道自检让打包失败. 用独立的输出目录, 不动正式的 results/ 与 submission/.

用法: python devtools/degrade_test.py <项目目录> <数据包目录>
"""
import pathlib
import shutil
import sys

root = pathlib.Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root))
from src import glyphs  # noqa: E402
import src.run as run  # noqa: E402


class NoHook(glyphs.Recorder):
    def start(self):
        self._hooked, self._undo = False, []
        return self


def boom(*args, **kwargs):
    raise RuntimeError("模拟: 对照无法执行")


glyphs.Recorder = NoHook
run.numaudit.run = boom
out, sub = root / "results_degrade", root / "submission_degrade"
for d in (out, sub):
    shutil.rmtree(d, ignore_errors=True)
rc = run.main(["--data", sys.argv[2], "--out", str(out), "--submit", str(sub), "--no-tests"])
files = sorted(p.name for p in sub.iterdir()) if sub.is_dir() else []
same = all((out / "submission" / ("%s_XXXX.csv" % n)).is_file() and
           (out / "submission" / ("%s_XXXX.csv" % n)).read_bytes() == (root / "submission" / ("%s_XXXX.csv" % n)).read_bytes()
           for n in ("traj", "orbit", "events", "program")) if files else False
print("降级路径测试: 退出码 %s; 提交目录里的文件 %d 个; 四份 CSV 与正式提交版逐字节相同: %s" % (rc, len(files), same))
sys.exit(0 if rc == 0 and len(files) >= 8 and same else 1)
