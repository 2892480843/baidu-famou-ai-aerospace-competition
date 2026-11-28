"""降级路径测试: 模拟三道自检都无法执行 (字体自检挂不上渲染器、数字对照抛异常、自适应积分器对拍的脚本加载不了), 一键流程应当照常打包并以 0 退出.

自检的原则是"确实查出问题才拦截"; 没法执行只提示. 评委的机器上 Matplotlib 的版本、有没有 pdftotext 都不确定,
不能因为一道自检让打包失败. 对拍做不了时还应当删掉结果目录里上一轮留下的旧结果 (报告据此如实写"本次没做", 而不是用旧数),
这里事先放一个假的旧结果来核对. 用独立的输出目录, 不动正式的 results/ 与 submission/.

用法: python devtools/degrade_test.py <项目目录> <数据包目录>
"""
import json
import pathlib
import shutil
import sys

root = pathlib.Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root))
from src import glyphs  # noqa: E402
import src.run as run  # noqa: E402
import src.stages as stages  # noqa: E402


class NoHook(glyphs.Recorder):
    def start(self):
        self._hooked, self._undo = False, []
        return self


def boom(*args, **kwargs):
    raise RuntimeError("模拟: 对照无法执行")


def no_script(name):
    raise RuntimeError("模拟: 对拍脚本无法执行")


glyphs.Recorder = NoHook
run.numaudit.run = boom
stages._load_script = no_script
out, sub = root / "results_degrade", root / "submission_degrade"
for d in (out, sub):
    shutil.rmtree(d, ignore_errors=True)
stale = out / "analysis" / "adaptive_replay.json"              # 假的旧结果: 对拍做不了时应当被删掉
stale.parent.mkdir(parents=True)
stale.write_text(json.dumps(dict(stale=True)), encoding="utf-8")
rc = run.main(["--data", sys.argv[2], "--out", str(out), "--submit", str(sub), "--no-tests"])
files = sorted(p.name for p in sub.iterdir()) if sub.is_dir() else []
same = all((out / "submission" / ("%s_XXXX.csv" % n)).is_file() and
           (out / "submission" / ("%s_XXXX.csv" % n)).read_bytes() == (root / "submission" / ("%s_XXXX.csv" % n)).read_bytes()
           for n in ("traj", "orbit", "events", "program")) if files else False
stale_gone = not stale.exists()
log_path = out / "report_text.json"
logged = "".join(t for _, t in json.loads(log_path.read_text(encoding="utf-8"))) if log_path.exists() else ""     # 报告的逐页文字
noted = "本次运行没能完成" in logged                                                   # 报告里如实写明对拍没做
print("降级路径测试: 退出码 %s; 提交目录里的文件 %d 个; 四份 CSV 与正式提交版逐字节相同: %s; 对拍的旧结果已删掉: %s; 报告里写明对拍没做: %s" % (
    rc, len(files), same, stale_gone, noted))
sys.exit(0 if rc == 0 and len(files) >= 8 and same and stale_gone and noted else 1)
