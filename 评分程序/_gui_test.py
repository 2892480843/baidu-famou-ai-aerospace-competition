# -*- coding: utf-8 -*-
"""GUI 冒烟测试:无头实例化全部控件 + 自检/评分/整合三个动作的真实运行验证。

不弹窗:动作直接调用 evaluate.main() 走 worker 同款代码路径,验证界面调度与
评测逻辑的接合正确。
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "评分结果"
sys.path.insert(0, str(HERE))


def headless_gui_check():
    """无头方式实例化 App,遍历全部控件并模拟布局。"""
    import tkinter as tk
    sys.modules.pop("gui", None)
    import gui
    root = tk.Tk()
    root.withdraw()
    app = gui.App(root)
    root.update_idletasks()
    # 遍历控件树确认全部构建成功
    count = 0
    stack = [root]
    while stack:
        node = stack.pop()
        for child in node.winfo_children():
            stack.append(child)
            count += 1
    root.destroy()
    return count


TEAM_DIR = HERE.parent / "竞赛结果" / "豪科龙队最终提交(1)" / "豪科龙队最终提交"


def run(args):
    # 固定单队试评,与竞赛结果目录中队伍数量解耦(用户随时可能增删队伍)
    proc = subprocess.run([sys.executable, "-X", "utf8", str(HERE / "evaluate.py"),
                           "--teams", str(TEAM_DIR), *args],
                          capture_output=True, text=True, encoding="utf-8")
    return proc.returncode, proc.stdout


def main():
    failures = []

    def check(name, cond, message):
        mark = "√" if cond else "×"
        print(f"  {mark} {name}: {message}")
        if not cond:
            failures.append(name)

    print("== 1. GUI 无头实例化 ==")
    try:
        widgets = headless_gui_check()
        check("控件树构建", widgets >= 10, f"共 {widgets} 个控件,布局完成")
    except Exception as exc:  # noqa: BLE001
        check("控件树构建", False, f"异常:{exc}")
        return 1

    print("== 2. 自检动作(evaluate.main --selftest) ==")
    code, out = run(["--selftest"])
    check("自检退出码", code == 0, f"code={code}")
    check("自检结论", "全部一致" in out, "官方基准对账全部一致")

    print("== 3. 全量评分动作 ==")
    code, out = run([])
    check("评分退出码", code == 0, f"code={code}")
    check("载荷输出", "9802.38" in out, "豪科龙队载荷 9802.38 kg")
    check("载荷暂记提示", "载荷分暂记" in out, "平时运行按绝对规则暂记并打印口径提示")
    check("模板更新", "人工评分模板已更新" in out, "模板刷新且保留已填")

    print("== 4. 整合动作(--merge 单文件) ==")
    import re
    import zipfile
    import importlib
    ev = importlib.import_module("evaluate")
    template = OUT / ev.TEMPLATE_NAME
    scores = {"参数化与优化算法": "3.5", "损失分解": "2.5"}
    eval_file = HERE / "_gui_merge.xlsx"
    rows = ev.read_template_rows(template)
    with zipfile.ZipFile(template) as zf:
        names = zf.namelist()
        contents = {n: zf.read(n) for n in names}
    sheet = contents["xl/worksheets/sheet1.xml"].decode("utf-8")
    team = "豪科龙队最终提交"
    for i, row in enumerate(rows, start=2):
        if (row.get("队名") or "").strip() == team and (row.get("子项") or "").strip() in scores:
            item = row["子项"].strip()
            sheet, _ = re.subn(
                f'<c r="E{i}" s="(4|19)"(?:/>|>.*?</c>)',
                f'<c r="E{i}" s="\\1"><v>{scores[item]}</v></c>', sheet, count=1)
    contents["xl/worksheets/sheet1.xml"] = sheet.encode("utf-8")
    with zipfile.ZipFile(eval_file, "w", zipfile.ZIP_DEFLATED) as zf:
        for name in names:
            zf.writestr(name, contents[name])
    code, out = run(["--merge", str(eval_file)])
    check("整合退出码", code == 0, f"code={code}")
    check("整合输出", "整合成一张大表" in out, "整合写回主模板")
    check("正式分提示", "最终统计" in out, "--merge 按 5.2 全量归一化出正式载荷分")
    eval_file.unlink()

    # 恢复空白交付状态
    print("== 5. 恢复空白模板 ==")
    (OUT / ev.TEMPLATE_NAME).unlink()
    run([])
    print("   已恢复。")

    print()
    if failures:
        print(f"失败 {len(failures)} 项:{failures}")
        return 1
    print("GUI 链路测试全部通过。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
