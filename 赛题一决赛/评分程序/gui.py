# -*- coding: utf-8 -*-
"""火箭弹道竞赛评分程序 - 图形界面(tkinter,纯标准库)。

把 evaluate.py 当作库引用:界面只做调度与展示,评测/合并逻辑完全复用命令行版。
双击「评分界面.cmd」启动;四个动作:
  ① 官方基准自检   ② 全量评分(自动分+生成人工模板)
  ③ 整合人工评分   ④ 打开评分结果目录
"""
from __future__ import annotations

import json
import os
import queue
import subprocess
import sys
import threading
import traceback
import tkinter as tk
import webbrowser
from pathlib import Path
from tkinter import BOTTOM, BOTH, DISABLED, END, HORIZONTAL, LEFT, RIGHT, VERTICAL, Y, N, S, E, W, NE, NW, filedialog, messagebox, ttk
from tkinter import font as tkfont

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import evaluate  # noqa: E402 —— 评测逻辑库

DEFAULT_ROOT = HERE.parent / "竞赛结果"
DEFAULT_OUT = HERE.parent / "评分结果"
# 内置官方数据包默认副本(评分程序\基准数据);勾选「自动查找」时优先使用
BUILTIN_PACK = HERE / "基准数据"
# 上次选择的目录(按用户保存,程序目录搬家不受影响;读写失败时静默用默认路径)
SETTINGS_FILE = (Path(os.environ.get("LOCALAPPDATA") or Path.home())
                 / "火箭弹道竞赛评分程序" / "settings.json")

# 界面字号(要再大/再小只改这里;窗口尺寸与日志行高会同步变化)
UI_FONT_FAMILY = "Microsoft YaHei UI"
UI_FONT_SIZE = 12        # 正文、按钮、日志
UI_SMALL_SIZE = 11       # 副标题、状态栏
UI_TITLE_SIZE = 18       # 顶部主标题
UI_LOG_SPACING = 5       # 日志行距(像素,附加在每行上下)


def load_settings():
    try:
        data = json.loads(SETTINGS_FILE.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def save_settings(data):
    try:
        SETTINGS_FILE.parent.mkdir(parents=True, exist_ok=True)
        SETTINGS_FILE.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    except OSError:
        pass  # 配置写不进去不影响评分,下次启动回到默认路径


class Redirector:
    """把 print 输出重定向到 GUI 日志队列(线程安全)。"""

    def __init__(self, log_queue, original):
        self.queue = log_queue
        self.original = original

    def write(self, text):
        if text.strip():
            self.queue.put(text.rstrip("\n"))
        if self.original:
            try:
                self.original.write(text)
            except Exception:  # noqa: BLE001 —— GUI 模式下无控制台
                pass
        return len(text)

    def flush(self):
        if self.original:
            try:
                self.original.flush()
            except Exception:  # noqa: BLE001
                pass


class App(ttk.Frame):
    def __init__(self, master):
        super().__init__(master, padding=10)
        self.master = master
        self.grid(row=0, column=0, sticky=(N, S, E, W))
        self.log_queue = queue.Queue()
        self.worker = None
        settings = load_settings()
        self.root_dir = Path(settings.get("root") or DEFAULT_ROOT)
        self.out_dir = Path(settings.get("out") or DEFAULT_OUT)
        self.pack_dir = Path(settings["pack"]) if settings.get("pack") else None
        self.build_style()
        self.build_widgets()
        self.after(100, self.poll_log)
        self.log(f"官方输入:{self.root_dir}")
        self.log(f"结果输出:{self.out_dir}")
        self.log("提示:目录可在上方「目录设置」中随时更换,选择后自动记住;各按钮操作互不冲突,可随时重复运行。")
        if not self.root_dir.exists():
            self.log("[警告] 竞赛结果目录不存在,请点击「选择…」重新指定。", "warn")
        else:
            self.check_root_async()

    # ---------- 界面 ----------
    def build_style(self):
        style = ttk.Style(self)
        try:
            if "vista" in style.theme_names():
                style.theme_use("vista")
            elif "clam" in style.theme_names():
                style.theme_use("clam")
        except Exception:  # noqa: BLE001
            pass
        self.apply_fonts(style)
        master = self.master
        master.columnconfigure(0, weight=1)
        master.rowconfigure(0, weight=1)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(3, weight=1)
        master.title("火箭弹道竞赛评分程序")
        master.geometry("1000x760")
        master.minsize(880, 600)

    def apply_fonts(self, style):
        """统一放大界面字体(标题、按钮、日志、状态栏),日志行高随之调整。"""
        for name in ("TkDefaultFont", "TkTextFont", "TkMenuFont", "TkHeadingFont"):
            try:
                tkfont.nametofont(name, root=self.master).configure(
                    family=UI_FONT_FAMILY, size=UI_FONT_SIZE)
            except tk.TclError:
                pass
        style.configure(".", font=(UI_FONT_FAMILY, UI_FONT_SIZE))
        style.configure("TButton", padding=(10, 5))
        style.configure("TLabelframe.Label", font=(UI_FONT_FAMILY, UI_FONT_SIZE, "bold"))

    def build_widgets(self):
        # 顶部:标题与路径
        header = ttk.Frame(self)
        header.grid(row=0, column=0, sticky=(E, W), pady=(0, 8))
        header.columnconfigure(1, weight=1)
        ttk.Label(header, text="火箭弹道竞赛评分程序",
                  font=(UI_FONT_FAMILY, UI_TITLE_SIZE, "bold")).grid(row=0, column=0, sticky=W)
        ttk.Label(header, text="自动复算评分 + 多评委分工整合", foreground="#707070",
                  font=(UI_FONT_FAMILY, UI_SMALL_SIZE)).grid(row=0, column=1, sticky=E)

        # 目录设置:竞赛结果(输入)/ 评分结果(输出)/ 官方数据包 均可自选,选择后自动记住
        paths = ttk.LabelFrame(self, text="目录设置")
        paths.grid(row=1, column=0, sticky=(E, W), pady=(0, 8))
        paths.columnconfigure(1, weight=1)
        self.root_var = tk.StringVar(value=str(self.root_dir))
        self.out_var = tk.StringVar(value=str(self.out_dir))
        self.auto_pack = tk.BooleanVar(value=self.pack_dir is None)
        self.pack_var = tk.StringVar(
            value=str(self.pack_dir) if self.pack_dir else "自动:优先内置「基准数据」")
        ttk.Label(paths, text="竞赛结果(输入):").grid(row=0, column=0, sticky=W, padx=(10, 6), pady=(8, 3))
        ttk.Entry(paths, textvariable=self.root_var, state="readonly").grid(
            row=0, column=1, sticky=(E, W), pady=(8, 3))
        ttk.Button(paths, text="选择…", command=self.choose_root).grid(
            row=0, column=2, padx=10, pady=(8, 3))
        ttk.Label(paths, text="官方数据包:").grid(row=1, column=0, sticky=W, padx=(10, 6), pady=3)
        ttk.Entry(paths, textvariable=self.pack_var, state="readonly").grid(
            row=1, column=1, sticky=(E, W), pady=3)
        ttk.Button(paths, text="选择…", command=self.choose_pack).grid(
            row=1, column=2, padx=10, pady=3)
        ttk.Checkbutton(paths, text="自动查找", variable=self.auto_pack,
                        command=self.toggle_auto_pack).grid(row=1, column=3, padx=(0, 10), pady=3)
        ttk.Label(paths, text="评分结果(输出):").grid(row=2, column=0, sticky=W, padx=(10, 6), pady=(3, 8))
        ttk.Entry(paths, textvariable=self.out_var, state="readonly").grid(
            row=2, column=1, sticky=(E, W), pady=(3, 8))
        ttk.Button(paths, text="选择…", command=self.choose_out).grid(
            row=2, column=2, padx=10, pady=(3, 8))

        # 按钮区
        buttons = ttk.Frame(self)
        buttons.grid(row=2, column=0, sticky=(E, W), pady=(0, 8))
        self.btn_selftest = ttk.Button(buttons, text="① 官方基准自检", command=self.on_selftest)
        self.btn_selftest.pack(side=LEFT, padx=(0, 6))
        self.btn_run = ttk.Button(buttons, text="② 全量评分", command=self.on_run)
        self.btn_run.pack(side=LEFT, padx=6)
        self.btn_merge = ttk.Button(buttons, text="③ 整合人工评分", command=self.on_merge)
        self.btn_merge.pack(side=LEFT, padx=6)
        ttk.Button(buttons, text="④ 打开结果目录", command=self.open_out).pack(side=LEFT, padx=6)
        ttk.Button(buttons, text="查看使用说明", command=self.show_help).pack(side=RIGHT)

        # 日志区(Text 自动换行,字号放大后长行不再被截断;只读,可选中复制)
        logframe = ttk.LabelFrame(self, text="运行日志")
        logframe.grid(row=3, column=0, sticky=(N, S, E, W), pady=(0, 8))
        logframe.columnconfigure(0, weight=1)
        logframe.rowconfigure(0, weight=1)
        self.log_text = tk.Text(logframe, wrap="word", relief="flat", borderwidth=0,
                                height=10, padx=10, pady=6, background="#FFFFFF",
                                font=(UI_FONT_FAMILY, UI_FONT_SIZE),
                                spacing1=UI_LOG_SPACING, spacing3=UI_LOG_SPACING)
        yscroll = ttk.Scrollbar(logframe, orient=VERTICAL, command=self.log_text.yview)
        self.log_text.configure(yscrollcommand=yscroll.set, state=DISABLED)
        self.log_text.grid(row=0, column=0, sticky=(N, S, E, W))
        yscroll.grid(row=0, column=1, sticky=(N, S, W))
        self.log_text.tag_configure("warn", foreground="#B45309")
        self.log_text.tag_configure("error", foreground="#B91C1C")
        self.log_text.tag_configure("ok", foreground="#15803D")
        self.log_text.tag_configure("cmd", foreground="#1D4ED8")

        # 状态栏
        self.status = ttk.Label(self, text="就绪", relief="sunken", padding=(8, 4),
                                font=(UI_FONT_FAMILY, UI_SMALL_SIZE))
        self.status.grid(row=4, column=0, sticky=(E, W))

    # ---------- 目录选择 ----------
    @staticmethod
    def _initial_dir(path):
        """文件对话框起始目录:优先当前选择,不存在则退到其上级或程序目录。"""
        for candidate in (path, path.parent if path else None, DEFAULT_ROOT.parent):
            if candidate is not None and candidate.exists():
                return str(candidate)
        return str(Path.home())

    def choose_root(self):
        picked = filedialog.askdirectory(
            title="选择竞赛结果目录(其下含各参赛队提交)",
            initialdir=self._initial_dir(self.root_dir), mustexist=True)
        if not picked:
            return
        self.root_dir = Path(picked)
        self.root_var.set(str(self.root_dir))
        self.persist_paths()
        self.log(f"官方输入:{self.root_dir}")
        self.check_root_async()

    def choose_pack(self):
        initial = self.pack_dir or (BUILTIN_PACK if BUILTIN_PACK.exists() else None) or self.root_dir
        picked = filedialog.askdirectory(
            title="选择官方输入数据包目录(含 rocket_params.txt / constraints.txt / aero_table.csv)",
            initialdir=self._initial_dir(initial), mustexist=True)
        if not picked:
            return
        self.pack_dir = Path(picked)
        self.pack_var.set(str(self.pack_dir))
        self.auto_pack.set(False)
        self.persist_paths()
        self.log(f"官方数据包:{self.pack_dir}")
        self.check_pack_async(self.pack_dir)

    def toggle_auto_pack(self):
        """勾选「自动查找」= 不传 --pack,由程序优先使用内置基准数据,缺失时再搜索竞赛结果目录。"""
        if self.auto_pack.get():
            self.pack_dir = None
            self.pack_var.set("自动:优先内置「基准数据」")
        else:
            self.pack_var.set(str(self.pack_dir) if self.pack_dir else "请点「选择…」指定目录")
        self.persist_paths()

    def choose_out(self):
        picked = filedialog.askdirectory(
            title="选择评分结果输出目录",
            initialdir=self._initial_dir(self.out_dir), mustexist=False)
        if not picked:
            return
        self.out_dir = Path(picked)
        self.out_var.set(str(self.out_dir))
        self.persist_paths()
        self.log(f"结果输出:{self.out_dir}")

    def persist_paths(self):
        save_settings({
            "root": str(self.root_dir) if self.root_dir else "",
            "out": str(self.out_dir) if self.out_dir else "",
            "pack": str(self.pack_dir) if self.pack_dir else "",
        })

    def check_root_async(self):
        """后台确认目录可用:数据包在哪、发现几支参赛队;结果写进日志(不阻塞界面)。"""
        root, pack_dir = self.root_dir, self.pack_dir

        def probe():
            if pack_dir is not None:
                self.report_pack(pack_dir)
            elif evaluate.builtin_pack_ok():
                self.log_queue.put(f"[提示] 使用内置基准数据包:{evaluate.BUILTIN_PACK}")
            elif root.exists():
                pack = evaluate.find_official_pack(root)
                if pack is not None:
                    self.log_queue.put(f"[提示] 已找到官方输入数据包:{pack}")
                else:
                    self.log_queue.put("[警告] 内置「基准数据」缺失,竞赛结果目录内也未找到官方数据包,"
                                       "请在「官方数据包」行选择目录。")
            teams = evaluate.discover_teams(root) if root.exists() else []
            if teams:
                names = evaluate.resolve_team_names(teams, root)
                self.log_queue.put(f"[提示] 发现 {len(teams)} 支参赛队:"
                                   f"{', '.join(names[p] for p in teams)}")
            else:
                self.log_queue.put("[警告] 所选竞赛结果目录下未发现参赛队"
                                   "(需含 traj/orbit/events/program 四张数据表)。")

        threading.Thread(target=probe, daemon=True).start()

    def check_pack_async(self, pack_dir):
        threading.Thread(target=lambda: self.report_pack(pack_dir), daemon=True).start()

    def report_pack(self, pack_dir):
        missing = [name for name in ("rocket_params.txt", "constraints.txt", "aero_table.csv")
                   if not (pack_dir / name).exists()]
        if missing:
            self.log_queue.put(f"[警告] 所选官方数据包目录缺少文件:{', '.join(missing)}")
        else:
            self.log_queue.put(f"[提示] 官方数据包校验通过:{pack_dir}")

    # ---------- 日志 ----------
    def log(self, message, tag=None):
        self.log_text.configure(state="normal")
        self.log_text.insert(END, message + "\n", (tag,) if tag else ())
        self.log_text.configure(state=DISABLED)
        self.log_text.see(END)

    def poll_log(self):
        try:
            while True:
                message = self.log_queue.get_nowait()
                tag = None
                if message.startswith(("[警告", "[注意", "[人工分问题")):
                    tag = "warn"
                elif "失败" in message or "不存在" in message or "未找到" in message:
                    tag = "error"
                elif "全部一致" in message or "评分完成" in message or "已整合" in message or "已合并" in message:
                    tag = "ok"
                self.log(message, tag)
        except queue.Empty:
            pass
        self.after(100, self.poll_log)

    # ---------- 任务执行 ----------
    def set_busy(self, busy, what=""):
        state = DISABLED if busy else "!disabled"
        for btn in (self.btn_selftest, self.btn_run, self.btn_merge):
            btn.state([state])
        self.status.configure(text=what if busy else "就绪")

    def run_task(self, target, done_message):
        if self.worker and self.worker.is_alive():
            messagebox.showinfo("正在运行", "上一个任务尚未结束,请稍候。")
            return
        self.set_busy(True, "正在运行,请稍候…")

        def worker():
            exit_code = 0
            try:
                result = target()
                exit_code = result if isinstance(result, int) else 0
            except SystemExit as exc:
                exit_code = exc.code if isinstance(exc.code, int) else 1
            except Exception:  # noqa: BLE001 —— GUI 内异常全部落到日志
                self.log_queue.put("[错误] " + traceback.format_exc(limit=3))
                exit_code = 1
            self.log_queue.put(f"—— {done_message}(退出码 {exit_code})——")
            self.after(0, lambda: self.set_busy(False))

        self.worker = threading.Thread(target=worker, daemon=True)
        self.worker.start()

    # ---------- 动作 ----------
    def require_paths(self):
        """运行前检查目录已选且存在;缺什么就提示什么,返回 False 表示不继续。"""
        if self.root_dir is None:
            messagebox.showinfo("请先选择目录", "尚未选择「竞赛结果(输入)」目录,请先在上方「目录设置」中指定。")
            return False
        if not self.root_dir.exists():
            messagebox.showinfo("目录不存在", f"竞赛结果目录不存在:\n{self.root_dir}\n请重新选择。")
            return False
        if self.out_dir is None:
            messagebox.showinfo("请先选择目录", "尚未选择「评分结果(输出)」目录,请先在上方「目录设置」中指定。")
            return False
        return True

    def evaluate_args(self, extra=()):
        """按当前所选目录组装 evaluate.main 参数(输入 --root、输出 --out;数据包指定了才传 --pack)。"""
        args = ["--root", str(self.root_dir), "--out", str(self.out_dir)]
        if self.pack_dir is not None:
            args += ["--pack", str(self.pack_dir)]
        return args + list(extra)

    def on_selftest(self):
        if not self.require_paths():
            return
        self.log("== 官方基准自检 ==", "cmd")
        args = self.evaluate_args(["--selftest"])
        self.run_task(lambda: evaluate.main(args), "自检完成")

    def on_run(self):
        if not self.require_paths():
            return
        if not messagebox.askyesno("全量评分",
                                   f"将重新评测以下目录中的全部参赛队:\n{self.root_dir}\n\n"
                                   f"结果输出到:\n{self.out_dir}\n\n"
                                   "自动分与人工模板刷新,已填人工分自动保留。是否继续?"):
            return
        self.log("== 全量评分 ==", "cmd")
        args = self.evaluate_args()
        self.run_task(lambda: evaluate.main(args), "评分完成")

    def on_merge(self):
        if not self.require_paths():
            return
        picked = filedialog.askopenfilenames(
            title="选择各评委的评分模板(可多选)",
            initialdir=self._initial_dir(self.out_dir),
            filetypes=[("评分模板", "*.xlsx *.csv"), ("所有文件", "*.*")])
        if not picked:
            return
        self.log("== 整合人工评分 ==", "cmd")
        self.log(f"评委文件:{', '.join(Path(p).name for p in picked)}")
        args = self.evaluate_args(["--merge", *picked])
        self.run_task(lambda: evaluate.main(args), "整合完成")

    def open_out(self):
        if self.out_dir is None:
            messagebox.showinfo("提示", "尚未选择「评分结果(输出)」目录,请先在上方「目录设置」中指定。")
            return
        if not self.out_dir.exists():
            messagebox.showinfo("提示", f"结果目录尚未生成:\n{self.out_dir}\n请先运行「② 全量评分」。")
            return
        try:
            subprocess.Popen(["explorer", str(self.out_dir)])
        except Exception:  # noqa: BLE001
            webbrowser.open(self.out_dir.as_uri())

    def show_help(self):
        if getattr(self, "help_win", None) and self.help_win.winfo_exists():
            self.help_win.lift()
            return
        help_text = "\n".join([
            "目录设置:三行路径都可点「选择…」更换,选择后自动记住,下次启动沿用。",
            "  · 竞赛结果(输入):各参赛队提交所在目录,程序自动向下搜索。",
            "  · 官方数据包:默认勾选「自动查找」——优先使用程序内置的「基准数据」文件夹"
            f"({BUILTIN_PACK});内置缺失时才在竞赛结果目录内搜索,数据包在别处时取消勾选并选择目录。",
            "  · 评分结果(输出):评分汇总、人工评分模板等所有输出都写到这里。",
            "",
            "① 官方基准自检:验证程序与官方基准复核结果一致、输入指纹未被改动(评奖前先跑一次)。",
            "",
            "② 全量评分:评测全部参赛队 → 自动分(模型 9+约束 20+载荷暂记分)→ 生成/刷新人工评分模板。",
            "   已填的人工分自动保留;新队伍提交后重跑即可。",
            f"   载荷分为暂记:按锚定官方基准的绝对规则计算(基准 16 分、增益 +{evaluate.PAYLOAD_ANCHOR_GAIN_PCT:g}% = 40 分,",
            "   线性不封顶),与本机有几支队伍无关——多位评委独立评同一队,载荷分一致,便于横向大致评判;",
            "   截止后 ③ 整合人工评分 时按方案 5.2 全量归一化(封顶 40)出正式分。",
            "",
            "③ 整合人工评分:选各评委的「人工评分模板_姓名.xlsx」(可多选)→",
            "   程序整合成一张大表写回主模板,自动归一化并按总分生成名次。",
            "   注意:被 Excel 打开占用的输出文件会自动改写为「*_重跑输出」,关闭后重跑即可恢复。",
            "",
            "④ 打开结果目录:查看 评分汇总.xlsx(名次/五维得分/评委打分来源)等全部输出。",
            "",
            f"命令行等价:python -X utf8 evaluate.py --root 竞赛结果目录 --out 评分结果目录 "
            f"[--pack 数据包目录] [--selftest | --merge 文件…]  (目录:{HERE})",
        ])
        win = tk.Toplevel(self.master)
        win.title("使用说明")
        win.transient(self.master)
        win.geometry("900x600")
        win.minsize(680, 420)
        self.help_win = win
        ttk.Button(win, text="关闭", command=win.destroy).pack(side=BOTTOM, pady=(0, 12))
        frame = ttk.Frame(win, padding=12)
        frame.pack(fill=BOTH, expand=True)
        body = tk.Text(frame, wrap="word", relief="flat", borderwidth=0,
                       font=(UI_FONT_FAMILY, UI_FONT_SIZE), padx=10, pady=8,
                       background="#FFFFFF", spacing1=3, spacing3=3)
        scroll = ttk.Scrollbar(frame, orient=VERTICAL, command=body.yview)
        body.configure(yscrollcommand=scroll.set)
        body.pack(side=LEFT, fill=BOTH, expand=True)
        scroll.pack(side=RIGHT, fill=Y)
        body.insert("1.0", help_text)
        body.configure(state=DISABLED)
        win.bind("<Escape>", lambda _event: win.destroy())
        win.focus_set()


def main():
    root = tk.Tk()
    app = App(root)
    # print 重定向到日志区(同时保留原控制台输出,cmd 启动时也能看到)
    sys.stdout = Redirector(app.log_queue, sys.stdout)
    sys.stderr = sys.stdout
    root.mainloop()


if __name__ == "__main__":
    main()
