# devtools：交稿前的验证工具

这里的脚本不参与一键运行，也不进代码包（打包只收 `src/`、`scripts/`、`tests/`、`design/`、`assets/`）。它们在 `.venv` 里跑：

```bash
.venv/bin/python devtools/rebuild_fonts.py                  # 改了报告文字或图上的标注之后，重建随包字体子集（先比对再装入）
zsh devtools/clean_env_test.sh <项目目录> <数据包目录>       # 干净环境复现：新建虚拟环境只装依赖清单，解压代码包重跑，与提交版逐文件比对
zsh devtools/py_versions_test.sh <项目目录> <数据包目录> <代码包> 3.10 3.11 3.13 3.14   # 多版本 Python 并行复测
zsh devtools/encoding_test.sh <项目目录> <数据包目录>       # 模拟 Windows 的 GBK 编码与 C 区域设置，看流程会不会因打印或解码中断
.venv/bin/python devtools/degrade_test.py <项目目录> <数据包目录>   # 模拟三道自检都无法执行，流程应当照常打包
.venv/bin/python devtools/table_overflow.py results XXXX "<数据包目录>"   # 报告里有没有表格单元溢出所在的列
```

| 文件 | 做什么 | 什么时候跑 |
|---|---|---|
| `rebuild_fonts.py` | 调 `scripts/build_fonts.py` 在临时目录生成新子集，逐码位比对（原有的字只能不变、只能新增），通过才装进 `assets/fonts/` | 字体覆盖自检报缺字时 |
| `clean_env_test.sh` | 新建虚拟环境、只装 `requirements.txt`、解压提交目录里的代码包、按 README 用默认方式重跑，比对四份 CSV、报告页面图、散图，再逐条目比对图表包与代码包（代码包只允许差 README、决策记录、协作日志）；任何一处不同都以非零状态退出 | 每次最终打包之后 |
| `py_versions_test.sh` | 对每个给定的 Python 版本各建一个环境跑默认方式，比对四份 CSV 与图；装依赖失败或某个版本没跑通时以非零状态退出（图在不同版本的 Matplotlib 下可能略有差别，只报不判） | 改了依赖相关的代码，或换机器之后 |
| `page_fill.py` | 逐页量报告底部空出多少英寸，列出空得多的页（压页数时用来找排版留白）；需要 pdftoppm | 调整报告的图表和版面时 |
| `encoding_test.sh` | 用 `PYTHONIOENCODING=gbk` 与 `LC_ALL=C` 各跑一遍默认方式 | 改了打印输出、子进程调用之后 |
| `table_overflow.py` | 重新排一遍报告，量每个表格单元的文字宽度是否超出所在列宽（表格单元不折行，溢出在页面缩略图上看不出来）；只在这里跑，不进打包路径 | 改了报告的表格之后 |
| `degrade_test.py` | 把字体自检的渲染器挂钩、数字对照、自适应积分器对拍都换成"无法执行"，检查流程仍以 0 退出并打包，报告里如实写明对拍没做（不留上一轮的旧结果） | 改了这几道自检之后 |

约定的临时目录（都已 gitignore）：`.clean/`（干净环境与多版本测试的虚拟环境和解压目录，测完可整个删掉）、`.fonts_src/`（思源黑体的两个原始 OTF，共 33 MB，重建子集要用；丢了按 `scripts/build_fonts.py` 里的地址重新下载）、`results_enc/`、`submission_enc/`、`results_degrade/`、`submission_degrade/`。

长任务（从零模式约 20~26 分钟、多版本并行约 6 分钟）放到后台跑并等它结束，不要靠循环 `sleep` 轮询。

两个脚本都要用绝对路径调用（多版本脚本会把相对路径补成绝对路径，干净环境脚本在解压目录里跑，相对路径会找不到文件）。第三轮出过两次事：干净环境测试报了“2 张图不同”却照样退出 0（其实是旧图混进了图表包，见决策记录 #62）；多版本测试里有一个版本装依赖时网络出错、什么都没装上，脚本既不检查安装结果也不看退出码。现在两个脚本都是任何一处不对就非零退出。

会起进程池的试算脚本要写成带 `if __name__ == "__main__":` 保护的独立文件：`python -`（从标准输入读代码）起的 spawn 子进程找不到主模块，
进程池会不停地补拉新进程，负载瞬间冲到几十。
