# devtools：交稿前的验证工具

这里的脚本不参与一键运行，也不进代码包（打包只收 `src/`、`scripts/`、`tests/`、`design/`、`assets/`）。它们在 `.venv` 里跑：

```bash
.venv/bin/python devtools/rebuild_fonts.py                  # 改了报告文字或图上的标注之后，重建随包字体子集（先比对再装入）
zsh devtools/clean_env_test.sh <项目目录> <数据包目录>       # 干净环境复现：新建虚拟环境只装依赖清单，解压代码包重跑，与提交版逐文件比对
zsh devtools/py_versions_test.sh <项目目录> <数据包目录> <代码包> 3.10 3.11 3.13 3.14   # 多版本 Python 并行复测
zsh devtools/encoding_test.sh <项目目录> <数据包目录>       # 模拟 Windows 的 GBK 编码与 C 区域设置，看流程会不会因打印或解码中断
.venv/bin/python devtools/degrade_test.py <项目目录> <数据包目录>   # 模拟两道自检都无法执行，流程应当照常打包
```

| 文件 | 做什么 | 什么时候跑 |
|---|---|---|
| `rebuild_fonts.py` | 调 `scripts/build_fonts.py` 在临时目录生成新子集，逐码位比对（原有的字只能不变、只能新增），通过才装进 `assets/fonts/` | 字体覆盖自检报缺字时 |
| `clean_env_test.sh` | 新建虚拟环境、只装 `requirements.txt`、解压提交目录里的代码包、按 README 用默认方式重跑，比对四份 CSV、报告页面图、图表包、代码包条目 | 每次最终打包之后 |
| `py_versions_test.sh` | 对每个给定的 Python 版本各建一个环境跑默认方式，比对四份 CSV 与图 | 改了依赖相关的代码，或换机器之后 |
| `encoding_test.sh` | 用 `PYTHONIOENCODING=gbk` 与 `LC_ALL=C` 各跑一遍默认方式 | 改了打印输出、子进程调用之后 |
| `degrade_test.py` | 把字体自检的渲染器挂钩与数字对照都换成"无法执行"，检查流程仍以 0 退出并打包 | 改了两道自检之后 |

约定的临时目录（都已 gitignore）：`.clean/`（干净环境与多版本测试的虚拟环境和解压目录，测完可整个删掉）、`.fonts_src/`（思源黑体的两个原始 OTF，共 33 MB，重建子集要用；丢了按 `scripts/build_fonts.py` 里的地址重新下载）、`results_enc/`、`submission_enc/`、`results_degrade/`、`submission_degrade/`。

长任务（从零模式约 25 分钟、多版本并行约 6 分钟）放到后台跑并等它结束，不要靠循环 `sleep` 轮询。
