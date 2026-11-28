"""赛题一 决赛正式代码包.

模块划分
--------
params      数据包参数读取 (rocket_params.txt / constraints.txt), 全部数值来自数据包
atmosphere  US Standard Atmosphere 1976, 按几何高度取值
aero        气动系数二维表: 双线性插值 + 钳位
geometry    发射几何、式 (4-11) 推力方向、轨道根数、星下点、航程
program     飞行程序 (分段线性节点表) 及其时间锚点
simulate    三自由度弹道积分器 (RK4 定步长, 事件断点)
design      设计向量与飞行程序 (节点布局) 的相互转换
evaluate    评估器 (并行)、内缩限值、可行性判定
optimize    两层优化器: 牛顿配平 + SLSQP、信赖域、差分进化
seed        初值: 把数据包的基准程序投影到节点布局
pipeline    优化流程 (延续、Pareto 网格、交叉验证)
analysis    损失分解、灵敏度、J2、回收预留、数值鲁棒性与步长收敛性
wind        拓展模块 2: 三维风场剖面与蒙特卡洛打靶; 末尾是制导闭合的等效评估 (一阶闭合与精确配平复核)
impact      拓展模块 4: 一子级分离后的落点与散布
robust      鲁棒设计权衡: 风致越界概率压到目标值所需的裕度、越界概率曲线、载荷代价
audit       报告数字对照 (人工抽查通道)
stages      定稿导出与校验、分析、出图各步骤 (含自适应积分器对拍、备选方案导出、鲁棒设计权衡、制导闭合)
columns     表 3-3 的 27 列导出量 (向量化重算); 交付表各列的单位与复算公式的说明 (COLUMN_DOC)
export      四份 CSV 的生成
figs, plots 报告用图、候选概览图
report      排版器 (Matplotlib 排 A4 的 PDF)
report_build  报告正文: 所有数字读自 results/ 下的文件
glyphs      字体覆盖自检
baseline    用正式模型回放基准弹道
"""
