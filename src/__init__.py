"""赛题一 决赛正式代码包.

模块划分
--------
params      数据包参数读取 (rocket_params.txt / constraints.txt), 全部数值来自数据包
atmosphere  US Standard Atmosphere 1976, 按几何高度取值
aero        气动系数二维表: 双线性插值 + 钳位
geometry    发射几何、式 (4-11) 推力方向、轨道根数、星下点、航程
program     飞行程序 (分段线性节点表) 及其时间锚点
simulate    三自由度弹道积分器 (RK4 定步长, 事件断点)
columns     表 3-3 的 27 列导出量 (向量化重算)
dataio      数据包读取与四份 CSV 的读写
"""
