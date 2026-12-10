考虑多约束条件的火箭弹道优化与载荷能力评估
赛题说明 · 含数学模型、基准算例与评分细则
命题单位：千亿航天（北京）科技有限公司
> 赛题速览
| > 项目 | > 内容 | > 项目 | > 内容 |
| > 命题单位 | > 千亿航天（北京）科技有限公司 | > 目标轨道 | > 500 km 圆轨道，倾角 55° |
| > 竞赛主体 | > 核心任务 + 拓展模块（选做） | > 优化目标 | > 最大化入轨有效载荷 |
| > 约束维度 | > 终端 / 过程 / 控制 三类（弹道） | > 基准载荷 | > 基准弹道 8215 kg |
| > 官方模型 | > 地心惯性系三维三自由度质点（含自转） | > 热流约束 | > 无（见 4.8 节约定） |
| > 交付物 | > 报告 + 代码 + 弹道/根数/特征点/程序数据 + 图表 | > 数据包 | > 随本说明一并发布（见 3.1） |
> 本赛题以某两级液体运载火箭的上升段弹道设计为载体，采用 \"核心任务 + 拓展模块\"两层赛制：参赛队在统一的火箭总体参数、发动机参数、气动数据与约束条件下，建立三维弹道动力学模型、优化飞行程序，在多重过程约束与入轨条件（含轨道倾角）下最大化入轨有效载荷（核心任务），并可自主选择引力场精化、鲁棒性分析等拓展模块获取创新加分。全部输入数据以数据包形式统一下发，评分以可复算的量化指标为准。
>
> 一、赛题背景与意义
>
> 上升段弹道设计是运载火箭总体设计中的顶层环节。它上接任务需求（目标轨道、有效载荷、发射场），下约束推进、结构、气动、制导控制等分系统的设计边界，其结果直接决定运载能力------即给定火箭状态下能够送入目标轨道的有效载荷质量与入轨精度。工程中评估运载能力的典型工作方式是：建立弹道动力学模型，在飞行程序（推力方向随时间的变化规律）与各类约束之间反复权衡迭代，先以快速估算方法确定量级，再以数值仿真与参数优化逐步逼近可行且高效的设计点。
>
> 上升段弹道始终在两类诉求之间折中。能量最优要求火箭尽快穿出稠密大气、减小重力损失与气动损失，倾向于早转弯、快加速；而结构与环境可实现要求限制动压峰值、攻角与过载，倾向于晚转弯、缓加速。二者的矛盾在跨声速段最为集中：那里既是动压峰值区，又是气动特性变化最剧烈的区域。因此上升段弹道优化本质上是一个带路径约束、终端约束与控制约束的最优控制问题，兼具工程真实度与算法挑战性。
>
> 本赛题给定的火箭为两级液氧/甲烷液体运载火箭：一级海平面推力 6300 kN，二级真空推力 1020 kN（两级均具备 52%\~100% 推力调节能力，二级两次点火），起飞固定质量约457 t（不含载荷），目标为 500 km 圆轨道（倾角 55°)。赛题的约束体系（动压、攻角、过载）与终端入轨条件（高度、速度、弹道倾角、轨道倾角）、数据规范与求解流程均与真实型号研制工作同构，参赛成果可直接映射到工程场景。
>
> 二、赛题任务
>
> 赛题采用 \"核心任务 + 拓展模块\" 两层赛制：核心任务为必做的唯一计分主线，拓展模块为选做加分项；两者共用同一套数据包，拓展成果在核心成果之上叠加计分。
>
> 2.1 核心任务（必做）：多约束弹道优化与载荷能力评估
>
> 1\. 建模：按第四章给定的官方模型（地心惯性系三维三自由度质点模型，含地球自转），建立两级运载火箭上升段弹道模型，编写数值积分程序；
>
> 2\. 优化：以最大化 500 km（倾角 55°) 圆轨道入轨有效载荷 *m*pl 为目标，自行设计飞行程序参数化方案（程序俯仰角与偏航角的节点参数化，两通道节点总数不超过 12；发射方位角为设计自由度，偏航通道可用于轨道倾角闭合与横向机动），在第四章全部终端、过程与控制约束下求解，给出最优载荷、约束裕度分析与关键曲线（高度-速度、动压-马赫数、过载、攻角），与基准弹道载荷（8215 kg ) 对比，说明载荷提升量及其来源（重力损失、气动损失、转向损失的分解更佳）；
>
> 3\. 节流设计（可选）：将一、二级节流剖面作为设计变量（两级推力调节范围均为 52%\~100%，比冲近似不变），设计动压/过载管理策略；
>
> 4\. 交付：模型推导（坐标系、状态量、动力学方程、力模型）、优化问题数学列式、优化方法与收敛性说明、源代码与数据文件（弹道时间序列、入轨点轨道根数、飞行特征点、飞行程序），并在报告中给出质量收支与各约束裕度分析供评审复算。完整交付物清单与格式见3.2、3.3 节。
>
> 提示：数据包提供基准弹道数据（基准飞行程序与基准时间序列），可用于参赛程序的调试对数（即与基准数据逐列比对校核），不作为评分要求。
>
> 2.2 拓展模块（选做，计创新分）
>
> 以下模块任选一项或多项，成果计入方法创新性维度加分；本维度加分累计不超过 15 分（对应方法创新性维度满分）。
>
> 1\. 引力场精化：在官方模型基础上计入 J2 项（含非球形引力对入轨精度与运载能力的影响评估），可进一步考察高阶项与轨道根数漂移；
>
> 2\. 风扰动鲁棒性：构造三维风场剖面（含切变与阵风），进行蒙特卡洛打靶，统计入轨偏差与约束越界概率；
>
> 3\. 回收预留影响：一级为返回预留 200 m/s 或 300 m/s 速度增量（推进剂相应扣减），评估运载能力损失；
>
> 4\. 分离体落点：建立一子级分离后弹道模型，预测落点位置与散布；
>
> 5\. 多目标优化：在最大入轨载荷与最短入轨时间之间给出Pareto 前沿，分析两者的折中关系；
>
> 2.3 统一说明
>
> 1\. 核心任务与拓展模块共用数据包，拓展模块建立在核心任务成果之上；
>
> 2\. 提交结果须基于三维官方模型；纵向平面近似仅建议用于方案调试与快速校核；
>
> 3\. 优化类成果须可复现（固定随机种子、提交运行说明与运行时长，单次完整求解不超过 30 分钟，见附录 C）。
>
> 三、输入数据与输出成果规范
>
> 3.1 数据包构成
>
> 组委会以数据包形式统一下发全部输入数据，任何参赛队不得修改数据包数值。数据包内容如下：数据包文件清单
| > 文件 | > 内容 | > 格式 |
| > rocket_params.txt 火箭总体、发动机、质量与时序参数（附录 A 同源） | > TXT |
| > aero_table.csv | > 气动系数表：全箭阻力系数 c_x(Ma, \ | alpha\ | ) 与升力系数 | > CSV |
| > |
| > c_y(Ma, \ | alpha\ | ) 二维表（见附录表 A-3、表 A-4） |
| > constraints.txt 约束限值与统一约定（终端 / 过程 / 控制） | > TXT |
| > baseline_pitch_program.csv | > 基准飞行程序：当地程序俯仰角 PHI(t) 与偏航角 PSI(t) 节点 | > CSV |
| > |
| > （列定义同表 3-6） |
| > ref_trajectory.csv 基准弹道时间序列（对数用，列定义同表 3-3） | > CSV |
| > ref_orbit.csv 基准入轨点轨道根数（对数用，列定义同表 3-4） | > CSV |
| > ref_events.csv 基准飞行特征点（对数用，列定义同表 3-5） | > CSV |
| > 注：rocket_params.txt 与 constraints.txt 为 UTF-8 纯文本，按\"键: 值\"逐行书写，注释行以 \# 开始；与第四章各表。 | 键名与单位同附录 A |
| > |
| > 3.2 交付物清单 |
| > 序号 | > 交付物 | > 文件命名 | > 格式 | > 要求 |
| > 1 | > 技术报告 | > report_队号.pdf | > PDF | > 含模型假设、方程推导、方法、结果分析与结论；A4，正文（含图表）不超过 25 页 |
| > 2 | > 源代码 | > code_队号.zip | > ZIP | > 含可一键运行的主程序、依赖清单与 README；语言不限（Python/MATLAB 均可） |
| > 3 | > 弹道时间序列 | > traj_队号.csv | > CSV | > 最优解弹道，列定义见表 3-3，时间步长不大于 0.5 s |
| > 4 | > 入轨点轨道根数 | > orbit_队号.csv | > CSV | > 终端时刻轨道根数，列定义见表 3-4 |
| > 5 | > 飞行特征点表 | > events_队号.csv | > CSV | > 各飞行时序事件时刻与状态，列定义见表 3-5 |
| > 6 | > 飞行程序表 | > program_队号.csv | > CSV | > 最优解的程序俯仰角与节流比节点表，列定义见表 3-6 |
| > 7 | > 结果图表 | > figs_队号.zip | > PNG/PDF | > 高度-速度、动压-马赫数、过载-时间、攻角-时间、质量-推力-时间等 |
全部CSV：UTF-8 编码、英文逗号分隔、首行为含单位的列名（见各表表头）；坐标系统一为地心惯性系（星下点经纬度 L/B 除外，其为地球固连量）。
> 3.3 弹道数据文件
>
> 本节定义交付的四类数据文件：表 3-3 弹道时间序列（主数据）、表 3-4 入轨点轨道根数、表 3-5 飞行特征点、表 3-6 飞行程序。前两类以地心惯性系为基准，列名沿用命题单位外协弹道数据口径（名称后附方括号单位）。
>
> 弹道时间序列（**traj**）
| > 列号 | > 列名 | > 物理含义 |
| > 1 | > T\[s\] | > 时间（以一级点火为 0 s） |
| > 2 | > XI\[m\] | > 地心惯性系位置 X 分量 |
| > 3 | > YI\[m\] | > 地心惯性系位置 Y 分量 |
| > 4 | > ZI\[m\] | > 地心惯性系位置 Z 分量 |
| > 5 | > VXI\[m/s\] | > 地心惯性系速度 X 分量 |
| > 6 | > VYI\[m/s\] | > 地心惯性系速度 Y 分量 |
| > 7 | > VZI\[m/s\] | > 地心惯性系速度 Z 分量 |
| > 8 | > Altitude\[m\] | > 几何高度（圆球地球，r \_ R_E） |
| > 9 | > L\[deg\] | > 星下点地理经度 |
| > 10 | > B\[deg\] | > 星下点地理纬度 |
| > 11 | > Downrange\[km\] | > 相对发射点初始位置的大圆弧长（惯性口径，见式 D-8） |
| > 12 | > VI\[m/s\] | > 惯性系速度大小（绝对速度） |
| > 13 | > THEfg\[deg\] | > 绝对速度的当地弹道倾角 |
| > 14 | > INC\[deg\] | > 瞬时轨道倾角（由 r×v 计算；垂直上升段 r×v≈0 时可记 0） |
| > 15 | > PHI\[deg\] | > 当地俯仰角（推力方向与当地水平面夹角，地心惯性系当地框架） |
| > 16 | > PSI\[deg\] | > 当地偏航角（推力方向水平投影相对瞄准方向的偏角） |
| > 17 | > ALP\[deg\] | > 总攻角（推力方向与相对大气速度方向的夹角，见 4.5 节式 (4-12)） |
| > 18 | > BET\[deg\] | > 侧滑角（诊断量：相对速度偏离推力铅垂面的横向偏角，见 4.5 节式 (4-12′)，不参与气动力计算） |
| > 19 | > Ma | > 马赫数（86 km 以上记 0） |
| > 20 | > Q\[kPa\] | > 动压 |
| > 21 | > P\[kN\] | > 推力（含喷管压差修正与节流） |
| > 22 | > Drag\[kN\] | > 气动阻力（气流系，Q·S·c_x，见式 (4-10)） |
| > 23 | > M\[kg\] | > 全箭瞬时质量 |
| > 24 | > DM\[kg/s\] | > 推进剂秒流量（不工作时记 0） |
| > 25 | > NX\[g\] | > 箭体轴向过载 |
| > 26 | > NY\[g\] | > 箭体法向过载 |
| > 27 | > NZ\[g\] | > 箭体侧向过载 |
| |
| > 说明： |
| > |
| > 1)位置与速度三分量为地心惯性系分量，与官方模型的积分坐标系一致，无需换算，据此可直接复算终端高度、速度、弹道倾角与轨道倾角。L、B 为地球固连的星下点经纬度，按圆球地球计算（官方模型即圆球地球）。 |
| > |
| > 2\) 气动计算所用的相对大气速度 v_rel = v_I − ω_E × r 可由本表第 2\~7 列导出，故动压 Q、马赫数 Ma、攻角 ALP均可由本表独立复核。 |
| > |
| > 3)程序角（地心惯性系当地框架）：以当前地心矢径![](media/image3.png){width="8.140419947506562e-2in" height="0.16612423447069116in"}定义当地水平面，PHI 为推力方向与该面的夹角（垂直上升90° , 转平后趋近 0°)；PSI 为推力方向水平投影相对\"瞄准方向在当地水平面的投影\"的偏角，PSI ≡ 0 即沿瞄准铅垂面飞行。当地水平面可由本表第 2\~4 列直接算出，无需坐标变换。 |
| > |
| > 4\) 与第四章模型符号的对应关系：ALP ↔α（总攻角）、BET ↔β（侧滑角）、Q ↔q（动压）、Ma ↔Ma、M ↔m、P ↔P（推力，见式 (4-7)）、Drag ↔（= qS·c_x，阻力）、NX/NY/NZ ↔n_x/n_y/n_z（过载分量）、VI ↔ \ | v\ | 、THEfg ↔γ（当地弹道倾角）、INC ↔i（轨道倾角）、PHI/PSI ↔υ/ψ（当地程序俯仰/偏航角，见 4.5 节）。g 以 g₀ = 9.80665 m/s² 计。 |
| > |
| > 5)采样时间步长不大于0.5 s，且必须包含所有飞行特征点时刻（可与表 3-5 对齐）；首行为上述列名。 |
| > |
| > 6\) 滚转角GAM 在官方三自由度模型中恒为零（不建立姿态动力学、滚转不影响弹道），故不列入；节流比在飞行程序表（表 3-6）中给出。如需输出偏心率、各约束裕度时序等诊断量，可自行在表尾增列并在报告中申报。 |
| > |
| > 7\) 载荷复算：入轨有效载荷由本表末行质量复算------载荷 = M(t_f) − 7000 kg − m_rem（7000 kg 为二级级总质量与二级可用推进剂之差，见表 A-1；m_rem 为二级未用尽推进剂量，耗尽关机时为0，提前关机时以参赛队报告申报值为准并按 events 表时序与秒流量复核）。评审以复算值为准，若参赛队申报值与复算值不一致，以复算为准并按5.3 处理。 |
| > |
| > 8)控制约束核验：攻角变化率由本表 ALP 列逐差核算，参数化节点数与节流比由飞行程序表（表 3-6）核验。 |
| > |
| > 9\) 本表 Altitude 以 m 计；正文与约束表中的高度限值以 km 表述，换算关系 1 km = 1000 m。 |
| 入轨点轨道根数（**orbit**） |
| > 列号 | > 列名 | > 物理含义 |
| > 1 | > T\[s\] | > 终端时刻 |
| > 2 | > a\[km\] | > 半长轴 |
| > 3 | > e | > 偏心率 |
| > 4 | > INC\[deg\] | > 轨道倾角 |
| > 5 | > RAAN\[deg\] | > 升交点赤经 |
| > 6 | > ARGP\[deg\] | > 近地点幅角 |
| > 7 | > TA\[deg\] | > 真近点角 |
| > 8 | > hp\[km\] | > 近地点高度 |
| > 9 | > ha\[km\] | > 远地点高度 |
| > 10 | > Period\[s\] | > 轨道周期 |
| > 说明：轨道根数按二体问题定义，由终端 r_f、v_f 计算（半长轴由活力公式、偏心率由偏心率矢量等，参数见附录 E 文献 \[[4](#bookmark37)\]\[[6](#bookmark38)\]），与表 3-3 末行必须自洽。e 与 hp/ha 用于入轨自洽性核查（圆轨道要求 e 接近 0）。 |
| > |
| > 飞行特征点表（**events**） |
| > 列号 列名 | > 物理含义 |
| > 1 | > No | > 事件序号 |
| > 2 | > Event | > 事件名称 |
| > 3 | > T\[s\] | > 事件时刻 |
| > 4 | > Altitude\[m\] | > 事件点几何高度（圆球地球） |
| > 5 | > VI\[m/s\] | > 事件点惯性速度 |
| > 6 | > THEfg\[deg\] | > 事件点绝对速度当地弹道倾角 |
| > 7 | > M\[kg\] | > 事件点瞬时质量 |
| > 8 | > dM\[kg\] | > 该事件抛离的质量（无抛离记 0） |
| > 事件集合固定为：一级点火、一级关机（耗尽或提前）、级间分离、二级一次点火、抛整流罩、二级一次关机、二级二次点火、入轨（二级燃尽）。各事件按发生时刻升序列出（基准弹道中抛罩即发生于级间分离与二级一次点火之间的100 km 滑行段内6 s）。若各队采用不同的时序安排（如提前关机、调整点火时长），须在报告中说明并在本表如实列出实际事件。 |
| > |
| > 飞行程序表（**program**） |
| > 列号 | > 列名 | > 物理含义 |
| > 1 | > T\[s\] | > 节点时刻（起点 0 s，至终端时刻） |
| > 2 | > PHI\[deg\] | > 当地俯仰角程序（节点间线性插值） |
| > 3 | > PSI\[deg\] | > 当地偏航角程序（节点间线性插值；整列填 0 表示沿瞄准铅垂面飞行） |
| > 4 | > Thr | > 节流比指令（1.0 = 不节流；不节流方案整列填 1.0） |
> 为核验可复现性与控制约束，参赛队须提交实际采用的飞行程序（与求解所用控制律一致）。说明：1)俯仰与偏航两通道节点总数不得超过表4-4 的上限（两通道可不等节点数，合计计数）；2) 本表与traj 的 PHI、PSI、P 列必须自洽：节流比与高度压力模型应能还原推力 P，程序角口径与traj一致（地心惯性系当地框架，见 4.5 节）；3) 节流比直接以指令形式给出，避免推力 P 中\"高度压力修正\"与\"指令节流\"不可分离而无法核验。
>
> 3.4 入轨成功判定
>
> 终端时刻 t_f 定义为二级可用推进剂耗尽时刻（推进剂耗尽自动关机；不要求也不禁止提前关机。若选择提前关机，须在飞行特征点表（表 3-5）中如实列出实际时序与关机方式并在报告中说明，且未用尽的剩余推进剂不计入有效载荷，复算时予以扣除，见 3.3 节表 3-3 说明 7）。入轨成功须同时满足：
>
> 1\. 终端高度：\|Altitude_f − 500 km\| ≤ 10 km；
>
> 2\. 终端惯性速度：\|VI_f − V_circ\| ≤ 50 m/s，其中 V_circ 为 500 km 圆轨道速度 7612.6 m/s ;
>
> 3\. 终端绝对速度的当地弹道倾角：\|γ_f\| ≤ 0.5°（同时满足高度与速度而倾角不为零的弹道本质上是椭圆转移轨道，不计为入轨成功）；
>
> 4\. 终端轨道倾角：\|i_f − 55°\| ≤ 0.5°（发射方位角为设计自由度，由参赛队自行确定）。
>
> 四、数学模型与约束条件
>
> 4.1 官方模型、坐标系与状态量
>
> 官方模型为三自由度质点模型：只求解火箭质心的平动，姿态按程序角运动学给定（假设姿态控制系统理想跟踪，不建立姿态动力学）。模型采用球型地球（引力取中心引力）、无风、86 km 以上气动截断。
>
> 工作坐标系为地心惯性系（ECI）：原点在地心，Z 轴沿地球自转轴，X 轴指向发射时刻的本初子午线方向（即与发射瞬间的地固系重合），此后不随地球转动。动力学积分与提交数据均在该系中进行，二者同系，故运动方程中不含哥氏惯性力与离心惯性力项，参赛队也不需要做任何坐标系变换。
>
> 此外，为定义气动力的作用方向，引入箭体系：原点在质心，x 轴沿箭体纵轴（即推力方向）。本模型不建立姿态动力学，仅 x 轴方向（推力方向）参与计算。
>
> 除上述两系外不需要其他坐标系。发射点位置、初始速度与瞄准方向的表达式见附录 D。
*x* = \[*r*, *v*, *m*\] (4-1)
> 其中 *r*、*v* 为火箭在地心惯性系中的位置与速度矢量，*m* 为瞬时质量。
>
> 已忽略的效应（便于各队对齐全口径，均给出理由或量级）：非球形地球高阶项（仅 J2 作为拓展模块）、姿态动力学与滚转运动、风与大气扰动、稀薄区气动（86 km 以上）、热流与结构变形、附加哥氏⼒ −2*ṁ ω*T × *ρ*e（变质量与旋转的二重耦合；*ω*T 为箭体转动角速度，*ρ*e 为喷口至质心矢径，量级约0.04% 推力），予以忽略。
>
> 符号与列名对照
| > 模型符号 | > 输出列名 | > 含义 | > 单位 |
| > *r*, *v*, *m* | > XI/YI/ZI, VXI/VYI/VZI, M | > 地心惯性系位置 / 速度 / 质量 | > m, m/s, kg |
| > *P* | > P | > 推力（含压差修正与节流） | > kN |
| > *q* | > Q | > 动压 | > kPa |
| > α | > ALP | > 总攻角 | > ° |
| > β | > BET | > 侧滑角（诊断量） | > ° |
| > υ | > PHI | > 当地程序俯仰角 | > ° |
| > ψ | > PSI | > 当地程序偏航角 | > ° |
| > γ | > THEfg | > 当地弹道倾角（绝对速度） | > ° |
| > *i* | > INC | > 轨道倾角 | > ° |
| > *n n n* x, y, z | > NX, NY, NZ | > 箭体系过载分量 | > g |
| > *c c* x, y | > --- | > 气动阻力 / 升力系数（查表） | > --- |
| > Ma | > Ma | > 马赫数 | > --- |
| > ηT | > Thr | > 节流比 | > --- |
| > *V*rel | > --- | > 相对大气速度 | > m/s |
| > *ρ*, *p*, *T*, *a* | > --- | > 大气密度 / 压强 / 温度 / 声速 | > kg/m³, Pa, K, m/s |
| > *μ*, RE, g₀, *ω*E, J2 | > --- | > 地球常数（见表 4-5） | > --- |
| > A₀ | > --- | > 发射方位角 | > ° |
| > *m*pl | > --- | > 入轨有效载荷 | > kg |
> 本赛题公式采用业内常规符号，数据文件列名沿用命题单位外协弹道数据口径，两者对照如上。
>
> 4.2 动力学方程、初始条件与事件处理
>
> 地心惯性系下的质心动力学方程：
>
> d*v*/d*t* = (*P* + *A*)/*m* + *g*, d*r*/d*t* = *v*, d*m*/d*t* = −*ṁ*e(*t*) (4-2)
>
> 其中 *P* 为推力矢量（方向由程序角给定，见 4.5 节），*A* 为气动力矢量（见 4.4 节），*g* 为引力加速度（见 4.3 节），*ṁ*e(t) 为按飞行阶段给定的推进剂秒流量。由于在地心惯性系中积分，方程中不含哥氏−2*mω*E ×*v* 与离心 −*mω*E ×(*ω*E ×*r*)惯性力项；若改用随地球转动的坐标系积分，则须显式补入这两项。
>
> 初始条件（发射瞬间t = 0）：
>
> *r*₀ = RE \[cosB₀ cosL₀, cosB₀ sinL₀, sinB₀\], *v*₀ = *ω*E × *r*₀ (4-3)
>
> 其中 B₀、L₀ 为发射点地理纬度与经度，*ω*E = 7.292115×10−5 rad/s。初始速度为地球自转引起的牵连速度（向东海阳发射场约 373 m/s），火箭相对地面从静止起飞。起飞推重比约 1.38，瞬时离地，故不设地面支撑段。
>
> 事件处理：飞行过程中存在一级关机（推进剂耗尽）、级间分离、二级一次点火、抛罩、二级一次关机、二级二次点火、燃尽（终端）等离散事件。事件时刻由状态触发（如推进剂余量过零、高度达 100 km），事件发生时质量与发动机参数瞬时切换。要求事件时刻定位精度优于0.1 s（见 4.8 节第 6 条）。
>
> 4.3 引力大气模型
>
> 引力默认取中心力：
*g*![](media/image4.png){width="0.4033672353455818in" height="0.3044520997375328in"}*r* (4-4)
> 其中 *μ* = 3.986004418×1014 m³/s²。作为拓展模块的精化内容，可计入地球非球形 J2 摄动，在地心惯性系中其笛卡尔形式为
![](media/image5.png){width="6.541597769028871in" height="0.42915135608048993in"}
> 其中 J2 = 1.082626×10−3，\[*x*, *y*, *z*\] = *r*。
>
> 大气采用 US Standard Atmosphere 1976（NOAA/NASA/USAF, 1976）------按几何高度取值（不作位势高度换算），直接以几何高度代入该标准的分层公式，86 km 以上密度取零、气动自动关闭。温度、压强与密度按该标准计算，声速与马赫数为
![](media/image6.png){width="6.549484908136483in" height="0.327998687664042in"}
> 其中 R = 287.05287 J/(kg·K)，*γ* = 1.4；*V*rel 为相对大气速度（见 4.4 节）。为便于各队自查大气实现，该标准密度在若干高度处为（各队实现与下表偏差应小于 1%）：0 km 1.225、11 km 0.3639、20 km
>
> 0.0880、32 km 0.01323、47 km 1.428×10−3、71 km 6.42×10−5（单位 kg/m³)。
>
> 4.4 推力与气动模型
>
> 推力：一级为液体发动机，推力随环境压强修正，全箭一级推力为
![](media/image7.png){width="6.546563867016623in" height="0.3829440069991251in"}
> 该式与物理式 *P* = + *S*e(*p*a − *p*e) 等价（对应一级全箭等效喷管出口面积 *S*e = (*P*vac − *P*sl)/*p*₀ ≈ 8.29 m² ,
>
> 单台约 1.18 m²（一级 7 台）），二者取其一即可。二级工作于高空，以真空推力为基准；一、二级均可在 52%\~100% 范围内节流，节流时推力与秒流量同比例缩放、比冲近似不变：
*P*T = *η*T *P*full, *ṁ*T = *η*T *ṁ*full, *η*T ∈ \[0.52, 1.0\] (4-8)
> 推进剂耗尽时推力与流量置零（耗尽关机）。
>
> 气动：气动系数取自 CFD 计算的全箭（带整流罩构型）结果，以气流坐标系给出，按二维表查表插值（竞赛简化口径）：
>
> · 阻力系数 *c*x(Ma, \|α\|)：二维表，格点 Ma（18 个）× \|α\|（7 个：0、1、2、4、8、10、12°) ;
>
> · 升力系数 *c*y(Ma, \|α\|)：同结构；α \< 0 时按轴对称性取 *c*x 不变、*c*y 反号，α = 0 时 *c*y = 0；
>
> 表值见附录表 A-3、表 A-4；Ma 与 α 方向均作线性插值。Ma 超界一律钳位、禁止外插：Ma \< 0.3 取Ma = 0.3 之值，Ma \> 10 取 Ma = 10 之值；\|α\| 超过 12° 按 12° 钳位（正常弹道不应达到）。参考面积 S = 21.24 m²；表值对应高度 H = 10 km 的粘性来流。
>
> 气动力按下式计算。先由相对大气速度 *v*rel = *v* − *ω*E × *r*得动压 *q* 与马赫数：
*q* ![](media/image8.png){width="0.4079615048118985in" height="0.39623687664041995in"}*V*rel2,*V*rel =\|*v*rel\|, Ma =*V*rel/*a* (4-9)
气动力合力以矢量式给出。取推力方向单位矢 ![](media/image9.png){width="7.172134733158356e-2in" height="0.18755905511811025in"}b，总攻角 α（定义见 4.5 节式 (4-12)），升力方向单位矢 ![](media/image10.png){width="7.010389326334208e-2in" height="0.18755905511811025in"} = normalize(![](media/image11.png){width="7.216207349081365e-2in" height="0.18755905511811025in"}b − cosα · ![](media/image12.png){width="7.348425196850393e-2in" height="0.18755905511811025in"}rel)（在推力与相对速度所张平面内、垂直于相对速度、指向推力一侧），则
*A* = *q*S(−*c*x ![](media/image13.png){width="7.303696412948381e-2in" height="0.18755905511811025in"}rel + *c*y ![](media/image14.png){width="6.967738407699038e-2in" height="0.18755905511811025in"}) (4-10)即阻力 *q*S*c*x 沿 −![](media/image15.png){width="7.303696412948381e-2in" height="0.18755905511811025in"}rel（气流系，向后），升力 *q*S*c*y 沿 ![](media/image16.png){width="6.967629046369204e-2in" height="0.18755905511811025in"}。该矢量式与坐标系选取无关，可直接在地心惯性系中叠加进式 (4-2)。
> 本模型在气动上的简化（均给出量级，便于各队对齐全口径）：①忽略侧向不对称气动力 *c*z------气动力只依赖总攻角 α , 不区分攻角与侧滑角的分解；偏航机动使推力方向偏离速度方向时以总攻角查表，横向不对称效应被忽略（若参赛队需精细处理横向机动，可自行补充三维气动并在报告中申报）。②忽略阻力高度修正 Δ*c*x(Ma, H)。③忽略发动机喷流对阻力的放大。三项合计对入轨载荷的影响在 1% 量级。
>
> ④抛罩后不区分外形：抛罩在 100 km（该处动压约 2 Pa），气动力已可忽略，故全程使用全箭气动表。
>
> 4.5 角度与过载定义
当地程序角。推力方向由当地程序俯仰角 υ(t) 与当地程序偏航角 ψ(t) 给定，二者在地心惯性系下、以
火箭当前位置的当地框架表达。取地心矢径单位矢 ![](media/image17.png){width="5.275371828521435e-2in" height="0.18755905511811025in"}= *r*/*r*，令 为瞄准方向 eA0在当地水平面内的投影
> 方向 ( = normalize\[eA0 − (eA0 · ![](media/image18.png){width="5.372703412073491e-2in" height="0.18755905511811025in"})![](media/image19.png){width="5.372703412073491e-2in" height="0.18755905511811025in"}\]），ş = ![](media/image20.png){width="5.389326334208224e-2in" height="0.18755905511811025in"} × ，则
b= sinυ· ![](media/image21.png){width="5.305774278215223e-2in" height="0.18755905511811025in"}+cosυ\[cosψ·+sinψ·ş\] (4-11)
> υ 为推力方向与当地水平面的夹角（垂直上升 90° , 转平后趋近 0°) ; ψ 为推力方向水平投影相对瞄准方向投影的偏角，ψ ≡ 0 表示沿瞄准铅垂面飞行。该口径的当地水平面可直接由状态量 *r* 算出，参赛队无需坐标变换。程序角以 (υ, ψ) 两通道节点表参数化并提交（输出列名 PHI/PSI，见第三章表 3-6）。
>
> 瞄准方向与发射方位角。发射方位角 A₀ 为瞄准方向与正北方向的夹角（向东为正），是设计变量；瞄准方向单位矢 eA0 由发射点位置与 A₀ 确定（见附录 D.2）。
>
> 攻角与侧滑角。总攻角为推力方向与相对大气速度方向的夹角：
>
> α = arccos(![](media/image22.png){width="7.237314085739283e-2in" height="0.18755905511811025in"}b · ![](media/image23.png){width="7.369969378827647e-2in" height="0.18755905511811025in"}rel) ∈ \[0°, 180°\] (4-12)
>
> 两张气动表（表 A-3、表 A-4）即以该角查值（表中 α 为非负值，无需符号约定）。输出列 ALP 即此角。
>
> 侧滑角 β（输出列 BET，诊断量，不参与气动力计算）：取推力铅垂面法向 şp = normalize(![](media/image24.png){width="7.247812773403324e-2in" height="0.18755905511811025in"}b × ![](media/image17.png){width="5.345144356955381e-2in" height="0.18755905511811025in"})，则
>
> β = arcsin(![](media/image25.png){width="7.303696412948381e-2in" height="0.18755905511811025in"}rel · şp) (4-12)
>
> β 反映相对速度偏离推力铅垂面的横向偏角：沿瞄准铅垂面飞行时 β ≈ 0；采用偏航机动时 β 增大，供横向机动分析与结果核查使用。本模型气动力只依赖总攻角 α , 横向不对称气动力被忽略（见 4.4 节简化①)。
>
> 弹道倾角与终端倾角。当地弹道倾角 γ（绝对速度）为
γ= arcsin![](media/image26.png){width="0.45824693788276466in" height="0.2805457130358705in"} (4-13)
> 终端轨道倾角由终端位置与速度矢量计算：
>
> ![](media/image27.png){width="6.537798556430446in" height="0.41695866141732285in"}
>
> 500 km 圆轨道速度（优化目标 max *m*pl 的完整列式见 4.6 节）：
>
> ![](media/image28.png){width="6.538382545931759in" height="0.32100831146106734in"}
>
> 过载。过载为视加速度（非引力外力产生的加速度）在箭体系的分量除以 g₀ :
>
> *Ẇ* ![](media/image29.png){width="1.1580304024496937in" height="0.36234689413823273in"} (4-16)
>
> 提交文件中给出其箭体系分量 *n*x、*n*y、*n*z（输出列名 NX/NY/NZ）。引力为体积力，均匀作用于每个质量微元、不产生结构内力，故不计入过载------这也是箭体强度与有效载荷受载的判定依据。
>
> 4.6 优化问题列式
>
> 综合上述，核心任务的优化问题可写成如下形式。
>
> 设计变量
>
> *u* = {υ(t), ψ(t) 的节点值, A₀, *t*b1, *t*coast, *t*T,1, *t*T,2, 关机方式, ηT,1(t), ηT,2(t)（可选）} (4-17)
>
> 其中 υ、ψ 两通道节点总数不超过 12（见表 4-4）；*t*b1 为二级一次点火时长，*t*coast 为滑行时长，A₀ 为发射方位角，ηT,1(t)、ηT,2(t) 为一、二级节流剖面（可选）。
>
> 目标函数
>
> max *m*pl(*u*) (4-18)
>
> 约束
>
> 1\. 动力学约束：式 (4-2)\~(4-4)［(4-5) 为拓展模块 J2］，以及质量与事件约束；
>
> 2\. 终端约束：表 4-2 四项（终端时刻为二级推进剂耗尽时刻）；
>
> 3\. 过程约束：表 4-3（动压、攻角、过载）；
>
> 4\. 控制约束：表 4-4（攻角变化率、节点数、节流范围）；
>
> 5\. 时序约束：抛罩高度与\"关机---分离---点火\"固定时延（见 4.8 节第 3 条）。
| > 求解结构提示：推荐\"外层载荷二分、内层弹道配平\"的两层结构：内层对给定载荷调整程序节点与时序以闭合终端高度、弹道倾角与轨道倾角（多点边值问题可用最小二乘打靶或 SLSQP）；外层二分有效载荷使终端速度恰达圆轨道速度。亦可用直接配点法（CasADi、GEKKO 等）对上述问题一次性求解。 |
| > 4.7 约束条件 |
| |
| 终端约束（入轨点：二级燃尽时刻） |
| > 约束 | > 表达式 | > 限值 |
| > 终端高度 | > \ | Altitude_f − 500 km\ | ≤ 10 km | > --- |
| > 终端速度（惯性） | > \ | VI_f − V_circ\ | ≤ 50 m/s | --- |
| > 终端弹道倾角（绝对速度） | > \ | γ_f\ | ≤ 0.5° --- |
| > 终端轨道倾角 | > \ | i_f − 55°\ | ≤ 0.5° --- |
| |
| > 过程约束（全程） |
| > 约束 | > 表达式 限值 |
| > 动压 | > max q(t) ≤ 40 kPa --- |
| > 攻角（跨声速段 0.8≤Ma≤1.4） | > max \ | α(t)\ | ≤ 3° --- |
| > 攻角（其他段） | > max \ | α(t)\ | ≤ 8° --- |
| > 轴向过载（一级飞行段） | > max nx ≤ 4 g --- |
| > 轴向过载（二级飞行段） | > max nx ≤ 12 g --- |
| > 法向过载 | > max \ | ny\ | ≤ 2 g --- |
| > 控制约束 |
| > 约束 | > 限值 说明 |
| > 攻角变化率 \ | dα/dt\ | > 指令攻角的速率上限；核验以traj表 ALP ≤ 5°/s |
| > |
| > 列逐差近似 |
| > 程序角节点数 | > 程序俯仰与偏航两通道节点总数（可不等 |
| > ≤ 12 节点数，合计计数），节点间线性插值 |
| > （样条须申报） |
| > 推力节流范围 | > 一、二级均可节流；节流时推力与秒流量 |
| > 52%\~100% 同比例缩放、比冲近似不变；节流剖面可 |
| > 作为设计变量 |
> 说明：一级飞行段轴向过载4 g 的限值在全推力耗尽关机方案下不可自然满足（燃尽端过载约 5.8 g），参赛队须通过节流（或提前关机）实现过载管理------这是核心任务的固有设计点之一。
>
> 4.8 统一约定与常数
>
> 1\. 地球与物理常数见表 4-5；官方模型为球型地球中心引力 + 地球自转（初始牵连速度与气动相对速度项）；J2 为拓展模块精化内容，不计入官方模型。
>
> 2\. 发射方位角 A₀ 为设计自由度，不预设；发射点固定为海阳（N 36.633°, E 121.198°)。
>
> 3\. 质量事件时序：一级可用推进剂耗尽自动关机，4 s后级间分离（抛弃一级全部剩余质量 45t），再6 s 后二级一次点火；高度达 100 km 抛罩（抛弃整流罩 2.0 t）；二级推进剂在两次点火间自由分配，耗尽即终端。关机与点火时序（一级关机方式、一次点火时长、滑行时长）除上述固定时延外均为设计自由度。
>
> 4\. 质量处理：各级仅\"可用推进剂\"参与燃烧，燃烧结束后该级剩余质量不再变化------一级在级间分离时整体抛离，二级随箭体保留至终端（计入终端质量）。
>
> 5\. 本赛题不设热流密度约束（500 km 圆轨道上升段驻点热流远低于材料限值，不构成设计约束），亦不考核落区安全。
>
> 6\. 数值积分方法与步长不限，但须保证事件（关机、分离、抛罩）时刻定位精度优于 0.1 s，并申报积分方法与步长。
>
> 常数与约定值
| > 常数 | > 数值 | > 常数 | > 数值 |
| > 地球引力常数 *μ* | > 3.986004418×1014 m³/s² | > 参考重力加速度 g₀ | > 9.80665 m/s² |
| > 地球平均半径 RE | > 6378137 m | > 海平面压强 *p*₀ | > 101325 Pa |
| > 地球自转角速度 *ω*E | > 7.292115×10−5 rad/s | > 赤道自转线速度 | > 465.1 m/s |
| > J2 项（拓展模块精化） | > 1.082626×10−3 | > 目标轨道 | > 500 km，55° |
| > 气体常数 R（空气） | > 287.05287 J/(kg ·K) | > 比热比 *γ*（空气） | > 1.4 |
| > 发射点（海阳） | > N 36.633°, E 121.198° | > 参考面积 S | > 21.24 m² |
| > 五、评分细则 |
| > |
| > 5.1 评分框架（百分制） |
| > |
| > 评分维度 |
| > 维度 | > 分值 | > 评分要点 |
| > 模型正确性 | > 15 | > 坐标系与方程完整正确，单位制一致，结果自洽（质量收支闭合、终端轨道根数合理）；积分与事件定位精度 |
| > 约束满足 | > 20 | > 终端与过程约束的满足程度与裕度；控制约束（攻角变化率、参数化节点数、节流范围）；依据 traj 与 program 表核验 |
| > 载荷能力 | > 40 | > 有效提交的入轨载荷按全体有效提交归一化（见 5.2） |
| > 方法创新性 | > 15 | > 参数化与优化算法选择、损失分解、敏感性分析；拓展模块成果计入本维度 |
| > 报告与代码质量 | > 10 | > 结构完整、图表规范、代码可复现（一键运行、随机种子固定） |
> 5.2 有效提交与载荷得分
>
> 1\. 有效提交：四项终端约束（表 4-2）全部满足，且过程约束（表 4-3）各项越界幅度均不超过2% 的提交。
>
> 2\. 带缺陷提交：终端约束满足、过程约束存在越界幅度 2%\~10% 的提交，计入排名但载荷维度得分乘 0.8，约束维度按幅度扣分（细则由评审组统一裁定）；越界超过 10% 的提交不参与载荷维度评分（该维度计 0 分）。
>
> 3\. 载荷归一化：设某队有效载荷为 m，m_best 与 m_min 分别为全部有效提交中的最大值与最小值。有效提交不少于 3 队时得分 = 16 + 24×(m \_ m_min)/(m_best \_ m_min)（保底 16 分，最高 40 分）；有效提交恰为 2 队时得分分别为 40 与 26；仅 1 队有效时该队得 40 分；无有效提交时该维度按终端偏差接近程度评 0\~16 分，由评审组统一裁定。
>
> 4\. 同分裁决：依次比较方法创新性得分、约束裕度总和、仿真运行时长。
>
> 5.3 扣分与核查规则
>
> 1\. 方程缺项（如漏引力、漏气动力、质量方程错误）每项扣 3 分（维度一内）；单位错误每处扣 2分；
>
> 2\. 代码无法一键运行扣5 分；缺关键图表每项扣 1 分；
>
> 3\. 全部量化指标以提交的四份 CSV（traj、orbit、events、program）复算为准，四者必须自洽；组委会保留用参赛队代码复跑核验的权利，复跑结果或复算结果与提交数据不一致的以复算/复跑为准并酌情扣分。
>
> 六、赛题难点分析
>
> 6.1 多约束强耦合
>
> 动压峰值段恰落在跨声速区，而跨声速区正是气动系数变化最剧烈、攻角限值最严（3°) 的区段。压低攻角会削弱转弯能力、增大重力损失；加快转弯能减损却抬升动压与法向过载；节流能压过载但延长飞行时间。这组矛盾无法靠单一参数调节化解，必须在参数空间中整体寻优。一级 4g 轴向过载与耗尽关机的冲突（4.7 节说明）进一步要求把节流或关机策略纳入设计。
>
> 6.2 非凸性与初值敏感
>
> 飞行程序的微小变化会引起终端状态的显著漂移。以最简单的重力转弯为例（以纵向平面近似所作的定性扫描仅作说明）：转弯俯仰角在86°\~84° 区间内变化，一级关机点弹道倾角从约 2° 变到40° 再降到23° , 82° 时弹道将俯冲回稠密大气。优化问题因此高度非凸、初值敏感，直接把终端约束扔给通用求解器往往不收敛，需要合理的初值生成（如重力转弯打靶）与分层求解策略。
>
> 6.3 能量分配、方位角与点火时序
>
> 二级推进剂在两次点火之间的分配（一次点火时长）与滑行时长共同决定滑行段远地点高度与二次点火点的位置，进而决定燃尽时刻能否恰好满足高度、速度、弹道倾角与轨道倾角四个终端条件。其中轨道倾角主要受发射方位角与地球自转导致的轨迹面偏转共同影响，方位角须与能量分配联合整定；偏航程序进一步提供了独立于能量分配的倾角闭合手段（横向机动），使该组约束的可行域与求解难度同时上升。这是典型的多点边值问题，可行域狭窄是本赛题区分度最集中的环节之一。
>
> 6.4 终端精度与数值精度
>
> 终端速度容差 50 m/s 相对总速度约 7.6 km/s 0.65%，对积分精度、事件定位精度与优化收敛精度都提出要求。积分容差设置过松会使目标函数带噪声、优化器假收敛；分离、抛罩等质量突变事件若不精确定位会引入系统误差。
>
> 6.5 稀薄过渡区处理
>
> 80\~100 km 高度连续流假设开始失效，但 86 km 处直接截断大气与平滑外推会带来不同的载荷结果。本赛题统一约定 86 km 以上气动为零，参赛队在此约定下仍需处理好截断点附近攻角指令的连续性，避免指令跳变违反攻角变化率约束。
>
> 七、建议技术路径与基准算例
>
> 7.1 总体技术路线
>
> 1\. 初值生成：以重力转弯（零攻角）加初始转弯程序获得可行弹道。重力转弯对初始转弯角高度敏感（见 6.2），建议以小步长扫描确定使一级关机点弹道倾角落在 20°\~30° 的初始转弯量；
>
> 2\. 参数化：以程序俯仰角与偏航角两通道的分段线性节点（合计不超过 12 个）为设计变量，辅以发射方位角、二级一次点火时长与滑行时长；
>
> 3\. 求解结构：推荐\"外层载荷二分、内层弹道配平\"的两层结构：内层以方位角与点火时序等参数闭合终端高度、弹道倾角与轨道倾角（多点边值问题可用最小二乘打靶或 SLSQP），外层二分有效载荷使终端速度恰达圆轨道速度；亦可用直接配点法（CasADi、GEKKO 等）一次性求解；
>
> 4\. 验证：质量收支闭合校核、齐奥尔科夫斯基公式量级校核、约束曲线目检（动压-马赫、过载-时间）与数据包基准弹道对数。
>
> 7.2 基准弹道数据
>
> 数据包随附基准弹道数据（弹道时间序列、入轨点轨道根数、飞行特征点，见表 3-1），可用于参赛程序的对数校核。基准弹道由未充分优化的保守飞行程序给出，其主要特征如下（详细时序见附录 B）：
>
> 基准弹道关键指标
| > 指标 | > 数值 | > 指标 | > 数值 |
| > 入轨有效载荷 mpl | > 8215 kg | > 终端时刻 tf | > 720.2 s |
| > 终端高度 Altitude_f | > 499.8 km | > 终端速度偏差 dV | > 0.5 m/s |
| > 终端弹道倾角 γf | > \_0.053° | > 终端轨道倾角if | > 55.000° |
| > 发射方位角 A0 | > 42.94° | > 动压峰值 Q_peak | > 35.5 kPa |
| > 轴向过载峰值 NX_peak_1（节流管理） | > 4.0 g | > 轴向过载峰值 NX_peak_2 | > 6.84 g |
| > 法向过载峰值 NY_peak | > 0.01 g | 攻角峰值 ALP_peak（大气段 / 跨声速） | > 0.98° / 0.55° |
| > 节流比最低值 throttle_min | > 69% | > 马赫数峰值 Ma_peak | > 10.0 |
| > 终端偏心率 ef | > 0.00093 | > 二级一次点火 / 滑行时长 | > 166.2 / 352.1 s |
| > 基准弹道采用重力转弯为主体的保守飞行程序，未做充分优化，核心任务存在明确的载荷提升空间（参赛队的优化成果应显著高于基准值）。 |
| |
| 插 图（由 基 准 弹 道 计 算 生 成）：图 7-1 基 准 弹 道 高 度 - 速 度 剖面（事 件 标 注）：基 础 模 型V2/output/fig_traj_hv.png；图 7-2 高度与速度时间历程：基础模型V2/output/fig_traj_ht.png；图 7-3 动压-马赫数与攻角时间历程：基础模型V2/output/fig_q_alpha.png；图 7-4 过载时间历程与质量/推力时间历程：基 础 模 型 V2/output/fig_load_mass.png；图 7-5 程 序 俯 仰 角 与 弹 道 倾 角：基 础 模 型V2/output/fig_pitch.png；图 7-6 轨道倾角收敛（终端 55.0°)：基础模型V2/output/fig_inclination.png。 |
| |
| > 7.3 实现框架示意 |
| > |
| > 针对第四章的官方方程右端函数，实现框架示意（非完整可运行代码）如下（状态为地心惯性系位置、速度与质量，全程三维；程序俯仰角由节点表插值给出）： |
| > 1 OMEGA = array(\[0, 0, 7 .292115e-5\]) \# 地球自转 (rad/s) |
| > |
| > 2 r0, v0, eA0 = launch_geometry(lon0, lat0, A0) \# 发射点位置/牵连速度/瞄准方向3 |
| > |
| > 4 def rhs(t, y, mode) : |
| > |
| > 5 pos, vel, m = y\[0:3\], y\[3:6\], y\[[6](#bookmark39)\] |
| > |
| > 6 r = norm(pos); rhat = pos / r; h = r - RE |
| > |
| > 7 rho, a_sr, p = atmos(h) \# ISA 1976(86 km 以上为 0) |
| > |
| > 8 vrel = vel - cross(OMEGA, pos) \# 相对大气速度 |
| > |
| > 9 Vr = norm(vrel) |
| > |
| > 10 that = thrust_dir(t, rhat, A0) \# 程序俯仰/偏航角表 -\> 推力方向(当地框架 ,式 4-11) |
| > |
| > 11 T, thr, mdot = thrust(t, h, mode) \# 推力压力修正 + 限过载节流 |
| > |
| > 12 Q = 0 .5 \* rho \* Vr \* Vr |
| > |
| > 13 Cx, Cy, S = aero_coef(Vr / a_sr, alpha_of(that, vrel)) \# 查表 A-3/A-4,全程全箭构型 (S = 21 .24 m²) |
| > |
| > 14 R = -Q\*S\*Cx\*vrel/Vr + Q\*S\*Cy\*side_of(that, vrel) \# 阻力 + 升力 |
| > |
| > 15 return concat(\[vel, (T\*that + R)/m - MU\*pos/r\*\*3, \[-mdot\]\]) \# 状态 \[r, v, m\],式 (4-1) |
> 注：本节仅给出方程级实现示意。基础模型代码是否随数据包发布以数据包 README 为准；无论是否提供，参赛队均可依据本章方程自行实现。
>
> 八、命题单位与工程背景
>
> 8.1 命题单位简介
>
> 千亿航天（北京）科技有限公司从事中小型液体运载火箭的总体设计与工程研制，技术方向为两级液氧/甲烷运载火箭及其一子级可复用技术。本赛题的数据规范、约束体系与求解流程均取自命题单位现役的弹道设计与运载能力评估工作，参赛过程即体验真实型号的弹道设计流程。
>
> 8.2 工程技术路线
>
> 命题单位在方案阶段的弹道与运力工作采取两级方式：先以理想速度链加损失预算做快速估算，完成多轨道、多构型的运力摸底；再以三自由度质点弹道模型做数值仿真与约束优化，确定飞行程序与入轨方案。仿真模型经飞行试验数据修正，两者相互校核。
>
> 8.3 赛题与工程实践的对应
>
> 赛题要素与工程环节对应关系
| > 赛题要素 | > 工程环节 |
| > 基准弹道（对数用） | > 标准弹道建立与总体参数闭合校核 |
| > 多约束飞行程序优化（核心任务） | > 主动段弹道设计与运载能力评估 |
| > 一级过载管理与节流 | > 结构载荷边界下的推力剖面设计 |
| > 两次点火与滑行时序 | > 上面级能量管理与入轨精度配平 |
| > 发射方位角与倾角闭合 | > 发射方位角设计与入轨倾角保证 |
| > 回收预留与运力损失（拓展模块） | > 一子级可复用任务的运力折中 |
| > 风扰动蒙特卡洛（拓展模块） | > 入轨散布与约束越界概率评估 |
| > 附录A 火箭参数表 |
| > |
| > 以下为建模与弹道计算所需的全部火箭参数，与数据包 rocket_params.txt 完全一致。表中只给出计算直接使用的量，不单列可由这些量导出的中间量。 |
| > |
| > 质量参数 |
| > 参数 | > 一级 | > 二级 | > 说明 |
| > 级总质量（kg） | > 385000 | > 70000 | > 1)级总质量均为该级单独一级的总质量（含该级结构、增压气体与全部加注推进剂，即非 \"一级起飞\"总质量）；起飞总质量 = 一级级总质量 + 二级级总质量 +整流罩 + 有效载荷；2)整流罩列于二级 |
| |
| > 可用推进剂（kg） | > 340000 | > 63000 | > 栏，安装于二级箭体之上、随二级飞 |
| > |
| > 行、在 100 km 抛离，不计入二级级总质量，单独计列；3)各级燃烧结束后的剩余质量 = 该级级总质量 一 该级可用推 |
| |
| > 整流罩（kg） | > --- | > 2000 | > 进剂（一级 45 t、二级 7 t），此后该级质量不再变化。 |
| > 推进参数（全箭） |
| > 参数 | > 一级 | > 二级 | > 说明 |
-------------------------------------------------------------------------------------
海平面推力 Psl（kN） **6,300.00** \- 用于式 (4-7) 的高度压力修正
------------------------ -------------- ------------ --------------------------------
真空推力 Pvac（kN） 7,140.00 1,020.00 二级工作于高空，按真空推力基准
海平面比冲 Isp,sl（s） 290.00 \- \-
真空比冲 Isp,vac（s） 329.00 329.00 \-
-------------------------------------------------------------------------------------
| > 秒流量 *m*（kg/s） | > 2213 | 316 | > 与推力、比冲自洽：*m* = T/(Isp · g₀) |
| > 推力调节范围 | > 52%\~100% | 52%\~100% | > 节流时推力与秒流量同比例缩放、比冲近似不变 |
| > 发动机台数 | > 7 | 1 | > 一级单台海平面推力 900kN，二级单台真空推力 1020kN |
| > 点火次数 | > 1 | 2 | > （推进剂共用）参考面积 S = 21.24 m²（见表 4-5） |
<table>
<colgroup>
<col style="width: 6%" />
<col style="width: 5%" />
<col style="width: 6%" />
<col style="width: 13%" />
<col style="width: 13%" />
<col style="width: 13%" />
<col style="width: 6%" />
<col style="width: 6%" />
<col style="width: 4%" />
<col style="width: 8%" />
<col style="width: 3%" />
<col style="width: 11%" />
</colgroup>
<thead>
<tr class="header">
<th colspan="12"><blockquote>
<p>全箭阻力系数 <strong>c_x(Ma, α)</strong>（气流系；<strong>α</strong> 取绝对值，负 <strong>α</strong> 同值）</p>
</blockquote></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td colspan="2"><blockquote>
<p><strong>Ma \ α</strong> ( <strong>°</strong>)</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p><strong>0 1 2 4</strong></p>
</blockquote></td>
<td colspan="2"><blockquote>
<p><strong>8</strong></p>
</blockquote></td>
<td colspan="2"><blockquote>
<p><strong>10</strong></p>
</blockquote></td>
<td><blockquote>
<p><strong>12</strong></p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>0.3</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.21258 0.21284 0.22049 0.23581</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.34718</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.44987</p>
</blockquote></td>
<td><blockquote>
<p>0.55256</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>0.5</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.21278 0.21281 0.22220 0.24099</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.35985</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.46769</p>
</blockquote></td>
<td><blockquote>
<p>0.57554</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>0.7</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.21616 0.21716 0.22905 0.25282</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.38836</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.51013</p>
</blockquote></td>
<td><blockquote>
<p>0.63190</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>0.8</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.25149 0.25289 0.26600 0.29221</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.43666</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.56396</p>
</blockquote></td>
<td><blockquote>
<p>0.69127</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>0.9</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.35145 0.35375 0.36755 0.39515</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.55535</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.70870</p>
</blockquote></td>
<td><blockquote>
<p>0.86206</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>1.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.54648 0.54857 0.56272 0.59101</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.77266</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.93591</p>
</blockquote></td>
<td><blockquote>
<p>1.09915</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>1.1</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.65325 0.65471 0.66902 0.69766</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.87363</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.02943</p>
</blockquote></td>
<td><blockquote>
<p>1.18721</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>1.2</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.70052 0.70272 0.71681 0.74501</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.91386</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.06139</p>
</blockquote></td>
<td><blockquote>
<p>1.20892</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>1.3</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.71761 0.71928 0.73378 0.76278</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.92819</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.06479</p>
</blockquote></td>
<td><blockquote>
<p>1.20139</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>1.4</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.72334 0.72553 0.73953 0.76752</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.92338</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.04994</p>
</blockquote></td>
<td><blockquote>
<p>1.17651</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>1.7</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.69428 0.69591 0.71022 0.73883</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.87669</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.99315</p>
</blockquote></td>
<td><blockquote>
<p>1.10961</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>2.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.65708 0.66020 0.67282 0.69805</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.82270</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.92724</p>
</blockquote></td>
<td><blockquote>
<p>1.03177</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>3.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.55814 0.56087 0.57087 0.59087</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.69191</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.80153</p>
</blockquote></td>
<td><blockquote>
<p>0.91114</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>4.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.48940 0.50153 0.51085 0.52948</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.62110</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.72416</p>
</blockquote></td>
<td><blockquote>
<p>0.82723</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>5.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.46315 0.47401 0.48206 0.49816</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.58586</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.67905</p>
</blockquote></td>
<td><blockquote>
<p>0.77224</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>6.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.44796 0.45601 0.46322 0.47763</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.55920</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.64685</p>
</blockquote></td>
<td><blockquote>
<p>0.73450</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>8.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.45998 0.46332 0.47091 0.48609</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.56556</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.65072</p>
</blockquote></td>
<td><blockquote>
<p>0.73587</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>10.0</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.45616 0.45901 0.46585 0.47954</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.55401</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.63601</p>
</blockquote></td>
<td><blockquote>
<p>0.71801</p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>全箭升力系数</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p><strong>c_y(Ma, α)</strong>（气流系；<strong>α &lt; 0</strong> 时取反号，<strong>α = 0</strong> 时为零）</p>
</blockquote></td>
<td colspan="2"></td>
<td colspan="2"></td>
<td></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p><strong>Ma \ α</strong> ( <strong>°</strong>)</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p><strong>0 1 2 4</strong></p>
</blockquote></td>
<td colspan="2"><blockquote>
<p><strong>8</strong></p>
</blockquote></td>
<td colspan="2"><blockquote>
<p><strong>10</strong></p>
</blockquote></td>
<td><blockquote>
<p><strong>12</strong></p>
</blockquote></td>
</tr>
<tr class="even">
<td colspan="2"><blockquote>
<p>0.3</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.00000 0.13360 0.26403 0.52491</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.14666</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.46513</p>
</blockquote></td>
<td><blockquote>
<p>1.78361</p>
</blockquote></td>
</tr>
<tr class="odd">
<td colspan="2"><blockquote>
<p>0.5</p>
</blockquote></td>
<td colspan="5"><blockquote>
<p>0.00000 0.14055 0.27516 0.54438</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.20190</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.52852</p>
</blockquote></td>
<td><blockquote>
<p>1.85514</p>
</blockquote></td>
</tr>
<tr class="even">
<td>0.7</td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.15027</p>
</blockquote></td>
<td><blockquote>
<p>0.29844</p>
</blockquote></td>
<td><blockquote>
<p>0.59477</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.32176</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.68939</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.05701</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>0.8</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.15580</p>
</blockquote></td>
<td><blockquote>
<p>0.31159</p>
</blockquote></td>
<td><blockquote>
<p>0.62316</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.39706</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.76495</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.13285</p>
</blockquote></td>
</tr>
<tr class="even">
<td><blockquote>
<p>0.9</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.14989</p>
</blockquote></td>
<td><blockquote>
<p>0.31500</p>
</blockquote></td>
<td><blockquote>
<p>0.64521</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.49348</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.98172</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.46996</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>1.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.14307</p>
</blockquote></td>
<td><blockquote>
<p>0.31343</p>
</blockquote></td>
<td><blockquote>
<p>0.65415</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.59418</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.07562</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.55707</p>
</blockquote></td>
</tr>
<tr class="even">
<td><blockquote>
<p>1.1</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.13246</p>
</blockquote></td>
<td><blockquote>
<p>0.30259</p>
</blockquote></td>
<td><blockquote>
<p>0.64284</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.60853</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.02296</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.43739</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>1.2</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.12500</p>
</blockquote></td>
<td><blockquote>
<p>0.29221</p>
</blockquote></td>
<td><blockquote>
<p>0.62663</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.43851</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.86287</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.28724</p>
</blockquote></td>
</tr>
<tr class="even">
<td><blockquote>
<p>1.3</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.12105</p>
</blockquote></td>
<td><blockquote>
<p>0.28305</p>
</blockquote></td>
<td><blockquote>
<p>0.60704</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.36841</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.75100</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>2.13360</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>1.4</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.12351</p>
</blockquote></td>
<td><blockquote>
<p>0.27416</p>
</blockquote></td>
<td><blockquote>
<p>0.57546</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.29356</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.64011</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.98666</p>
</blockquote></td>
</tr>
<tr class="even">
<td><blockquote>
<p>1.7</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.11254</p>
</blockquote></td>
<td><blockquote>
<p>0.24659</p>
</blockquote></td>
<td><blockquote>
<p>0.51470</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.13957</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.45502</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.77047</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>2.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.10534</p>
</blockquote></td>
<td><blockquote>
<p>0.22346</p>
</blockquote></td>
<td><blockquote>
<p>0.45969</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.02846</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.30717</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.58588</p>
</blockquote></td>
</tr>
<tr class="even">
<td><blockquote>
<p>3.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.08360</p>
</blockquote></td>
<td><blockquote>
<p>0.17816</p>
</blockquote></td>
<td><blockquote>
<p>0.36727</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.83273</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.17163</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.51053</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>4.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.07109</p>
</blockquote></td>
<td><blockquote>
<p>0.14994</p>
</blockquote></td>
<td><blockquote>
<p>0.30766</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.73658</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.05938</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.38218</p>
</blockquote></td>
</tr>
<tr class="even">
<td><blockquote>
<p>5.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.06276</p>
</blockquote></td>
<td><blockquote>
<p>0.13268</p>
</blockquote></td>
<td><blockquote>
<p>0.27252</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.68844</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.96346</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.23847</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>6.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.05626</p>
</blockquote></td>
<td><blockquote>
<p>0.11906</p>
</blockquote></td>
<td><blockquote>
<p>0.24468</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.63047</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.87916</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.12785</p>
</blockquote></td>
</tr>
<tr class="even">
<td><blockquote>
<p>8.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.05161</p>
</blockquote></td>
<td><blockquote>
<p>0.11064</p>
</blockquote></td>
<td><blockquote>
<p>0.22871</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.55821</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.78516</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>1.01211</p>
</blockquote></td>
</tr>
<tr class="odd">
<td><blockquote>
<p>10.0</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.00000</p>
</blockquote></td>
<td><blockquote>
<p>0.04653</p>
</blockquote></td>
<td><blockquote>
<p>0.09936</p>
</blockquote></td>
<td><blockquote>
<p>0.20501</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.50019</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.71637</p>
</blockquote></td>
<td colspan="2"><blockquote>
<p>0.93254</p>
</blockquote></td>
</tr>
</tbody>
</table>
> 说明：1)表值对应高度 H = 10 km 的粘性来流，来自命题单位全箭 CFD 气动计算结果；2)插值、钳位与符号规则见4.4节；3)抛罩后不区分外形，全程使用本表；4)本表省略侧滑气动力 cz、阻力高度修正与喷流放大（见 4.4 节简化的量级说明）。
附录B 基准飞行程序与基准算例
> B.1 基准飞行程序
>
> 基准飞行程序以当地程序角随时间的分段线性节点表给定（数据包 baseline_pitch_program.csv，节点距0.5\~1 s）。基准弹道沿瞄准铅垂面飞行，故偏航程序 PSI 整列为 0。其构成为：垂直上升段（0\~10 s，当地俯仰角 90°)、初始转弯段（10\~25 s，当地俯仰角线性降至 84.4° )、重力转弯跟随段（俯仰角跟随弹道倾角，攻角近似为零）、二次点火段（点火于滑行至近拱点后进行，点火时程序俯仰角经 10 s斜坡由 0.75° 变至 2.45°（斜坡增量 2.0°、速率 0.2°/s ) , 该抬升使飞行攻角保持 1.6°\~3.0° , 用于闭合终端弹道倾角 γf）。二级一次点火时长 166.2 s , 滑行时长 352.1 s , 发射方位角 42.94°。下表为节点摘录（按表插值取值，完整表见数据包）：
>
> 基准程序当地俯仰角 **PHI** 节点摘录（**PSI** 整列为 **0**）
| > **t (s)** | > **PHI (°)** | > **t (s)** | > **PHI (°)** | > **t (s)** | > **PHI (°)** |
| > 0 | > 90.00 | > 150 | > 29.49 | > 450 | > 7.74 |
| > 10 | > 90.00 | > 200 | > 22.19 | > 500 | > 6.31 |
| > 15 | 88.13 | 250 | 16.40 | > 550 | 4.85 |
| > 20 | > 86.75 | > 300 | > 12.45 | > 600 | > 3.37 |
| > 30 | > 83.25 | > 400 | > 9.13 | > 687.0 | > 0.75 |
| > 35 | > 79.33 | > 425 | > 8.44 | > 697.0 | > 2.45 |
| > 50 | > 70.01 | > 720.2 | > 2.13 |
| > 100 | > 42.68 |
| > B.2 基准弹道飞行时序 |
| > |
| > 基准弹道飞行时序事件 |
| > 事件 | > 时刻 **(s)** | > 事件 | > 时刻 **(s)** |
| > 一级关机（MECO） | > 158.7 | > 二级一次关机 | > 334.9 |
| > 级间分离 | > 162.7 | > 滑行段时长 | > 352.1 s |
| > 抛整流罩（100 km） | > 165.1 | > 二级二次点火 | > 687.1 |
| > 二级一次点火 | > 168.7 | 入轨（二级燃尽） | > 720.2 |
> 基准弹道完整时间序列见数据包 ref_trajectory.csv，基准解的入轨点轨道根数与飞行特征点分别见ref_orbit.csv、ref_events.csv（列定义同表 3-4、表 3-5），均随数据包提供（见表 3-1）。
附录C 提交物格式规范
> 1\. 文件命名：report\_ 队号 .pdf、code\_ 队号 .zip、traj\_ 队号 .csv、orbit\_ 队号 .csv、events\_ 队号 .csv、program_队号.csv、figs_队号.zip（队号为组委会分配的参赛编号）；
>
> 2\. 计量单位与编码：除特别说明外采用 SI 单位，角度以度（deg）给出；全部 CSV 为 UTF-8 编码、英文逗号分隔、首行为含单位的列名（见表 3-3\~表 3-6）；位置与速度为地心惯性系分量，星下点经纬度为地球固连量；
>
> 3\. 可复现性：代码固定随机种子（如 42），在常规个人计算机上单次完整求解不超过 30 分钟
>
> 4\. 第三方库：Python 限 NumPy/SciPy/Matplotlib/pandas/CasADi/GEKKO，MATLAB 限基础包与优化工具箱；使用其他库须在报告中申报；
>
> 5\. 报告语言为中文，图表须有编号与标题，引用数据须注明来源（数据包或自算）。
>
> 附录D 坐标系与辅助换算
>
> 本附录给出官方模型所用坐标系的定义与几项辅助换算，供参赛队实现与结果核对时使用。
>
> D.1 坐标系定义
>
> 本赛题只需一套坐标系：地心惯性系（ECI）------原点在地心，Z 轴沿地球自转轴，X 轴指向发射时刻的本初子午线方向（即与发射瞬间的地固系重合），此后不随地球转动。官方模型的动力学积分与提交的数据文件均在该系中进行，二者同系，无需换算。
>
> 箭体系仅用于定义气动力的作用方向：原点在质心，x 轴沿箭体纵轴（即推力方向）。因不建立姿态动力学，只有 x 轴方向（以及由推力方向与相对速度所张成的平面）参与计算，详见4.4、4.5 节。
>
> D.2 发射点位置、初始速度与瞄准方向
>
> 记发射点地理纬度 B₀、经度 L₀、发射方位角 A₀（瞄准方向与正北的夹角，向东为正）。在地心惯性系中，发射点地心方位、当地正北与当地正东分别为
![](media/image32.png){width="5.275371828521435e-2in" height="0.18755905511811025in"}₀ = \[cosB₀ cosL₀, cosB₀ sinL₀, sinB₀\] (D-1)
![](media/image33.png){width="6.967738407699038e-2in" height="0.18755905511811025in"}₀ = \[−sinB₀ cosL₀, −sinB₀ sinL₀, cosB₀\], ê₀ = \[−sinL₀, cosL₀, 0\] (D-2)
> 瞄准方向单位矢（即 4.5 节式 (4-11) 所用的 eA0）为
>
> *e*A0 = cosA₀ · ![](media/image34.png){width="6.967738407699038e-2in" height="0.18755905511811025in"}₀ + sinA₀ · ê₀ (D-3)
>
> 发射点初始位置与地球自转引起的初始牵连速度为
*r*₀ = RE![](media/image35.png){width="5.275371828521435e-2in" height="0.18755905511811025in"}₀, *v*₀=*ω*E ×*r*₀= *ω*EREcosB₀ê₀ (D-4)
> 初始速度模为465.1·cos B₀ m/s（海阳发射场约 373 m/s，方向向东）。地球椭球模型下发射点地心距为
>
> ![](media/image36.png){width="6.541727909011374in" height="0.4568657042869641in"}
>
> 其中 ae、be 为地球长、短半轴，*φ* 为地心纬度；若代入地理纬度 B₀ , 约引入 1 km 量级偏差。官方模型取球型地球（RE = 6378137 m），可直接用该值。
>
> D.3 星下点经纬度与航程
>
> 由地心惯性系位置转到地固系（地固系随地球自转相对惯性系转过 +*ω*Et；Rz(*θ*) 为坐标系旋转（被动旋转）矩阵，见式 (D-7)）：
*r*EF= Rz(+*ω*Et) *r*ECI, B =arcsin(![](media/image37.png){width="0.3130161854768154in" height="0.34362970253718284in"}),L =arctan2(*r*EF,y,*r*EF,x) (D-6)
> 其中 Rz(*θ*) 为绕 Z 轴旋转 *θ* 的矩阵：
>
> ![](media/image38.png){width="6.405348862642169in" height="0.7758202099737532in"}
>
> 当前位置与发射点初始位置的大圆弧长（按惯性系地心张角计，含地球自转牵连位移）为
![](media/image39.png){width="6.202142388451444in" height="0.33915791776028in"}
> D.4 推力方向与程序角的关系
4.5 节已给出当地框架下的推力方向式（式 (4-11)）与程序角定义，此处仅汇总一条便于程序自检的结论：垂直上升段推力沿发射点铅垂方向 (b = ![](media/image40.png){width="5.275371828521435e-2in" height="0.18755905511811025in"}₀) ,此时 (PHI, PSI)=(90°,0°)。若弹道沿瞄准铅垂面飞行（不横向机动），则 PSI 全程为零、PHI 由 90° 单调下降趋近零------基准弹道即属于此类。
