# 统计课堂 71　Spearman 与 Kendall 秩相关

先用图1辨认曲线，再用表1的9个人和表2的24名新生儿复算。任选一种语言，从问题1按顺序运行到问题8。每节会沿用前面算好的对象。阅读时可以停在任意一个命名结果上，对照下表。

## 从哪里开始

解压整个 ZIP，把软件的工作目录切换到能同时看到三份脚本和两张 CSV 表的“练习项目”文件夹。先打开相应脚本，使用 UTF-8。两份原表均无缺失，分析时保留每个人的两项配对读数。建议初学者先用 R。

- **R**　用 RStudio 打开同目录的 `统计课堂71.Rproj`，再打开 `run71.R`。图3至图5用 rstatix 包。初次使用在控制台运行一次 install.packages("rstatix")。其他计算用随 R 安装的包。可用菜单将工作目录设为源文件所在目录，逐行运行或用“运行当前节”。整份执行可选 Source with Echo，随后直接在控制台输入对象名。在 Plots 窗格翻看3张图。使用 Rscript run71.R 时，图会写到本目录的 run71-plots.pdf。
- **Python**　使用 Python 3.10 或更新版。在这个目录打开终端，可用 python -m pip install -r requirements.txt 安装依赖。在 Spyder 中把工作目录设为“练习项目”，打开 `run71.py`，按 `# %%` 逐单元运行。按 F5 可运行整个文件。每节最后一个对象可在 IPython 控制台查看。要查看同节中的其他结果，在控制台单独输入对象名。整份运行后可在变量浏览器中双击表格。若绘图窗口暂停运行，关掉当前图即可继续。
- **MATLAB**　需要 Statistics and Machine Learning Toolbox。将 Current Folder 切换到“练习项目”，使相对路径能找到 CSV。仅把脚本加入搜索路径不会切换当前文件夹。打开 run71.m，按 Run Section 依次执行，也可输入 run71 运行整份。表和系数保留在 Workspace 中，图在 Figure 窗口。

## 对照正文的 R 输出

run71.R 的问题3、5、8分别对应图3、图4、图5。问题3中先查看 age_pair，确认它只包含9人的原始年龄和总胆固醇，随后查看 normal9。图3上表是两列一起做的多元 Shapiro–Wilk 检验。W 约0.974，p.value 约0.925，未检出明显偏离二元正态的证据。9人的样本很小，不能据此证实二元正态。

图3下表及图4、图5按顺序查看 pearson9、spearman9、kendall9、spearman24、kendall24。cor 是系数，p 是双侧 P 值。statistic 的含义随方法变化。控制台宽度只影响表格怎样折行。本文使用 rstatix 1.1.0，cor 保留两位有效数字。

表1中，原始年龄和总胆固醇的 Pearson 约0.9456。对两列秩算 Pearson 得0.9833，等于原始数据的 Spearman。Python 和 MATLAB 也可在问题3和8中查看 age_pearson_raw 和 apgar_tau_p。

表2中，三种语言算出的 Kendall τ-b 都约为0.5493。R 与 Python 默认不作连续性校正，双侧 P 约0.00286。本次 MATLAB R2025a 的 corr 使用连续性校正，双侧 P 约0.00315。R 脚本末尾把 continuity 改成 TRUE，可以核对 MATLAB 的结果。两种设置都校正了并列，差别在于近似检验是否作连续性校正。

## 原始数据

age.csv 每行是一名成年人。id 中的 P03 是表1的3号，P08 是8号。x_age_years 为年龄（岁），y_cholesterol_mmol_L 为血清总胆固醇（mmol/L）。数据来自颜艳、王彤主编《医学统计学》第5版，第142页表9-1。文件保留原编号顺序，正文按年龄整行排序。

apgar.csv 每行是一名新生儿。apgar_1min 与 apgar_5min 分别为出生后1分钟与5分钟的 Apgar 评分（分）。N03 这一行是8分和9分。来源为 Rosner, Fundamentals of Biostatistics, 第8版，表11.15。两列始终按人配对。

## 每节停在哪里

| 问题 | 查看对象 | 与正文核对 |
|---|---|---|
|1|curve_coefficients、fold_coefficients|原值的 Pearson 约0.6774，两种秩相关与取对数后的 Pearson 均为1。折返曲线的三个系数均约为0。|
|2|age_ranks|看年龄秩 X 与胆固醇秩 Y，P03、P08 的名次互换。|
|3|age_Sxx、age_Syy、age_Sxy、age_spearman_check，R 另看 normal9、pearson9|两列秩的离差平方和都是60，离差乘积和为59。手算、对秩算 Pearson 和对原始数据算 Spearman 都得到59/60，约0.9833。|
|4|age_inverse_pair、age_kendall_check|P03 和 P08 是唯一的一对逆向，另35对同向，Kendall 系数为34/36。|
|5|age_exact_check|看 extreme 列，两行各18种。p_two_sided 为18/362880，约0.0000496。R 与 MATLAB 可显示为 4.96e−05。Python 表格若只显示0.00005，可单独输入 age_p_exact 和 age_kendall_p 查看未舍入的结果。|
|6|apgar_frequency_table、apgar_ranks|表2按1分钟分行、5分钟分列。N03 的两个秩为10和8.5。MATLAB 另用 x_levels 和 y_levels 查分数。|
|7|apgar_rank_deviation_table、apgar_deviation_sums、apgar_test_check|N03 的秩离差乘积为10。24人合计583，两列秩离差平方和为1046.5和924.5。系数约0.5927，F 与 t_squared 均约11.91，t 约3.452，双侧近似 P 约0.0023。|
|8|apgar_pair_rows、apgar_kendall_counts、apgar_kendall_check|对照表3中较低分为8的那行，49对同向、6对逆向。合计118对同向、16对逆向。分母取209和165的几何平均，τ-b 约0.5493。|

问题3与问题7用同一个公式。9人的两列秩分别是1到9的排列。24人的两次评分都有并列，分别取平均秩。两例都保持同一个人的两个名次配对，再算两列秩的 Pearson 相关。

**问题5的延伸练习。** 表1的9人没有并列。R 用 `cor.test` 给出两个双侧精确 P 值。把各自的 P 值乘以全部排列数，可以得到两端合计的排列数。Python 和 MATLAB 固定年龄秩，逐一改变胆固醇秩的排列。查看 `age_exact_check` 的两行，比较两种检验各自选中了多少种排列。

**问题7的假设检验。** 原假设是两次评分的总体 Spearman 秩相关系数为0，备择假设是该系数不为0。用1分钟的秩拟合5分钟的秩。查看 `apgar_residual_sum`（残差之和）和 `apgar_dx_residual_sum`（1分钟秩的离差与残差逐人相乘后求和）。两项都应为0或非常接近0。拟合截距和斜率带来这两个约束，所以残差自由度为24−2＝22。按顺序查看 `apgar_ss_reg` 和 `apgar_ss_error`，两项约为324.79和599.71。再看 `apgar_test_check`，比较从两个均方算出的 F 与从秩相关系数算出的 t_squared。Rosner 第8版式11.38对 n≥10 的情形给出 t 近似。查看 `apgar_p`，双侧 P 约为0.0023，小于0.05，拒绝原假设。结合 `apgar_rs` 的正号，说明1分钟评分较高的孩子，5分钟评分也倾向于较高。

## 再试一次

只把问题1中的 growth_base 从2改成3，重跑这一节。先猜哪几个系数会改变，再看 curve_coefficients。原值的 Pearson 约为0.5739，两种秩相关仍为1。以2为底取对数后，每一步都增加相同的数，点仍在一条直线上。看完可把倍数改回2。
