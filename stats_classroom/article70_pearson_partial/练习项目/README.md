# 统计课堂 70　Pearson 相关与偏相关

先下载并解压整个练习包。把工作目录设为本文件夹，确认工作目录中能看到 `infant_bp.csv`。从问题 1 开始按顺序运行，选一种语言即可。数据来自 Rosner 第 8 版表 11.8。每一行是一名婴儿，4 列依次为编号 id、测压日龄 age（天）、出生体重 weight（oz）和收缩压 sbp（mmHg）。

`逐行计算.csv` 保留了三个离差、三个离差平方和三种离差乘积的完整小数，最后一行为合计。它只用于核对。脚本均从 `infant_bp.csv` 读取16人的原始记录。

`残差逐行计算.csv` 给出表5的拟合值、两列残差及它们的平方和乘积，保留12位小数。合计由未舍入值计算。

打开《两条回归直线的计算.html》可离线查看表4的计算、斜率、截距与1号的两个拟合值。文末比较3天组7人的均数与16人拟合的3天估计值。

## 选一个入口

- R 在 RStudio 打开 `run70.R`，使用基础 R 和 stats 包。逐节运行时看控制台、环境与绘图窗。整份 Source 后可在控制台输入下表的对象名。若用 Rscript 批量运行，需支持 Cairo，图片写到当前目录的 `run70-plots.pdf`。
- Python 需要 NumPy、pandas、Matplotlib、SciPy 和 statsmodels。在当前环境用 `python -m pip install -r requirements.txt` 安装。在 Spyder 打开 `run70.py`，按 Ctrl+Enter 逐节运行。用变量浏览器查看中间表，或在 IPython 控制台单独输入对象名。直接执行文件时查看图窗，脚本没有逐段打印讲解。
- MATLAB 需 Statistics and Machine Learning Toolbox。在 Current Folder 切到本目录，打开 `run70.m`，从问题 1 开始逐节运行。查看命令窗口、工作区和图窗。

## 读哪些结果

|问题|看什么|原表给出的结果|
|---|---|---|
|1|raw_table、n|16 人、4 列。拿第 1 行对照表 1。|
|2|图 1|1 号在两条均数线的右上方，10 号在左上方。|
|3|xy_deviation_table、xy_totals、Sxx、Syy、Sxy、pearson_manual、pearson_fisher_interval|用 dx、dy 核对表2的两列离差平方与一列乘积。r 约为 0.4411，双侧 P 约为 0.0872，近似 95% 置信区间为 −0.070 至 0.769。|
|4|z_deviation_table、z_totals、age_line_manual、age3_raw_means、age3_person1_fitted、residual_table、residual_check|看表3中1号的离差与残差，再核对表4和两条直线共用的分母 Szz。1号的离差为 14.6875 oz 和 0.9375 mmHg，残差约为 15.3488 oz 和 2.8605 mmHg。|
|5|图 3|体重与收缩压残差在同一行配对。|
|6|residual_product_table、residual_product_totals、partial_manual|表5最后三列依次合计 5213.2558、162.1209、654.6977。式（3）用最后一列合计作分子。偏相关约为 0.7121，自由度 13，双侧 P 约为 0.0029。|
|7|test_decomposition、test_decomposition_check、partial_formula_check|表6比较加入体重前后的残差平方和。从体重系数 slope 和标准误 se 算 t，再从回归均方和误差均方 mse 分别算 F。核对式（4b）、（4c）。普通相关 t 约 1.8390，偏相关 t 约 3.6575，和软件直接检验的差都接近0。|
|8|weight_g_coefficients、unit_check|换成克后体重斜率的数值改变，相关系数和拟合值保持不变。|

## 图4中的一万次模拟

这里单独用表1的16个体重构造零假设成立的样本。工作目录不变。可新开一个会话，任选 `simulate70.R`、`simulate70.py` 或 `simulate70.m`，从第一节顺序运行。模拟中的收缩压是新生成的，原表没有改动。和主脚本共用变量名时，以最后运行的脚本为准。

|小节|检查对象|怎样读|
|---|---|---|
|1|Sxx、df_error|固定16个体重，体重离差平方和5273.4375，误差自由度14。|
|2|mc_first、mc|前者显示前5次，后者保存全部10000次。每行是一批模拟样本。用斜率和标准误算 t_slope，用 r 算 t_cor，比较两者。F 单独用两个均方算出，和 t_sq 比较。|
|3|mc_check|真斜率为0。模拟斜率的标准差应接近4除以5273.4375的平方根，即0.05508。看两个最大绝对差是否接近0。|
|4|mc_reject|双侧 t 和右尾 F 的拒绝次数、拒绝比例及模拟标准误。different_count 数的是两种判断不同的次数。|

三种语言都设种子70，但随机数生成方式不同。R、Python、MATLAB 本次分别拒绝546、506、484次，各语言内部两种检验逐次一致。图4用 R 的 `mc$t_slope` 绘制，临界值是 t 分布的0.975分位数和 F 分布的0.95分位数。比较时保留软件精度，图上显示的数字已取近似。R 中 F 与斜率检验 t² 的最大绝对差约为 4.7×10⁻¹⁴，来自浮点舍入。练习脚本保留全部模拟对象。

## 自己改一次

先用盎司为单位运行原例。问题 8 用每盎司 28.3495 克进行换算。把乘数换成 0.0283495 就能改用千克，重跑本节。此时名称带 g 的对象按千克解释。预测同一人的收缩压时，斜率数值相对每克的结果变成多少倍？核对 `unit_check`，观察相关系数和拟合值。请保留 CSV 原始单位。
