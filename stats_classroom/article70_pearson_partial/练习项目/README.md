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

同一份主脚本在一个会话中按顺序运行。问题3、4、6、7的节内编号可用作停下来核对结果的位置。在 Python 中，如果整节只显示最后一个对象，在 IPython 控制台输入下表中的对象名即可查看。

|问题|看什么|原表给出的结果|
|---|---|---|
|1|raw_table、n|16 人、4 列。拿第 1 行对照表 1。|
|2|图 1|1 号在两条均数线的右上方，10 号在左上方。|
|3|xy_deviation_table、sample_cov_xy、sample_sd_x、sample_sd_y、r_from_cov、pearson_manual、pearson_fisher_interval|按式（1b）用协方差55.3125除以两个标准差的乘积，再和式（1c）核对。两种算法的 r 都约为0.4411。双侧 P 约为0.0872，近似95%置信区间为 −0.070 至 0.769。|
|4|z_deviation_table、z_totals、age_line_manual、residual_check、age3_raw_means、age3_person1_fitted|用表4的 Szz 核对两条直线。在 residual_check 的1号这一行，实测体重135减全体均数120.3125是离差14.6875 oz，减3天拟合值119.6512是残差15.3488 oz。对照图2的点和拟合值。|
|5|图 3|体重与收缩压残差在同一行配对。|
|6|residual_product_table、residual_product_totals、numerator_kept、denominator_kept、partial_manual|用表5最后三列合计5213.2558、162.1209、654.6977复算式（3）。分子保留约79%，分母保留约49%。偏相关约0.7121，自由度13，双侧 P 约为0.0029。|
|7|partial_formula_check、partial_lm_check、test_decomposition、test_decomposition_check|先用三个普通相关系数核对偏相关，再看控制日龄后的体重系数。表6的两列在 test_decomposition 中排成两行。逐行比较 F 和 t 的平方，核对体重这一项的检验。|
|8|weight_g_coefficients、unit_check|换成克后体重斜率的数值改变，相关系数和拟合值保持不变。|

### 读表6时先找体重这一项

问题7中，R 查看 partial_summary 的 x 行，Python 查看 partial_summary 的 x1 行，MATLAB 查看 partial_coefficient_table 的第二行。体重的 t 约为3.6575，双侧 P 约为0.0029。控制日龄后加入体重，残差平方和从162.1209降为79.9019。差值82.2191除以误差均方6.1463，得到部分 F 约为13.3770。模型整体 F 同时检验日龄和体重两项。

## 图4中的一万次模拟

这里单独用表1的16个体重构造零假设成立的样本。工作目录不变。可新开一个会话，任选 `simulate70.R`、`simulate70.py` 或 `simulate70.m`，从第一节顺序运行。模拟中的收缩压是新生成的，原表没有改动。和主脚本共用变量名时，以最后运行的脚本为准。

|小节|检查对象|怎样读|
|---|---|---|
|1|Sxx、df_error|固定16个体重，体重离差平方和5273.4375，误差自由度14。|
|2|mc_first、mc|前者显示前5次，后者保存全部10000次。每行是一批模拟样本。用斜率和标准误算 t_slope，用 r 算 t_cor，比较两者。F 单独用两个均方算出，和 t_sq 比较。|
|3|mc_check|真斜率为0。模拟斜率的标准差应接近4除以5273.4375的平方根，即0.05508。看两个最大绝对差是否接近0。|
|4|mc_reject|双侧 t 和右尾 F 的拒绝次数、拒绝比例及模拟标准误。different_count 数的是两种判断不同的次数。|

三种语言都设种子70，但随机数生成方式不同。R、Python、MATLAB 本次分别拒绝546、506、484次，各语言内部两种检验逐次一致。图4用 R 的 `mc$t_slope` 绘制，临界值是 t 分布的0.975分位数和 F 分布的0.95分位数。比较时保留软件精度，图上显示的数字已取近似。R 中 F 与斜率检验 t² 的最大绝对差约为 4.7×10⁻¹⁴，来自浮点舍入。练习脚本保留全部模拟对象。

只把第四节的 alpha 从0.05改成0.10，重跑第四节。两种检验各多拒绝了多少次？再看 different_count 能否保持为0。

## 自己改一次

先用盎司为单位运行原例。问题 8 用每盎司 28.3495 克进行换算。把乘数换成 0.0283495 就能改用千克，重跑本节。此时名称带 g 的对象按千克解释。体重系数改为每千克对应的变化后，数值是每克的多少倍？核对 `unit_check`，观察相关系数和拟合值。请保留 CSV 原始单位。
