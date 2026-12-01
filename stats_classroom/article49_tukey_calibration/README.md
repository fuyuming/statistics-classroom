# 统计课堂49：不等组量的Tukey–Kramer、Tukey HSD与SNK的整族误报

[阅读第49篇全文](公众号稿.md) · [只下载第49篇三语练习（ZIP）](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article49_tukey_calibration/statistics-classroom-49.zip) · [随文演算：每组5个试件的课堂例题](随文演算.md)

先保持整个`article49_tukey_calibration`文件夹结构，再任选一种语言。数据均随项目提供，第一次不需要改参数，也不需要已有运行结果。

## 从哪里开始

- **R / RStudio**：双击`统计课堂49.Rproj`，打开`code/tukey_calibration.R`，先执行顶部参数与路径，再按`# ----`标题逐节执行。也可Source整文件。主计算使用R自带的stats与基础绘图。第4节的字母分组另用agricolae包。
- **Python / Spyder**：把工作目录设为项目根，打开`code/tukey_calibration.py`，从第0个`# %%`单元开始，按顺序运行；F5可整文件执行。逐节模式允许没有`__file__`。在Spyder实际使用的解释器里安装`requirements.txt`所列的numpy、pandas、scipy；终端备选命令为`python -m pip install -r requirements.txt`。
- **MATLAB**：把Current Folder设为项目根，打开`code/tukey_calibration.m`，从第0节开始依次Run Section，也可Run整文件。脚本会把`code`加入搜索路径；这与改变Current Folder是两件事。需要Statistics and Machine Learning Toolbox的`tinv`、`tcdf`、`chi2rnd`等概率函数。

命令行备选入口，在项目根执行：`Rscript code/tukey_calibration.R`；`python code/tukey_calibration.py`。MATLAB可执行`run('code/tukey_calibration.m')`。

## 按正文找脚本

1. 从20个观察值计算四组均数、MSE、误差自由度与HSD。
2. 同一个q，在Q₂与Q₄右尾分别得到什么概率。
3. 全局零假设下，固定一对、任意一对及未调整单对t的频率。
4. **正文一、二节（表1、表2）**。从不等组量的20个试件算组内平方和、MSE与F，再算六对各自的q分母、临界差、区间和调整P。
5. 本次单位下的均数差、SE、MSE、HSD、q与P。
6. 观察题SNK排序跨度、局部尾概率与包含区间门控。
7. **正文三、四节（表3）**。每轮先判断有没有误报，再用误报轮数除以总轮数，分别估计Tukey HSD与SNK的整族误报率。
8. **正文第五节**。从三张研究图的54个公开数值复算四个比较，包括三组SNK先比两端、再比相邻组的判断。结果表为 `section8_study_comparisons.csv`。

跟着正文做题，可以先运行顶部第0节（参数与路径），再依次运行第4、7、8节。按整文件运行也会算出随文演算所用的结果。

在第4节的六行输出中找到A1−A2和A2−A4。两行的 `diff` 都是1.24 MPa。`se` 是均数差的标准误，除以根号2得到 `q_scale`。用差的绝对值除以它得到本对的 `q`；用六对共同的 `q_critical` 乘以它，得到本对以MPa计的 `crit_diff`。在第7节用 `Tukey_false_rounds` 或 `SNK_false_rounds` 除以 `rounds`，就能对回表3的比例。表3刊载的是R随机序列，各语言的模拟结果随各自的抽样而变化。

第4节末还用同一个已因子化的 `aov(modulus ~ group)` 拟合对象做软件核对：`stats::TukeyHSD(fit)`给出六对的差值、95%同时置信区间和调整P；`agricolae::HSD.test(fit, "group", unbalanced = FALSE)`按各对实际样本量使用分母，`group = TRUE`给出紧凑字母分组，`group = FALSE`给出逐对 `comparison`。本例字母为A1、A3、A2同属`a`，A4为`b`；同字母表示该方法下未检出显著差异，不是均数相等的证明。`agricolae`为选装包，未安装时只跳过这两项核对，不会自动安装，主脚本仍可运行。输出表保存在 `results/R/section4_TukeyHSD_check.csv`、`section4_agricolae_groups.csv` 和 `section4_agricolae_comparison.csv`（仅 `SAVE_RESULTS=TRUE` 时写出）。HSD.test的comparison表把P值取到小数点后4位；需要更多有效数字时，读取TukeyHSD输出的p adj。

## 数据、方法和预期核对点

`data/scaffold.csv`沿用[统计课堂第46篇支架例题](https://mp.weixin.qq.com/s?__biz=MzkxODE4ODY2OA==&mid=2247484474&idx=1&sn=cd39c4f9d8982968fdb741c8e15aee6b)的20个教学观察值，单位为MPa。每个试件只贡献一个独立观察。

`data/scaffold_unequal.csv` 是为正文表1构造的另一组教学数据，每行一个试件，各组分别有3、7、4、6个试件。第4节从这20个数计算各组均数、组内平方和、误差自由度、MSE和全部六对的Tukey–Kramer结果。

`data/study_figures.csv` 摘录正文第五节所用的54个公开数值。每行的 `source_sheet` 和 `source_cell` 给出出版社原始工作表及单元格，数据分别取自 [Zhang等的图2i](https://doi.org/10.1038/s41467-026-69254-x)、[Mohanty等的图2G](https://doi.org/10.1038/s41467-024-54385-w) 和 [Murao等的图5J](https://doi.org/10.1038/s41467-025-65572-8)。

在项目目录运行 `Rscript code/trace_one_round.R`，可重现正文第三节所用的第2轮。输出的 `results/R/一轮模拟.csv` 列出了四个随机误差、卡方随机数、样本均数及SNK每个比较步骤的判定。`sorted_labels` 按样本均数从小到大排列。

- 等n：MSE＝0.4285 MPa²，误差df＝16；A1−A3的q≈3.757528，指定一对的P≈0.01722236，Tukey调整P≈0.07352370。
- q临界值≈4.046093，HSD≈1.184476 MPa。
- A1−A3的SNK末局部P≈0.01722236，保留包含区间后的逐步门控水平≈0.02206697。它记录SNK规则，不能解释成具有强FWER保证的调整P。
- 不等n原始表：N＝20、df＝16、MSE＝0.4285 MPa²；各组均数仍为18.52、17.28、17.42、16.04，组内SSE依次为0.720、2.660、1.380、2.096。六对使用各自的Tukey–Kramer SE/q/P/临界差/区间；汇总另写入三语同名`section4_unequal_summary.csv`。
- 第7节模型：4组各n＝5、独立正态、共同σ＝1；两种真实均数为（0，0，0，0）和（0，0，4，4）。R以种子20261130生成100000轮，前者两法均0.05100，后者Tukey≈0.02273、SNK≈0.09682。其他语言随机序列不同，按模拟标准误解释差异。

MATLAB没有直接调用原生Tukey分布：随项目提供的`studentized_range_cdf.m`、`studentized_range_inv.m`是数值积分和反解函数，输出与R原生概率函数核对。三语的SNK门控均为本项目自编实现。

## 显示与保存

默认`SAVE_RESULTS`关闭，只在控制台显示数表。R在交互模式下还显示两张科学图，分别由`code/plot_q2_q4.R`和`code/plot_fwer.R`生成；PNG使用中文字体，其他机器可在这两个文件中选用已有中文字体。

需要保存时，把各语言顶部的`SAVE_RESULTS`赋值改为`TRUE` / `True` / `true`，再从顶部重新运行。CSV分别进入`results/R`、`results/Python`、`results/MATLAB`，不会互相覆盖。R同时保存两张PNG：`图1_误报控制.png`与`图2_Q2与Q4.png`。现有`results`目录保存了可供对照的运行结果，计算本身不依赖它。

## 两个有意义的改动

先把顶部`UNIT_SCALE`设为1000，再从头运行。数据和模拟模型的均数、标准差同步换单位：差值、SE、HSD与区间乘1000，MSE乘1000²；q、P、SNK判定与模拟误报频率保持不变。q与P的单位标为无量纲，MSE的单位为MPa²或kPa²。

再把第7节的`cluster_gap`由`4 * UNIT_SCALE`改成较小值（MATLAB同名）。它只改变第二个模拟情形的真实簇间距。看看SNK较大区间何时开始限制内部比较；不要由一个均数配置的模拟，推断所有配置的一般错误率。

也可以通过环境变量设置`UNIT_SCALE`和`SAVE_RESULTS`，主要用于批量运行；初次练习直接在脚本顶部修改即可。

第7节另输出`partial_null_bound.csv`：完整四组的Tukey门槛下，单个真零组对越线概率约0.01131978，两对并集上界约0.02263956。正文按三关临界差说明SNK；CSV中的`step_p`是自编门控汇总记录，供核对算法使用。
