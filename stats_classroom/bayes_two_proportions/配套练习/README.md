# 统计课&贝叶斯统计02：两个独立率的贝叶斯比较

两组受试者各100人，按同一标准观察28天，A组45人、B组60人缓解。每人一次二元结局；给定各组总体率后，组内结局独立，组间数据独立。在双率模型H₁中，两组总体率使用相互独立的Beta(1,1)先验，后验分别为Beta(46,56)、Beta(61,41)。令Δ=p<sub>B</sub>−p<sub>A</sub>，目标为高出10个百分点，即margin=0.10。

代码先在H₁下更新两组，再直接独立抽取1,000,000对后验取值，逐对作差。同时建立共享率模型H₀：两组共用p，p使用Beta(1,1)先验。两模型先验概率各0.5，计算BF₁₀及H₁的后验模型概率。`n_draws`是电脑抽样次数；研究对象始终为200人。三语共享相同的两个输入CSV，相同随机种子不要求产生相同的跨语言随机序列。

## 先运行一种语言

先解压完整项目，保留`代码`、`数据`等目录关系。任选一种熟悉的语言，从第1节向下执行；后面的节使用前面的变量。

- **R / RStudio：**双击`统计课堂_两独立率贝叶斯.Rproj`，打开`代码/bayes_two_rates.R`，点击Source运行全文，也可以按`----`分节运行。使用R自带的base/stats，无需额外安装包。
- **Python / Spyder：**在自己的Python环境中安装`requirements.txt`列出的包；把工作目录设为本项目根目录，打开`代码/bayes_two_rates.py`。F5运行全文，或依次执行`# %%`节。图会弹出，同时保存为PNG。
- **MATLAB：**需要Statistics and Machine Learning Toolbox。把Current Folder设为本项目根目录，打开`代码/bayes_two_rates.m`，点击Run，或从上到下执行`%%`节。

命令行用户在项目根目录运行：

```sh
Rscript 代码/bayes_two_rates.R
python 代码/bayes_two_rates.py
matlab -batch "run('代码/bayes_two_rates.m')"
```

Python依赖可用`python -m pip install -r requirements.txt`安装。如果报找不到输入文件，先检查项目是否完整解压，以及工作目录是否为包含“代码、数据”的这一层。

## 按什么顺序学习与核对

建议按脚本分节从上到下学习：第1节读取两份CSV并检查范围；第2节用二项成功/失败计数更新两组Beta后验，先核对A为Beta(46,56)、B为Beta(61,41)；第3节从两个后验独立抽样并计算超过0及超过设置`margin`的概率；第4节再看等尾区间与排序滑窗HDI；第5节解释边际似然和BF（`log_comb`是两组组合数的对数，`lbeta`/`betaln`是先验平均所需的Beta函数对数，最后用`exp`还原概率）；第6节写出CSV，第7节绘图；R/Python第8节才是可选专用函数对照。三语标题分别为“读取同一份数据与分析设置”“共轭更新与各组后验摘要”“独立抽样与两目标概率”“等尾区间与HDI”“边际似然与BF”“汇总输出”“绘图”，R/Python最后为“专用函数对照”。

运行后先看控制台的后验参数、概率计数（R）和m0/m1/BF，再打开对应语言的`运行结果/<语言>/comparison_summary.csv`；若要逐对检查抽样，打开`draws_first10.csv`，若要看图，打开Python的`文章配图`或R/MATLAB各自的`运行结果/<语言>/图`。`n_draws`始终是电脑抽样次数，不是患者人数。

## 在哪里看结果

控制台依次显示输入、后验参数和比较摘要。三个语言的CSV分别写入`运行结果/R`、`运行结果/Python`、`运行结果/MATLAB`。

| 文件 | 含义 |
|---|---|
| posterior_parameters.csv | 各组计数、样本率、先验/后验参数、后验均值与标准差、单组可信区间 |
| comparison_summary.csv | 率差均值、95%等尾区间与HDI、两个阈值概率、MC标准误、两模型边际似然、BF与模型后验概率 |
| draws_first10.csv | 最多前10对后验抽样及其差值，用来对照逐对作差 |
| probability_counts.csv | R额外输出：固定事件above_0与above_10pp的阈值、满足条件的后验抽样次数、抽样次数和概率 |

`comparison_summary.csv`中，`mean_exact`是两组后验均值的解析差，`mean_mc`是抽样差值的均值；`cri_lower/upper`是Δ的区间端点；`P_delta_gt0`是B更高的概率；`P_delta_gt_margin`是B高出目标幅度的概率；`mcse_*`是相应概率估计的Monte Carlo标准误。`hdi_lower/upper`是率差HDI的端点；`log_m0`和`log_m1`是两模型的对数边际似然；`m0 = exp(log_m0)`、`m1 = exp(log_m1)`分别是完整分组计数数据在H₀、H₁下、按模型参数先验平均后的概率。`BF10`用`exp(log_m1 - log_m0)`计算，数值等于`m1/m0`；`posterior_prob_H1`是按模型先验赔率更新后的H₁模型概率。这里H₀规定两率相等，H₁规定两率不等，并为两率指定相互独立的连续Beta先验；R包`BayesFactor::contingencyTableBF`在两组各100人、二元结局、rows固定的2×2情形直接检验率差0与非0，所得BF与本计算对应。率差的分布、区间和方向概率均以H₁为条件，BF与模型概率比较H₀/H₁。CSV中的率在0到1之间，率差在−1到1之间；差值乘100后是百分点。

R的`probability_counts.csv`把`above_0`写成`sum(delta>0)/S`，把`above_10pp`写成`sum(delta>0.10)/S`；这里的0.10固定代表10个百分点。若你修改分析设置中的`margin`，`P_delta_gt_margin`会跟着新阈值变化，但这个固定教学计数表仍专门解释0和10个百分点两个事件。

本例的解析率差均值约0.147059；95%等尾区间约0.011—0.280；R的95% HDI约0.0133—0.2826；两个目标概率约0.983与0.753。抽样结果在不同软件中有小幅数值波动。等尾区间的两侧各留2.5%的后验概率；连续单峰后验的HDI优先纳入密度最高的取值，主脚本通过排序滑窗作MC近似。两者均为可信区间。本例BF₁₀约1.646883，按常用经验分级属于微弱证据；模型先验各0.5时，H₁的后验模型概率约0.622197。H₀明确表示两率相等，H₁表示两率不等；H₁中连续独立Beta先验给相等那条线的概率为0。

## 可选：后验抽样的计算精度

设`q`为后验抽样中满足条件的比例，`S`为抽样次数，可用`sqrt(q * (1 - q) / S)`估计蒙特卡洛标准误（MCSE）。本例两个概率的MCSE约为0.00013和0.00043，描述抽样近似的数值波动。本例的BF由解析式计算，MCSE不参与这个BF的计算。

## 三张图

Python在`文章配图`输出用于正文的中文图。R、MATLAB分别在自己的`运行结果/语言/图`输出英文标签图，便于跨操作系统显示，互相不会覆盖。

1. 两组后验：两条Beta密度及各自均值。
2. 联合后验抽样：3000对取值作示意，阈值线为p<sub>B</sub>=p<sub>A</sub>与p<sub>B</sub>=p<sub>A</sub>+margin；正式概率用全部抽样计算。
3. 率差后验：横轴为百分点；灰色Δ≤0、蓝色0<Δ≤margin、橙色Δ>margin，两条横线分别为95%等尾可信区间与95% HDI，图例说明线型。

若中文图缺少字体，可在Python脚本第7节的字体名单中加入本机中文字体。脚本已优先寻找常见中文字体，并为macOS提供系统黑体路径回退。

## 专用软件函数对照

核心三语计算均可按前述依赖直接运行。R与Python末尾的第8节提供现成函数对照：

- R可选安装：`install.packages(c("bayestestR", "BayesFactor"))`。安装后重新运行，`bayestestR::hdi(delta, ci=level)`输出`package_hdi.csv`；使用本文均匀先验时，`BayesFactor::contingencyTableBF()`输出`package_bf.csv`。四格表行是组别、列是缓解/未缓解，`sampleType="indepMulti"`、`fixedMargin="rows"`、`priorConcentration=1`与本例模型对应。
- Python可选安装：`python -m pip install arviz==0.22.0`。重新运行后，`arviz.hdi(delta, hdi_prob=level)`输出`package_hdi.csv`。
- MATLAB使用相同的排序滑窗计算HDI，`betaln()`配合计数的组合数计算BF。计算规则与R、Python一致。

未安装可选包时，第8节提示安装方式，前面的核心区间、概率与BF已正常输出。正文专用函数调用的真实核验版本为bayestestR 0.18.1、BayesFactor 0.9.12-4.8、ArviZ 0.22.0。R/Python的专用HDI与本语言主脚本结果相同；R的专用BF与三语解析公式一致。

## 修改输入再计算

`数据/两组教学数据.csv`中，`n`是组内总人数，`x`是缓解人数，`prior_a/prior_b`是Beta先验的两个正形状参数。`数据/分析设置.csv`中，`seed`固定随机种子，`n_draws`设置独立抽样次数，`margin`设置率差目标，`credible_level`设置可信水平，`null_prior_a/null_prior_b`设置H₀中共享率的Beta先验，`prior_prob_H1`设置H₁的先验模型概率。后者须在0与1之间；改变它会改变后验模型概率，BF本身不随模型先验赔率改变。

延伸练习：保持每组100人、28天观察、相同结局定义、独立性和Beta(1,1)先验不变，只把B组`x`改为55、`margin`改为0.05，然后重新从第1节运行。先想一想，再看率差均值、两类区间、两个概率和BF如何变化。图与CSV会按新输入刷新。
