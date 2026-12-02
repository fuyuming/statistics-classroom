# 统计课堂 51：数据变换与变换后分析练习

## 题干与设计

题目：假设测量三种储存条件 A、B、C 下同一分析物浓度（单位 **ng/mL**），原尺度有右尾较长的特征；按 log尺度组内近似正态、同方差模型演示“适当转换→log 组内误差近似正态并满足独立和方差条件→log 尺度 t/ANOVA”。第2节逐组运行 Shapiro-Wilk 作诊断，用来描述当前输入与模型假设的关系，不是通过/不通过门槛，也不按P值机械选择变换；n=5时检出力有限。数据是课堂假设数据，不是实际研究结果：三组各 5 个**独立**样本，行号不配对。

`数据.csv` 保留 15 个教学数据：A=(1,3,10,30,300)，B=(2,8,20,80,800)，C=(5,15,50,200,2000)。不要把行号当作配对关系。

## 按节运行

- R：双击本目录的 `统计课堂51.Rproj`（不恢复旧工作空间，也不自动保存工作空间），在 RStudio 依次运行 `article51.R` 的数字节标题，或从本目录执行 `Rscript article51.R`。只用 base R。
- Python：在 Spyder 打开 `article51.py`，按 `# %%` 区块依次运行；也可运行 `python article51.py`。需要 Python 3、`pandas`、`numpy`、`scipy`。没有 `__file__` 时脚本使用当前工作目录。
- MATLAB：在 MATLAB R2025a 将本目录设为 Current Folder，打开 `article51.m`，按 `%%` 区块运行，或运行整文件。需要 Statistics and Machine Learning Toolbox；Shapiro-Wilk由项目内 `shapiro_check.R` 调用R原生 `shapiro.test`，需先安装R。默认查找 `Rscript`；也可在MATLAB中设置通用路径示例 `setenv('ARTICLE51_RSCRIPT','/usr/local/bin/Rscript')`（Windows中将路径替换为实际安装位置，例如 `C:\Program Files\R\R-4.6.1\bin\Rscript.exe`）。找不到或执行失败会明确报错；这不是三套独立的Shapiro实现，其余t/ANOVA/KW使用MATLAB原生函数。

每种语言顺序相同：①原值/样本方差；②原值与ln值逐组Shapiro-Wilk及ln方差；③三组 log ANOVA；④反变换几何均数及预先固定A/B的t/区间；⑤原值与ln值KW；⑥改单位练习。脚本在控制台显示结果，不自动写出文件；函数关键参数见就近注释。

打开方式：RStudio 打开本目录的 `.Rproj` 后打开 `article51.R`；Spyder 将本目录设为工作目录后打开 `article51.py`；MATLAB 将本目录设为 Current Folder 后打开 `article51.m`。三者都先按第1节到第6节顺序运行，再用整文件入口复核。MATLAB 的 Current Folder 是相对路径基准，不等同于永久搜索路径。

实际核验环境：Rscript 4.6.1；Python 3.12、pandas 3.0.1、NumPy 2.4.3、SciPy 1.17.1；MATLAB R2025a。若自己的版本不同，先运行 `Rscript --version` 或在 MATLAB 命令窗口输入 `version` 查看。

对正数取自然对数是严格单调变换，因此观测排序、平均秩和 KW 的 H（含并列校正）不变；但均数、差值和区间是在不同尺度上的量。

## 统计要点

A/B等方差t区间使用预先指定的A、B误差和`df=8`，不使用整体ANOVA的`df=12`。KW零假设是各组同分布；只有形状与离散程度相同时，才解释为位置/中位数差异。三语调用原生Shapiro（Python/R；MATLAB经R后端）、t、ANOVA和KW函数核对。

## 可改动练习

第6节自动创建一份数值乘1000的数据（ng/mL改成pg/mL），按新单位数值取log，参照量改为1 pg/mL。依次运行第1到第6节，观察：原尺度 A−B 均数差应乘1000；脚本重新计算 log ANOVA、GMR、CI、原值与ln值KW及SW，并核对结果不变。不要把这组假设数据写成实际研究结论。

## 预期关键数值（便于自查）

原尺度各组样本方差为 A=`16835.7`、B=`120312`、C=`753042.5`；最大/最小方差比约 `44.7289`。ln后方差为 A=`4.83230785`、B=`5.24549051`、C=`5.44724528`，最大/最小比约 `1.1273`。逐组 Shapiro–Wilk 的原值 P 约 `.0013`，ln值 P 约 `.90–.94`；P值只描述本例诊断结果，不能说证明总体正态，也不是机械选择变换的门槛。

log ANOVA：总均值 `3.364657836078`，`SS_between=7.434884101052`、`df_between=2`、`MS_between=3.717442050526`；`SS_within=62.100174576707`、`df_within=12`、`MSE=5.175014548059`；`F=.718344270534`、右尾 `P=.507380735406`。A/B `D=-.8657564`，合并误差 `df=8`，`t=-.6098147`，双侧 `P=.5589032`，log区间 `(-4.139600,2.408087)`；`GMR=.420733`，区间 `(.015929,11.112683)`。KW原值与ln值均为 `H=1.280000`、`P=.527292424`。

## 安装依赖与再次练习

R脚本只用随R提供的stats函数。Python缺包时，在Spyder所用解释器的终端运行 `python -m pip install -r requirements.txt`，再重启内核。MATLAB先确认已安装Statistics and Machine Learning Toolbox。

先核对第3节log ANOVA，再核对第4节A/B比值区间和第5节KW的H/P，最后运行第6节单位换算练习。Shapiro-Wilk要求每组至少3个且不超过5000个有限值；本例每组5个。也可以复制CSV后只改变C组某个浓度，重新运行：只用A、B估计的区间应保持不变，三组ANOVA和整体秩检验会重新计算；Shapiro与KW在小样本时需谨慎解释。
