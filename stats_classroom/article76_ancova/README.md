# 比较两组婴儿的平均收缩压，为什么还要调整体重？——认识协方差分析

统计课堂第76篇 · 协方差分析（ANCOVA）

这16名婴儿的测压记录来自 Rosner《Fundamentals of Biostatistics》第8版第502–503页例11.43、例11.44和表11.8。按日龄分成四组，比较体重同为120 oz时4日龄组和2日龄组的平均收缩压。体重指测血压时所称的体重。

[下载三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article76_ancova/article76-exercises.zip) · [分节说明](练习项目/README.md) · [16人原始数据](练习项目/infant_bp.csv) · [三语结果对照](results/comparison.csv)

## 从哪里开始

解压后进入“练习项目”，保留全部文件。任选一种语言，从问题1到问题5依次运行。

- [R 脚本](练习项目/run76.R)　用 RStudio 打开 `统计课堂76.Rproj`，按节运行。只用 R 自带的包。
- [Python 脚本](练习项目/run76.py)　将“练习项目”设为工作目录，按 [requirements.txt](练习项目/requirements.txt) 安装依赖，再逐节运行。
- [MATLAB 脚本](练习项目/run76.m)　将“练习项目”设为当前文件夹，用 Run Section 执行各节。

## 怎样对照文章

先看两名婴儿的读数差和两组样本均数差，再从组内离均差算共同斜率，最后用回归表找调整后的组间差和95%置信区间。问题4比较两次 F 检验。问题5把125 oz改为122 oz，看看哪种模型的组间差会变。

结果对照表中 R、P、M 分别对应 R、Python、MATLAB，whole 代表整份运行，sections 代表按节运行。
