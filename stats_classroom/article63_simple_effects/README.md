# 统计课堂 63 · 交互作用显著以后，怎样做简单效应分析？

B药用30 μg的9名产妇，按A药剂量分成三组。用这9个人做单因素方差分析，再用全部27人估计共同误差方差。两次比较相同的三个均数，F值为什么不同？

[下载本篇三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article63_simple_effects/article63-exercises.zip) · [逐节说明](练习项目/README.md) · [27条原始数据](练习项目/analgesic.csv) · [复算结果](复算结果.md)

## 选一种语言，从第一节开始

完整解压 ZIP，打开“练习项目”。每个脚本使用同一份数据。原表的每个剂量组合有3人，首次运行保留 `middle_add = 0`。

| 语言 | 入口 | 运行方法 |
| --- | --- | --- |
| R | [项目文件](练习项目/统计课堂63.Rproj) · [run63.R](练习项目/run63.R) | RStudio 打开项目，按5个问题依次执行。后两个问题用 emmeans 核对结果。 |
| Python | [run63.py](练习项目/run63.py) · [依赖清单](练习项目/requirements.txt) | 在 Spyder 中把工作目录设为“练习项目”，从1.1开始运行13个单元。 |
| MATLAB | [run63.m](练习项目/run63.m) | 把“练习项目”设为 Current Folder，依次运行5节。需要 Statistics and Machine Learning Toolbox。 |

## 先看这三个对象

- `steps9` 给出9个人各自的组均数、离差和离差平方。前3人的离差平方相加，得到200分钟²。
- `two_denominators` 把9人和27人两次计算排在一起。看两行的分子、分母和自由度。
- `table3` 列出三个B剂量下，A药5 mg组减1 mg组的均数差、同时置信区间和调整后的P值。

## 改一格，看看什么会变

把 `middle_add` 改为30，从头重跑。只有B＝30 μg、A＝2.5 mg那一格的3个数会改变。先猜哪些结果会变，再和[两次运行结果](复算结果.md)核对。

数据取自颜艳、王彤主编《医学统计学》第5版例11-2，表11-7，第178页。每行1名产妇，A和B为两药剂量，单位分别是mg和μg，duration为镇痛时间，单位为分钟。

[返回统计课堂总目录](../../README.md)
