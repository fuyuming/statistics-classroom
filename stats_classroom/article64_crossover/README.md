# 统计课堂 64 · 交叉设计中，为什么一半先用A，另一半先用B？

10份血浆都用A和B各测一次。如果所有样本都先用A，换成B时恰好都到了第2期。怎样安排测定顺序，才能把两种液体的差别和两次测定的差别分开？

[下载本篇三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article64_crossover/article64-exercises.zip) · [逐节说明](练习项目/README.md) · [10份血浆的原始记录](练习项目/crossover.csv) · [三语复算结果](三语复算结果.csv)

## 先看分配表，再分析教材数据

完整解压后打开“练习项目”，任选一种语言。先用 `allocation` 看一次新试验如何安排两期测定。AB和BA各有5份，同一份血浆在两期用的液体不同。随机数算法有差别，三种语言抽中的编号可以不同。

|语言|入口|运行方法|
|---|---|---|
|R|[RStudio 项目](练习项目/统计课堂64.Rproj) · [run64.R](练习项目/run64.R)|首次在控制台运行 `install.packages("agricolae")`。设计演示用 `design.crd()` 分配两种顺序。分析原表从问题1到6，用基础R即可。|
|Python|[run64.py](练习项目/run64.py) · [依赖清单](练习项目/requirements.txt)|在 Spyder 中将工作目录设为“练习项目”。第0节演示随机分配，第1到9节分析原表。|
|MATLAB|[run64.m](练习项目/run64.m)|将“练习项目”设为 Current Folder。按第0到9节运行。需要 Statistics and Machine Learning Toolbox。|

教材原始数据来自颜艳、王彤主编《医学统计学》第5版例4-6，表4-14。第一列是受试者编号，每人提供1份血浆。两期共20个测定值，原表未标单位。**用原表的实际顺序计算A−B。** 2号先用B后用A，差值是855−860＝−5。

## 怎样核对结果？

- `by_seq` 给出两种顺序下的平均差。AB组为−16.2，BA组为3.6。
- `tests` 中 A_B 是液体差，估计为−6.3。P2_P1 是阶段差，估计为9.9。每行均有95%置信区间和双侧P值。
- `anova_view` 给出方差分析表中的阶段、液体与误差三行。`comparison` 将差值法和方差分析的F值与P值分别放在一起。
- 分别试试把第2期读数都加10、把A读数都加10。每次从原始CSV的副本开始，和[三套数据的复算结果](三语复算结果.csv)逐项核对。

[返回统计课堂总目录](../../README.md)
