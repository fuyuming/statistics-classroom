# 正交试验也能研究交互作用吗？为什么要把第3列留给温度和含氧量？

**统计课堂 69**　[下载本篇三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article69_orthogonal_interaction/article69-exercises.zip) · [分节说明与R函数手册](练习项目/README.md) · [下载试验记录单](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article69_orthogonal_interaction/试验记录单.html)

温度、含氧量、含水量和pH各有两个水平。怎样从16种组合中选出8种，研究温度与含氧量的交互作用？用颜艳、王彤主编的《医学统计学》第5版例11-4，比较4个条件均数，再到方差分析表中找到交互项。

## 怎样开始

完整解压后进入 `练习项目`，先看 [README.md](练习项目/README.md)。任选一种语言，从问题1到7依次运行。前两节生成8种组合并随机分配给泥盒。问题3开始读取教材数据。

| 语言 | 入口 | 运行环境 |
|---|---|---|
| R | [run69.R](练习项目/run69.R) · [RStudio 项目](练习项目/统计课堂69.Rproj) | 在R控制台运行 `install.packages("FrF2")` 安装依赖 |
| Python | [run69.py](练习项目/run69.py) | 按 [requirements.txt](练习项目/requirements.txt) 安装依赖，在Spyder中分节运行 |
| MATLAB | [run69.m](练习项目/run69.m) | 需要 Statistics and Machine Learning Toolbox |

## 表格与数据

| 文件 | 用途 |
|---|---|
| [L8_columns.csv](练习项目/L8_columns.csv) | 图1的七列正交表和方案号 |
| [snail_design.csv](练习项目/snail_design.csv) | 按方案号排列的8种实际条件 |
| [snail_plan.csv](练习项目/snail_plan.csv) | 图3的随机分配示例，按盒号填写产卵数 |
| [试验记录单.html](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article69_orthogonal_interaction/试验记录单.html) | 将网页另存为HTML文件，打开后可填写、打印或另存为PDF |
| [snail_l8.csv](练习项目/snail_l8.csv) | 表1的8条教材原始记录，含4个因素及每盒产卵数 |
| [三语复算结果.csv](三语复算结果.csv) | 条件均数、差中差、平方和与F检验等23项复算结果 |

## 试验设计回顾

[第59篇　完全随机与随机区组设计](../article59_randomized_block_design/) · [第64篇　交叉设计](../article64_crossover/) · [第65篇　拉丁方](../article65_latin_square/) · [第66篇　尧敦方](../article66_youden_square/) · [第67篇　希腊—拉丁方](../article67_graeco_latin_square/) · [第68篇　正交试验设计](../article68_orthogonal_design/)

[查看表2中7个R函数的用法和示例](练习项目/README.md#前几篇排表用到了哪些r函数) · [论文表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13362750/#molecules-31-02272-t001) · [论文表4](https://pmc.ncbi.nlm.nih.gov/articles/PMC13362750/#molecules-31-02272-t004)
