# 统计课堂 59 · 实验要分五天做，怎样安排才合理？从完全随机设计到随机区组设计

四种表面处理各用5个试件，仪器每天只能测4件。若第一天读数都升高10 N，怎样分配试件才能让处理均数之差保持不变？

[阅读正文](公众号稿.md) · [下载三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article59_randomized_block_design/article59-exercises.zip) · [脚本目录](练习项目/代码/) · [数据与运行说明](练习项目/README.md) · [运行结果](练习项目/运行结果/)

![五天的两种实验方案。左侧20件一起抽签，右侧每天单独抽签。](文章配图/图1.png)

## 怎样跟着文章练习

完整解压 ZIP，进入“练习项目”，先读 [README](练习项目/README.md)。R、Python、MATLAB 任选一种，从第1节开始。要跟着正文使用 `agricolae` 排出分配表、读取方差分析结果和做 Tukey 两两比较，请选 R。

| 正文内容 | 练习 | 需要的数据 |
| --- | --- | --- |
| 图1、表1至表3 | 第1至3节。先找103号试件，再把首日增量从10改成15，比较两种模型的处理F。 | [空白记录表](练习项目/数据/空白记录表.csv) · [20个假设读数](练习项目/数据/force.csv) |
| 图2、表4至表5、式（1） | 第4至7节。算出十个区组内的B减A，比较标准误，再看三对比较和字母分组。 | [30例出生体重](练习项目/数据/birth_weight.csv) |

| 软件 | 主脚本 | 原例结果 |
| --- | --- | --- |
| R | [block_design.R](练习项目/代码/block_design.R) | [R.txt](练习项目/运行结果/R.txt) |
| Python | [block_design.py](练习项目/代码/block_design.py) | [Python.txt](练习项目/运行结果/Python.txt) |
| MATLAB | [block_design.m](练习项目/代码/block_design.m) | [MATLAB.txt](练习项目/运行结果/MATLAB.txt) |

Python 第8节可选绘图，调用同目录下的 [plot_blocks.py](练习项目/代码/plot_blocks.py)。数据来源、软件依赖和分节操作见[练习说明](练习项目/README.md)。
