# 统计课堂 60 · 二因素方差分析，考虑和不考虑交互作用有什么不同？

在27名产妇的分娩镇痛数据中，A药高剂量组比低剂量组平均多37.78分钟。为什么当B药用15 μg时，平均镇痛时间反而少了5分钟？

[阅读正文](公众号稿.md) · [下载三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article60_factorial_interaction/article60-exercises.zip) · [脚本目录](练习项目/代码/) · [数据与运行说明](练习项目/README.md) · [运行结果](练习项目/运行结果/)

![两种模型的比较。左图不含交互项，三个差均为37.78分钟。右图含交互项，三个差分别为26.67、−5.00和91.67分钟。](文章配图/图1.png)

## 怎样跟着文章练习

完整解压 ZIP，进入“练习项目”，先读 [README](练习项目/README.md)。R、Python、MATLAB 任选一种。想用 `agricolae` 生成分配表并对照正文中的方差分析输出，可选 R。

| 练习 | 要回答的问题 | 对照材料 |
| --- | --- | --- |
| 第1节 | 涂层会改变打磨的作用吗？ | 正文表1的两种假设情形 |
| 第2节 | 怎样把27名产妇随机分到9组，每组3人？ | [随机分配示范表](练习项目/数据/plan.csv) |
| 第3、4节 | 加入交互项后，哪些预测值和F值会变？两种模型的总平方和为什么都是28450？ | [教材例11-2的27条记录](练习项目/数据/analgesic.csv)、正文图1和表2至表4 |
| 第5、6节 | 固定B的剂量怎样比较A的三个剂量？两个高低剂量差又怎样比较？ | 正文式（2）与练习中的简单效应、交互对比 |

随机分配示范表只用于练习分组。分析第3至6节的教材数据时，请按原始记录中的实际剂量分组。

| 软件 | 主脚本 | 原例结果 |
| --- | --- | --- |
| R | [factorial_design.R](练习项目/代码/factorial_design.R) | [R.txt](练习项目/运行结果/R.txt) |
| Python | [factorial_design.py](练习项目/代码/factorial_design.py) | [Python.txt](练习项目/运行结果/Python.txt) |
| MATLAB | [factorial_design.m](练习项目/代码/factorial_design.m) | [MATLAB.txt](练习项目/运行结果/MATLAB.txt) |

Python 第7节可用 [plot_factorial.py](练习项目/代码/plot_factorial.py) 重画图1。
