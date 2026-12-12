# 统计课堂 57 · 生物学重复和技术重复有什么区别？实验到底要重复几次？

同一份血清测三遍，和三位供者各测一遍，能回答同一个问题吗？从供者转到整笼分配饲料的例子，看看独立重复数怎样影响标准误和样本量。

[阅读正文](公众号稿.md) · [下载三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article57_biological_technical_replicates/article57-exercises.zip) · [三语脚本](练习项目/代码/) · [数据与运行说明](练习项目/README.md) · [运行结果](运行结果/)

![图1　每笼6个圆点和表示笼均值的菱形同色](文章配图/图1.png)

每笼用一种颜色。圆点表示每只小鼠的7天体重增量，菱形表示该笼的均值。比较两种饲料时，每组有4个独立的笼级重复。

## 两道选做题

解压本篇 ZIP，进入“练习项目”，先读 [README](练习项目/README.md)。三种语言任选一种。

| 正文位置 | 练习 | 如何运行 |
| --- | --- | --- |
| 表2 | 比较按笼分析和误按小鼠分析的标准误 | 顺序运行第1至4节。第5节可选，观察只改1号笼时的结果。 |
| 图2 | 把希望识别的差异从0.30 g改成0.20 g，比较每组所需的笼数 | R和MATLAB可直接运行第6节。Python先运行第1节，再运行第6节。 |

| 语言 | 主脚本 | 默认参数下的控制台输出 |
| --- | --- | --- |
| R | [cage_feed.R](练习项目/代码/cage_feed.R) | [R.txt](运行结果/R.txt) |
| Python | [cage_feed.py](练习项目/代码/cage_feed.py) | [Python.txt](运行结果/Python.txt) |
| MATLAB | [cage_feed.m](练习项目/代码/cage_feed.m) | [MATLAB.txt](运行结果/MATLAB.txt) |

[小鼠增重数据](练习项目/数据/cage_feed.csv)为教学示例。每笼6只，饲料按笼分配。功效规划使用另设的参数。文中肉鸡研究的数据来自论文报告，未纳入本练习。
