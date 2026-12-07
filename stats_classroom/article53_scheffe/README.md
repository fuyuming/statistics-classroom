# Scheffé多重比较：统计量怎样计算，为什么用F分布？

明哥的微生物世界 · 统计课堂 53

从A、B、C三组共15件独立试样的读数开始，先计算B−A、C−A、B−C：误差平方和SSE→均方误差MSE→标准误SE→t²/(k−1)→Scheffé调整P和同时区间。再用同一对均数差对照Tukey–Kramer的q、临界值、P和区间。本题各组分别5、4、6件。

**Scheffé的保护范围包括所有线性对比，超出全部两两均数差。** 第七节用同一数据计算“B、C两个均数的平均−A”，区分对两个工艺均数各取一半（22 N），与按件数合并原始读数（21.6 N）。默认Scheffé调整P约0.113，95%同时区间−0.43～4.43 N。

- [下载本篇完整练习ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article53_scheffe/%E7%AC%AC53%E7%AF%87%E7%BB%83%E4%B9%A0.zip)
- [先读运行说明与数据定义](练习项目/README.md)
- [R、Python、MATLAB脚本](练习项目/代码/)
- [原始读数](练习项目/data.csv) · [两两比较基准结果](练习项目/results/基准结果.csv) · [含第七节的结果说明](练习项目/results/结果说明.md)

解压后进入“第53篇Scheffe练习”，先读README，任选一种语言按七节运行。R用户打开“统计课堂53.Rproj”；Python使用Spyder；MATLAB使用Run Section。第二遍可将alpha改为0.01，观察临界值、区间与判断。两种方法给出的P已各自包含多重比较调整，直接与alpha比较，无需再次调整。

数据为本篇构造的假设教学数据，断裂力单位N，采用独立、正态、共同误差方差模型。k为模型组数，ν为误差自由度；Scheffé采用共同F界限。其覆盖范围优势不意味着只做两两比较时功效也更高。

方法参考：Rosner, *Fundamentals of Biostatistics*, 8th ed., §12.4, pp.575–576；[NIST Scheffé方法](https://www.itl.nist.gov/div898/handbook/prc/section4/prc462.htm)。正文非两两应用为作者确认的Naeser 1970原始语言实验技术报告，[全文p.130](https://files.eric.ed.gov/fulltext/ED047929.pdf#page=27)，不作为本练习的原始数据。
