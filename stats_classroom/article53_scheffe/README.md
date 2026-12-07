# Scheffé多重比较：从一个差值到所有线性对比

明哥的微生物世界 · 统计课堂 53

从三种工艺的15件独立试样读数出发，比较B−A、C−A和B、C各半相对A的平均差异。三套脚本按同一口径计算共同MSE、对比估计和标准误，再对照普通t与Scheffé的临界值、区间和P值。

- [下载本篇完整练习ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article53_scheffe/%E7%AC%AC53%E7%AF%87%E7%BB%83%E4%B9%A0.zip)
- [先读运行说明与数据定义](练习项目/README.md)
- [R、Python、MATLAB脚本](练习项目/代码/)
- [原始读数](练习项目/data.csv) · [基准结果](练习项目/results/基准结果.csv)

解压后进入“第53篇Scheffe练习”，先读README，再任选一种语言逐节运行。R用户打开“统计课堂53.Rproj”；Python使用Spyder；MATLAB使用脚本中的分节。

数据为本篇构造的假设数据，断裂力单位为N。计算采用独立、正态、共同误差方差模型；Scheffé保护同一模型下所有系数和为零的线性对比。本项目练习修改显著性水平与比较权重，先根据研究问题规定比较目标，再解释对应的区间和P值。

方法参考：Rosner, *Fundamentals of Biostatistics*, 8th ed., §12.4, pp.567–569、575–576；[NIST Scheffé方法说明](https://www.itl.nist.gov/div898/handbook/prc/section4/prc462.htm)。
