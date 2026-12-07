# Scheffé多重比较：统计量怎样计算，为什么用F分布？

明哥的微生物世界 · 统计课堂 53

从三种工艺的15件独立试样读数开始，计算B−A、C−A、B−C。先得到共同MSE和均数差标准误，再将t²/(k−1)与共同F临界值比较；通过每对组间平方和不超过全部组间平方和，解释这个界限的来源。最后用同一对均数差对照Tukey–Kramer的q统计量、两种方法的门槛、调整P和同时置信区间。

- [下载本篇完整练习ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article53_scheffe/%E7%AC%AC53%E7%AF%87%E7%BB%83%E4%B9%A0.zip)
- [先读运行说明与数据定义](练习项目/README.md)
- [R、Python、MATLAB脚本](练习项目/代码/)
- [原始读数](练习项目/data.csv) · [基准结果](练习项目/results/基准结果.csv)

解压后进入“第53篇Scheffe练习”，先读README，任选一种语言按六节逐步运行。R用户打开“统计课堂53.Rproj”；Python使用Spyder；MATLAB使用Run Section。同一对比较满足q=根号2×|t|、t²/(k−1)=q²/[2(k−1)]；本题各组样本量不等，q对照采用Tukey–Kramer。第二遍可将alpha改为0.01，观察两套临界值、区间与判断。

数据为本篇构造的假设教学数据，断裂力单位为N，采用独立、正态、共同误差方差模型。k是模型中的组数，ν为误差自由度；t²/(k−1)使用Scheffé的共同F界限校准，单项t²的F(1,ν)关系以对应均数相等的零假设为前提。

方法参考：Rosner, *Fundamentals of Biostatistics*, 8th ed., §12.4, pp.575–576；[NIST Scheffé方法说明](https://www.itl.nist.gov/div898/handbook/prc/section4/prc462.htm)。

两种方法给出的P均已包含多重比较调整，直接与alpha比较即可，无需再作Bonferroni或Holm调整。
