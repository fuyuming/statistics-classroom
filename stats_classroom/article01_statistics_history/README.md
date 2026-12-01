# 统计课堂01 · 从死亡记录到AI，统计学这几百年在忙什么？

这份后补的编程练习对应[第01篇](https://mp.weixin.qq.com/s/MUFc6u-pouYnnDUhW9v5Yw)讲随机分配的一段。1948年的肺结核试验比较“卧床休息加链霉素”与“卧床休息”。六个月时，两组死亡比例各是多少，相差多少个百分点？

[数据表](data/mrc_streptomycin_1948.csv)摘录了原报告的两组人数和死亡人数。联合治疗组55人中有4人死亡，对照组52人中有14人死亡。数据见原始论文第771页六个月死亡结果及表II。[Medical Research Council, BMJ, 1948](https://www.bmj.com/content/bmj/2/4582/769.full.pdf#page=3)

## 选一种语言复算

从本篇文件夹打开[脚本目录](code/)。R运行 `Rscript code/streptomycin_1948.R`，Python运行 `python code/streptomycin_1948.py`，MATLAB运行 `run('code/streptomycin_1948.m')`。

两组的六个月死亡比例分别为7.27%和26.92%。用对照组减去联合治疗组，得到19.65个百分点的风险差。用联合治疗组除以对照组，得到0.270的相对风险。
