# 100人中45人缓解，总体缓解率有多大？——从一个率走进贝叶斯统计

明哥的微生物世界 · 统计课&贝叶斯统计 · 01 基础知识篇。

从贝叶斯公式、先验、似然和后验开始，介绍Beta/Gamma、R分布函数与共轭先验，用同一份45/100教学设例计算可信区间、目标概率和未来20人的人数预测。

- [阅读全文](公众号稿.md)
- [三语练习说明与数据](配套练习/README.md)
- [R、Python、MATLAB脚本目录](配套练习/代码/)
- [单独下载三语练习ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/bayes_single_proportion/bayes_single_proportion.zip)
- [公式与预览图源](图源/说明.md)

下载ZIP后解压进入“单率贝叶斯_三语练习”，先读README，再用自己熟悉的一种语言逐节运行。RStudio打开Rproj；Python在Spyder打开`代码/bayes_rate.py`；MATLAB将项目设为Current Folder并打开`代码/bayes_rate.m`。

输入来自共享教学设例；主分析n=100、x=45、Beta(1,1)先验，后验Beta(46,56)。后验均值45.10%，95%等尾可信区间35.60%—54.78%，P(p>0.4|数据)=84.98%。这些是模型计算，不是原始临床患者资料。

`配套练习/运行结果/`保留各语言计算得到的CSV，四幅科学图由Python脚本生成。运行方法、依赖及改动练习见配套README；验证范围见[VALIDATION.md](VALIDATION.md)。
