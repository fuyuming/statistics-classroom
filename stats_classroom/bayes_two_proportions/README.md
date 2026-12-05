# 45%和60%，差异有多大？——两个独立率的贝叶斯比较

明哥的微生物世界 · 统计课&贝叶斯统计 · 02 独立两率篇。

从A组45/100、B组60/100出发，分别更新两组Beta后验，计算率差的等尾可信区间、HDI和目标概率，再以边际似然与贝叶斯因子比较共享率模型和独立两率模型。

- [阅读全文](公众号稿.md)
- [三语练习说明与数据](配套练习/README.md)
- [R、Python、MATLAB脚本目录](配套练习/代码/)
- [单独下载三语练习ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/bayes_two_proportions/bayes_two_proportions.zip)
- [公式与预览图源](图源/说明.md)
- [运行核对](VALIDATION.md)

下载ZIP并完整解压后，先读README，再用自己熟悉的一种语言从第一节向下运行。RStudio打开Rproj；Python在Spyder打开`代码/bayes_two_rates.py`；MATLAB将项目根目录设为Current Folder并打开`代码/bayes_two_rates.m`。

两组各100人、28天同一缓解标准；双率模型下采用独立Beta(1,1)先验，后验为Beta(46,56)和Beta(61,41)。率差定义为B减A，后验均值约14.7个百分点；R的95%等尾可信区间约1.09—28.03个百分点，95% HDI约1.33—28.26个百分点；B更高及高出10个百分点的后验概率约98.3%和75.3%。抽样结果是Monte Carlo近似。

共享率模型同样使用Beta(1,1)先验。两模型边际似然约0.00005952、0.00009803，BF10约1.646883，属于微弱证据；两模型先验概率各0.5时，双率模型的后验概率约62.2%。这个模型概率与98.3%的条件方向概率回答不同问题。

输入是教学设例的分组汇总计数。`配套练习/运行结果/`保留各语言实际计算的CSV；Python生成正文中文科学图，R/MATLAB生成各自结果目录下的英文标签图。参数、依赖、分节、输出字段和改动练习见配套README。
