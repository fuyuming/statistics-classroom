# 统计课堂 65 · 拉丁方设计，为什么每头牛都吃遍5种饲料还不够？

比较5种饲料，为什么每头牛都吃遍5种还不够？先看每个月吃各种饲料的牛各有几头，再比较加入月份前后的误差均方。

[下载本篇三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article65_latin_square/article65-exercises.zip) · [逐节说明](练习项目/README.md) · [表2的25条原始记录](练习项目/latin_milk.csv) · [三语复算结果](三语复算结果.csv)

## 从哪里开始？

完整解压本篇 ZIP，打开“练习项目”，选择一种语言。按问题0到6顺序运行，共8节。问题0给新试验随机排一张拉丁方，三种语言的安排可以不同。分析教材数据时，保留原表记录的饲料顺序。

|语言|入口|运行方法|
|---|---|---|
|R|[RStudio 项目](练习项目/统计课堂65.Rproj) · [run65.R](练习项目/run65.R)|打开项目，首次运行 `install.packages("agricolae")`。用 `design.lsd()` 排拉丁方。|
|Python|[run65.py](练习项目/run65.py) · [依赖清单](练习项目/requirements.txt)|安装依赖，将工作目录设为“练习项目”。在 Spyder 中按单元运行。|
|MATLAB|[run65.m](练习项目/run65.m)|将“练习项目”设为 Current Folder，按节运行。需要 Statistics and Machine Learning Toolbox。|

数据来自李春喜等《生物统计学》第6版例10-5，表10-12。每行记录一头奶牛在一个月里吃的饲料和产奶量，单位为 kg。5头牛各观察5个月，共25条记录。

## 怎样核对结果？

- 问题2的 `gain_gap` 给出第1个月额外多产50 kg时，饲料A减D的均数差会增加多少。图1左侧的安排增加30 kg，右侧的拉丁方增加0 kg。
- 问题4的 `df_check` 用两种算法核对误差自由度，结果都是12。问题5.1的 `comparison` 核对手算与模型结果，饲料的 F 约为20.608。
- 问题5.2的 `month_compare` 并排给出两个模型的结果。加入月份后，误差平方和从9 496降至7 352 kg²，自由度从16降至12，误差均方从593.50升至612.67 kg²。
- 问题6用完整模型做10对 Tukey 比较。在 `shown` 中看D减A和D减C的同时置信区间，哪一个跨过0？

再复制两份原始数据，一份给2号牛的5条记录各加50 kg，另一份给饲料D的5条记录各加50 kg。分别从头运行，与[原表及两份变式的三语复算结果](三语复算结果.csv)核对。

[返回统计课堂总目录](../../README.md)
