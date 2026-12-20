# 统计课堂 66 · 每个瘤系只有3只裸鼠，怎样比较4种药物组分？——尧敦方设计

4 种组分，每个瘤系只能试 3 种。先看 A 和 B 在哪些瘤系中一起出现，再用 12 条原始记录，比较控制瘤系和剂量前后的组分平方和。

[下载本篇三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article66_youden_square/article66-exercises.zip) · [逐节说明](练习项目/README.md) · [表1的12条原始记录](练习项目/youden.csv) · [三语复算结果](三语复算结果.csv)

## 从哪里开始？

完整解压本篇 ZIP，进入“练习项目”文件夹。选择一种语言，从问题0到问题7依次运行。问题0为新试验随机排表。分析教材数据时，沿用 `youden.csv` 中的原始安排。

| 语言 | 入口 | 运行方法 |
| --- | --- | --- |
| R | [RStudio 项目](练习项目/统计课堂66.Rproj) · [run66.R](练习项目/run66.R) | 打开项目。首次在控制台分别执行 `install.packages("agricolae")` 和 `install.packages("car")`。 |
| Python | [run66.py](练习项目/run66.py) · [依赖清单](练习项目/requirements.txt) | 在当前 Python 环境安装依赖，将工作目录设为“练习项目”。在 Spyder 中按单元运行，可在变量浏览器查看结果。 |
| MATLAB | [run66.m](练习项目/run66.m) | 将“练习项目”设为当前文件夹，按节运行。需要 Statistics and Machine Learning Toolbox。 |

数据来自郑杰主编《试验设计与数据分析——基于R语言应用》第1版第164页例9-1、表9-1。每行对应一只裸鼠，记录瘤系、剂量、药物组分和移植瘤增殖读数。

## 怎样核对结果？

- 问题3的 `models` 列出四个模型的残差平方和与自由度。只考虑瘤系和剂量时，还剩 6 个自由度。再加入组分，误差自由度剩 3 个，残差平方和从 2690.1667 降到 890.75。
- 问题4先看 `type2` 表的 `component` 行。调整瘤系和剂量后，组分平方和约为 1799.4167，F（3，3）＝2.0201，P＝0.2891。问题5的 `comparison` 可以核对手算与软件结果。
- 问题6和7把Ⅰ号瘤系的三个读数各加 30。先预测哪些组分的原始均数会变，再查看 `variant` 和 `trace`，核对调整后的检验与每只裸鼠的残差。

[回看第65篇拉丁方练习](../article65_latin_square/) · [返回统计课堂总目录](../../README.md)
