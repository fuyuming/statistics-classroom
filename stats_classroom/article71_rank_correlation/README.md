# 同一组数据，三种相关系数怎么选？——Pearson、Spearman 与 Kendall

[下载第71篇三语练习包（ZIP）](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article71_rank_correlation/article71-exercises.zip) · [分节说明](练习项目/README.md) · [全部练习文件](练习项目/)

用9名成人的年龄与总胆固醇、24名新生儿的两次 Apgar 评分，比较原始读数的线性关系与名次的先后关系。先看散点图，再看并列秩怎样影响计算和检验。

## 从哪里开始

下载并完整解压练习包，把工作目录设为 `练习项目`，先读[运行说明](练习项目/README.md)。任选一种语言，从问题1按顺序运行到问题8。后面的小节会用到前面算出的结果。

| 语言 | 主脚本 | 运行准备 |
| --- | --- | --- |
| R | [run71.R](练习项目/run71.R) | 在 RStudio 打开 [统计课堂71.Rproj](练习项目/统计课堂71.Rproj)，安装 rstatix 包。 |
| Python | [run71.py](练习项目/run71.py) | 在项目目录运行 `python -m pip install -r requirements.txt`，依赖见 [requirements.txt](练习项目/requirements.txt)。 |
| MATLAB | [run71.m](练习项目/run71.m) | 需要 Statistics and Machine Learning Toolbox。 |

## 对照原表与运行结果

- **问题1**　改变曲线形状，观察三个相关系数。比较单调上升的曲线和先降后升的曲线。
- **问题2至5**　[表1的9名成人（age.csv）](练习项目/age.csv)中，3号和8号是唯一的一对逆向对。Pearson 相关系数约为0.9456，Spearman 秩相关系数约为0.9833，Kendall 秩相关系数约为0.9444。
- **问题6至8**　[表2的24名新生儿（apgar.csv）](练习项目/apgar.csv)中，每行是同一个孩子在1分钟和5分钟的评分。用平均秩得到 Spearman 系数约0.5927，双侧近似 P 约为0.0023。计入并列后，Kendall τ-b 约为0.5493。

文章图3、图4和图5的 R 输出分别对应问题3、5和8。问题7还可以用两列秩的回归结果核对式（3b）算出的 t 值。
