# 统计课堂 59 · 实验要分五天做，怎样安排才合理？

先把 ZIP 完整解压，进入“练习项目”。R、Python、MATLAB 任选一种，从第1节开始。想按正文学习 `agricolae` 怎样抽签、生成记录表、比较处理均数，请选 R。

先看图1第一天的四个位置。左边有两个A、没有B，右边有一个A和一个B。假如四个读数都增加10 N，按哪种方案分配，B减A会变小？

## 打开哪一份文件

- **R / RStudio**　双击 `统计课堂59.Rproj`，从 Files 打开 `代码/block_design.R`。第一次在 Console 中运行一次 `install.packages("agricolae")`，安装时需要联网。以后直接从第1节开始，选中一段按 Ctrl+Enter，Mac 用 Command+Enter。这里用 R 4.6.1 和 agricolae 1.3-7 验算。
- **Python / Spyder**　将工作目录设为“练习项目”，打开 `代码/block_design.py`。第一次使用时，在该目录的终端里为当前 Python 环境运行 `python -m pip install -r requirements.txt`。从第一个 `# %%` 开始，Ctrl+Enter 逐节运行。F5 可运行整个文件。
- **MATLAB**　需要 Statistics and Machine Learning Toolbox。将 Current Folder 设为“练习项目”，打开 `代码/block_design.m`，用 Run Section 逐节运行。点 Run 可运行全部。若询问如何找到脚本，可选 Add to Path 保持当前文件夹。

先读计算旁的中文注释。单独占一行的对象名就是停下来看结果的地方。例如，运行到第3节，在控制台或命令窗口输入 `case103`，能看到这个试件的实测值、拟合值和残差。用 R 的 Source 或 Python 的 F5 跑完后，如果没有逐项显示结果，可以直接输入对象名，也可以在环境或变量浏览器中查找。

## 从分配表到断裂力

1. **排出五天的随机分配表。** R 用 `design.crd()` 和 `design.rcbd()` 分别抽签。看 `left`、`right`，再看 `book`。Python 和 MATLAB 可先看各自抽出的 `random_crd`、`random_rcbd`，再看已经按图1排好的 `schedule`。不同软件的随机数算法不同，抽签顺序可以不同。三份脚本复算图1时都沿用同一组抽签结果。第一天，左图为 ADCA，右图为 BDAC。看 R 的 `day_change` 或另两种语言的 `design_sensitivity`，首日各加10 N，B减A的变化量依次为−4 N和0 N。
2. **把读数放回对应的位置。** 对照 `数据/空白记录表.csv` 和 `数据/force.csv`。每一行是一个试件。`plots` 是位置编号，`block` 是第几天，`trt` 是处理，`force_N` 是断裂力（N）。这20个读数是教学假设数据，按图1右侧的分配填写。第一天第三件是103号，分到A，读数49 N。三种语言都可以看 `force_table`，再看 R 的 `day_original` 或其余两种语言的 `anova_force`。处理均方87.533除以误差均方1.825，得到处理F约47.96。
3. **改动第一天的四个数。** 看 `case103`，实测49变为59，拟合值48.65变为58.65，残差都是0.35 N。看 `difference_N`，B减A前后都是−4.8 N。再读 `force_compare`，横向比较改动前后，纵向比较两种模型。忽略日期时处理F从5.24降到2.83，保留日期时仍是47.96。表3的两种分析都使用右图的同一批数据。

重新抽签只用来练习设计。分析已经测完的试件时，一定要读回实验当时的分配记录。

## 用教材数据再做一次

`数据/birth_weight.csv` 来自颜艳、王彤主编《医学统计学》第5版第4章第3节，例4-3、例4-4，第60—63页。每行一名孕妇，三列依次是区组、补充剂和新生儿出生体重（g）。这里沿用第14课的30条记录。

| 练习 | 看哪个对象 | 怎样核对 |
|---|---|---|
| 第4节 | `counts` | 10个区组，每个区组内A、B、C各一人。MATLAB 看 GroupCount 列。 |
| 第5节 | `table4` | 第1区组B减A为200 g，第2区组为−130 g，十个差值平均为−392 g。 |
| 第6节 | `comparison` | 忽略区组与保留区组的误差自由度为27和18，B减A的标准误为136.30和104.21 g。 |
| 第7节 | R 看 `overall`，另外两种看 `overall_F` | 补充剂整体检验 F(2,18) 约为9.506，P约为0.00152。 |
| 第7节 | R 看 `single_ci` 和 `pairs_all$supplement`，另两种看 `specified_BA` 和下段的三对结果 | B减A的单个95%置信区间为−610.93至−173.07 g，三对比较中这一对的Tukey同时95%区间为−657.96至−126.04 g。 |

R 里 `HSD.test()` 的 `group = FALSE` 给出 `pairs$comparison`，其中A减B为392 g。Python 的 `tukey_intervals`、MATLAB 的 `tukey_table` 按B减A列出，方向相反。先看调整后的P值，再对照 R 用 `group = TRUE` 得到的 `letters_out$groups`。A标a，B和C都标b。B和C共享字母说明本次未检出差异。

这两道题的区组都完整且均衡，按区组与处理相加的模型计算。R 用 `aov`、`lm` 拟合，Python 用各组均数和残差复算，MATLAB 用 `fitlm`、`anovan` 和 `multcompare`。原例可对照 `运行结果/R.txt`、`运行结果/Python.txt` 或 `运行结果/MATLAB.txt`，显示的小数位数略有差别。正文中126天的论文数据按原文引用，未纳入这两道练习。

## 改一个数，自己检查

把第1节的 `shift_N` 从10改为15，先预测两个变化量，再按顺序重跑第1至3节。左图第一天的两个A各多了15 N，五个A平均多6 N，B减A就会少6 N。右图的A和B各多3 N，作差仍然抵消。再看 `case103`，实测值已经是64 N，残差为什么还是0.35 N？改回10可复现正文。

## 可选绘图

Python 第8节调用同目录的 `plot_blocks.py`，显示图1、图2和式（1）。若只想计算，将 `show_figures` 改成 `False`。中文字体可用微软雅黑、苹方或 Noto Sans CJK SC。要保存三张 PNG，可在“练习项目”目录运行下列命令。

```sh
python 代码/plot_blocks.py --save 复算配图
```
