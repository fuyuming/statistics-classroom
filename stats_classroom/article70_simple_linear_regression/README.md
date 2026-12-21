# 9个人里没有一个40岁，怎样估计40岁人群的平均胆固醇水平？——认识一元线性回归

**统计课堂 70**　[下载本篇三语练习 ZIP](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article70_simple_linear_regression/article70-exercises.zip) · [分节说明](练习项目/README.md)

颜艳、王彤主编的《医学统计学》第5版例9-1给出了9名健康成年人的年龄与血清总胆固醇读数。练习从画散点图开始，手算斜率和截距，再用软件估计40、41、50岁人群的平均水平，比较不同斜率下的残差平方和。

## 三语独立练习

完整解压 ZIP 后进入 `练习项目`，先阅读 [README.md](练习项目/README.md)，再按问题1至8依次运行。R、Python、MATLAB脚本均可独立完成同一组计算。数据文件和依赖说明也在该目录中。

| 语言 | 入口 | 运行环境 |
|---|---|---|
| R | [run70.R](练习项目/run70.R) | R自带 `stats` 包。命令行可运行 `Rscript --vanilla run70.R` |
| Python | [run70.py](练习项目/run70.py) | Python 3、NumPy、pandas、matplotlib、statsmodels。依赖见 [requirements.txt](练习项目/requirements.txt) |
| MATLAB | [run70.m](练习项目/run70.m) | MATLAB及 Statistics and Machine Learning Toolbox |

## 数据与输出

- [表1的原始数据 age.csv](练习项目/age.csv) 收录9人的年龄和血清总胆固醇读数。
- [三语复算结果.csv](三语复算结果.csv) 列出35项结果，可逐项对照手算与软件输出。

## 第七节的原始研究

[论文表2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13499874/#Tab2) 给出用左股骨长度估计校正身高的回归方程。[补充表1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13499874/#MOESM1) 中的第94号和第152号对应文中讨论的两例。
