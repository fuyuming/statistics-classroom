# 回归方程算出来了，还要检查什么？——认识统计模型诊断

[下载第73篇三语练习包（ZIP）](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article73_regression_diagnostics/article73-exercises.zip) · [手算练习和答案（PDF）](练习项目/斜率与截距手算练习.pdf) · [分节说明](练习项目/README.md)

用9名健康成年人的体检资料拟合回归直线后，怎样核查推断的前提？从8号的读数算出残差，逐项检查均值趋势、误差方差、正态性和独立性，再比较每条记录对斜率和整条直线的影响。

## 先手算，再用软件核对

解压后进入“练习项目”，先用[9人的原始数据](练习项目/age.csv)填写练习单第1页，算出斜率和截距，再对照第2页。任选一种语言，从问题1按顺序运行到问题13。

| 语言 | 主脚本 | 运行准备 |
| --- | --- | --- |
| R | [run73.R](练习项目/run73.R) | 用 RStudio 打开[统计课堂73.Rproj](练习项目/统计课堂73.Rproj)。问题1至8用自带包，问题9至13按分节说明安装 car、performance 和 see。 |
| Python | [run73.py](练习项目/run73.py) | 运行 `python -m pip install -r requirements.txt` 安装[依赖](练习项目/requirements.txt)，在 Spyder 或 IPython 中按节运行。 |
| MATLAB | [run73.m](练习项目/run73.m) | 需要 Statistics and Machine Learning Toolbox。将当前文件夹设为“练习项目”。 |

## 对照正文练习

- **问题1至4**　按表1的顺序查看每个人的拟合值和残差。遮住8号和9号的残差，用前7人的两项合计把它们算回来。这里用的是全部9人拟合的直线。
- **问题5**　每次暂时拿掉一人，重新拟合并比较斜率。
- **拓展练习，问题6至8**　回到9人模型，比较40岁人群平均总胆固醇的置信区间和一名40岁新个体的预测区间。再把年龄改为60岁。两张完整的 R 输出、手算过程与结果见[练习说明](练习项目/README.md)。
- **问题9至13**　用 car 检查方差变化趋势，结合 easystats 的五张图查看模拟分布、残差趋势与散布、影响点及正态 Q–Q 图。Python 和 MATLAB 复算相同问题，绘图方式见分节说明。

[查看9人诊断结果（CSV）](results/diagnostics.csv)可逐行核对原始残差、杠杆值、标准化残差、暂不纳入某人时的斜率变化、库克距离和外部学生化残差。第7人对斜率影响最大，第8人的库克距离最大。

原始数据来自颜艳、王彤主编《医学统计学》第5版第142页例9-1、表9-1。年龄以岁计，血清总胆固醇的单位为 mmol/L。
