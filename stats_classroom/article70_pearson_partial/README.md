# 同样16名婴儿，为什么控制日龄后，相关系数从0.44变成了0.71？——Pearson相关与偏相关

[下载第70篇三语练习包（ZIP）](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article70_pearson_partial/article70-exercises.zip) · [分节说明](练习项目/README.md) · [全部练习文件](练习项目/)

用同一批16名婴儿的资料，先计算出生体重与收缩压的 Pearson 相关系数，再控制测压日龄，计算两列残差的相关系数。原始资料来自 Rosner《Fundamentals of Biostatistics》第8版表11.8。

## 从哪里开始

下载并完整解压练习包，把工作目录设为 `练习项目`。先看 [README](练习项目/README.md)，选一种语言，按顺序运行主脚本的8个小节。图4的模拟有独立脚本，分4节运行。

问题3从样本协方差算起。问题4用图2中1号的实测值和拟合值核对两列残差。问题6解释相关系数为什么增大。问题7把表6的两列排成两行，分别核对普通相关和偏相关的检验。

| 语言 | 表1至表6与图1至图3 | 图4的模拟 | 表6结果 | 模拟结果 |
|---|---|---|---|---|
| R | [run70.R](练习项目/run70.R) | [simulate70.R](练习项目/simulate70.R) | [CSV](results/table6_r.csv) | [CSV](results/simulation_r.csv) |
| Python | [run70.py](练习项目/run70.py) | [simulate70.py](练习项目/simulate70.py) | [CSV](results/table6_py.csv) | [CSV](results/simulation_py.csv) |
| MATLAB | [run70.m](练习项目/run70.m) | [simulate70.m](练习项目/simulate70.m) | [CSV](results/table6_m.csv) | [CSV](results/simulation_m.csv) |

## 对照原表

- [表1原始数据](练习项目/infant_bp.csv)中的每一行是一名婴儿。日龄为测压时的天数，体重单位为 oz，收缩压单位为 mmHg。
- [表2与表4的逐行计算](练习项目/逐行计算.csv)包括离差、离差平方和离差乘积。
- [表5的逐行计算](练习项目/残差逐行计算.csv)给出拟合值、残差、残差平方与残差乘积。解压后在浏览器打开 `两条回归直线的计算.html`，可核对1号的拟合值与残差。

## 核对结果

未控制日龄时，r 约为0.4411，双侧 P 约为0.0872。控制日龄后，偏相关系数约为0.7121，双侧 P 约为0.0029。表6中，前者用一元回归的整体 F，后者用保留日龄后检验体重系数的部分 F。

以总体斜率为0的模型重复模拟10000次。三种软件生成的随机数不同，每种软件内的双侧 t 检验和右尾 F 检验逐次一致。正文图4采用 R 的结果。

[前篇的一元线性回归练习](../article70_simple_linear_regression/) · [统计课堂系列目录](../../README.md)
