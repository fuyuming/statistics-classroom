# 测压日龄相同的婴儿，体重相差10盎司，平均收缩压相差多少？——多元线性回归

[下载第72篇三语练习包（ZIP）](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article72_multiple_linear_regression/article72-exercises.zip) · [分节说明](练习项目/README.md) · [全部练习文件](练习项目/)

用16名婴儿的记录，估计在测压日龄相同的条件下，体重相差10盎司时的平均收缩压差。再用成人血压资料，看看身高、体重和 BMI 同时进入模型后，BMI 的系数为什么难以解释。

## 从哪里开始

完整解压练习包，将工作目录设为 `练习项目`，先读[运行说明](练习项目/README.md)。任选一种语言，从问题1按顺序运行到问题10。中间结果保留在当前会话中。

| 语言 | 主脚本 | 运行准备 |
| --- | --- | --- |
| R | [run72.R](练习项目/run72.R) | 用 RStudio 打开 [统计课堂72.Rproj](练习项目/统计课堂72.Rproj)。问题1至8使用 R 自带的包，问题9、10需安装 car。 |
| Python | [run72.py](练习项目/run72.py) | 运行 `python -m pip install -r requirements.txt` 安装[依赖](练习项目/requirements.txt)，在 Spyder 或 IPython 中运行并查看结果。 |
| MATLAB | [run72.m](练习项目/run72.m) | 需要 Statistics and Machine Learning Toolbox。 |

## 对照数据与结果

- **问题1至4**　[16名婴儿的测压记录](练习项目/infant_bp.csv)中，体重是在测量血压时称得的。看问题2中 weight 这一行，再看问题3的 comparison_mean_difference。测压日龄相同，体重高10盎司的一组，估计平均收缩压高1.26 mmHg，95%置信区间为0.51至2.00 mmHg。
- **问题5至8**　整体 F 约为48.08。先纳入日龄再加入体重，体重项的部分 F 约为13.38，等于该项的 t 值的平方。比较 R² 增量和偏 R² 的分母，再把盎司换成克，核对同一体重差对应的估计值。
- **问题9和10**　先看婴儿的体重和日龄两项的方差膨胀因子（VIF）。再用[成人教学数据](练习项目/adult_bp.csv)中五项记录均完整的951人比较两个模型。两个模型都纳入年龄、身高和 BMI，只有第一个还纳入体重。对照 BMI 的系数、标准误和 VIF，说明两个模型各自固定了哪些条件。

图1、图3、图4、图5的 R 输出依次对应问题2、4、6、9。图6与图7对应问题10的两个模型。数据来源、变量单位和改动练习见[分节说明](练习项目/README.md)。
