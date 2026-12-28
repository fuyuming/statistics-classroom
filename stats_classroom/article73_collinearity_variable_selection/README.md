# 统计课堂 73　体重的 VIF 最高，为什么最后留下了它？——共线性与解释变量的选择

[下载第73篇三语练习包（ZIP）](https://raw.githubusercontent.com/fuyuming/statistics-classroom/main/stats_classroom/article73_collinearity_variable_selection/article73-exercises.zip)

年龄、体重、身高和 BMI 一起解释收缩压时，体重的 VIF 为什么高达 88.84？如果研究问题恰好是体重，能不能因为 VIF 最高就把它删掉？本项目沿着这两个问题，练习怎样根据研究问题选择调整变量。

[查看图1和图5两个方程的完整系数表与 R 命令](results/weight-standard-errors.txt)

在两张表里找 `weight` 行、`Std. Error` 列。保留 BMI 和去掉 BMI 时，体重系数的标准误分别约为0.205010和0.024516 mmHg/公斤，前者是后者的8.36倍。图3中的9.43倍以体重的 VIF 为1、体重总变异和误差方差保持不变的情形为参照。

## 从这里开始

完整解压 ZIP，进入“练习项目”，保留 `adult_bp.csv`，任选一种语言，从问题1按顺序运行到问题7。三套程序使用同一份成人体检资料。

| 语言 | 主脚本 |
| --- | --- |
| R | [run73.R](练习项目/run73.R)，在 [统计课堂73.Rproj](练习项目/统计课堂73.Rproj) 中打开 |
| Python | [run73.py](练习项目/run73.py)，依赖见 [requirements.txt](练习项目/requirements.txt) |
| MATLAB | [run73.m](练习项目/run73.m) |

## 七节练习分别回答什么

1. 核对原始1000人、完整951人的样本数。
2. 读四变量模型的系数、区间和 VIF，对照共线性图。
3. 用辅助回归理解体重还剩多少变异，以及 VIF 和标准误为何膨胀。
4. 比较去掉身高、去掉 BMI 后的 VIF，估计同年龄、同身高时体重相差10公斤对应的平均收缩压差。
5. 改用年龄、身高和 BMI 解释收缩压，回答“每高1 kg/m²”对应的比较。
6. 改变身高，观察 BMI 与体重两项如何共同决定比较结果。
7. 用 AIC 比较逐步筛选路径，判断软件选择与研究问题是否一致。

关键输出可与 [results/comparison.csv](results/comparison.csv) 对照。数据文件为 [adult_bp.csv](练习项目/adult_bp.csv)，来自 [Nahhas 教材附录 A](https://bookdown.org/rwnahhas/RMPH/appendix-datasets.html) 的 NHANES 2017—2018 成人教学子样本。分析是未加权的教学示例，不直接代表全美成人。
