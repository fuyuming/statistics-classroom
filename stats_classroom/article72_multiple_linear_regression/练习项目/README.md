# 统计课堂72　多元线性回归

测压日龄相同，体重相差10盎司的两组婴儿，平均收缩压相差多少？选一种语言即可完成全部10个问题。

## 先打开哪个文件

完整解压 ZIP，把工作目录设为“练习项目”。脚本、infant_bp.csv 和 adult_bp.csv 应在同一层。婴儿数据来自 Rosner《Fundamentals of Biostatistics》第8版表11.8。例11.43说明，表头 Birthweight 记录的是测血压时称得的体重，与出生时的体重可能不同。每行是一名婴儿。id 是编号，age 是测压日龄（天），weight 是测压时体重（盎司），sbp 是收缩压（毫米汞柱）。

adult_bp.csv 是《高级生态学》第2讲的 NHANES 2017–2018 成人教学子样本，含 age（岁）、weight（kg）、bmi（kg/m²）、height（cm）和 sbp（第2、3次收缩压平均值，mmHg）。原表1000人，统一保留5列均完整的951人，不加权，仅复现教学示例。数据说明见 [R. W. Nahhas 教材附录 A](https://bookdown.org/rwnahhas/RMPH/appendix-datasets.html)。

- **R**　用 RStudio 打开“统计课堂72.Rproj”，再打开 run72.R。问题1至8使用 R 自带的包。问题9和10还要用 car 包，首次使用时先在控制台运行 install.packages("car")。把光标移到问题1，使用 Run Current Section，依次运行到问题10。整份运行可选 Source with Echo，结束后在 Console 输入对象名。
- **Python**　用当前解释器在本目录执行 python -m pip install -r requirements.txt 安装依赖。Spyder 中打开 run72.py，把工作目录设为该文件夹，从第一个 # %% 单元顺序运行。整份运行可用 F5 或在 IPython 中运行 %run run72.py。交互单元通常只显示末项，其余对象在控制台输入名称查看。命令行直接运行 python run72.py 只执行计算，退出后不保留交互对象。
- **MATLAB**　需要 Statistics and Machine Learning Toolbox。把 Current Folder 设为本文件夹，打开 run72.m，从问题1起逐节 Run Section，或 Run 整份。在命令行窗口输入对象名查看结果。

各节沿用前面的对象，不会写出新文件。先按原始数值做一遍。若提示找不到数据，先检查工作目录。若提示找不到 fit，先运行问题1和2。

## 去哪里看结果

| 问题 | 查看对象 | 核对要点 |
| --- | --- | --- |
| 1 | d、first_last、raw_difference、other_gap_oz、other_gap_sbp、pair_average | 表1有16行。1号减16号与8号减12号，体重差均10 oz；实测收缩压差分别1和6 mmHg，平均3.5 mmHg。 |
| 2 | fit_result | 图1用 R 的完整输出。三种语言都看 weight 行，斜率约0.12558 mmHg/oz。 |
| 3 | prediction_table、comparison_mean_difference | 图2中1号与16号的拟合值约88.07和86.81，均值差约1.26 mmHg。10号残差约6.70 mmHg。 |
| 4 | ci_weight、ci_10、ci_gap | 图3的95%区间从每盎司换到10盎司，约0.51至2.00 mmHg。 |
| 5 | regression_overview | 图1的整体 F 约48.08，R² 约0.8809，调整 R² 约0.8626。 |
| 6 | added_weight、test_decomposition | 图4的部分 F 约13.377，等于体重项的 t²。R 与 Python 比较两个模型，MATLAB 用 coefTest 只检验体重，并用两模型残差平方和复算。 |
| 7 | partial_residual_table、partial_results | 两列残差的相关约0.7121，斜率约0.12558。偏 R² 约50.71%，R² 增加约12.25个百分点。 |
| 8 | fit_grams_summary、unit_check | 同一个体重差用克表示，斜率改变，平均收缩压差不变。 |
| 9 | infant_r、infant_vif、age_b、age_p、age_lo、age_hi | 婴儿体重与日龄的相关及体重项 VIF；分别查看 age、weight 的估计、SE、P，并查看 age 的95%区间。两变量公式应核对 infant_vif。 |
| 10 | n_adult、adult_full_summary、adult_reduced_summary、adult_full_vif、adult_reduced_vif | 成人完整行数为951。比较纳入与不纳入体重的两个模型；BMI 的 VIF 由69.93降至1.0003，图6中体重的 VIF 约为88.84。不能为显著而删项，两个模型的约束条件不同。 |

图1、3、4、5、6、7为 R 的结果。三种软件列名和显示精度有差别。双侧 P 值在 R 看 Pr(>|t|)，在 Python 看 P>|t|，在 MATLAB 看 pValue。Python 若提示条件数较大，可在问题8观察换单位对数值尺度的影响，仅由这个提示不能判定自变量间存在严重共线性。

## 改动练习

只把问题3的 comparison_gap 从10改为5，重跑问题3、4。现在比较135和130 oz，日龄都为3天。核对 comparison_mean_difference 约为0.63 mmHg，ci_gap 约为0.26至1.00 mmHg。ci_10 保留原题的区间。再运行问题8，核对相同的5盎司差距改用克表示后估计是否一致。

在问题10，先分别读两个模型中 bmi 这一行的估计、标准误和双侧 P 值，再看两份 VIF。R 用 car::vif，Python 用含截距的设计矩阵计算各项 VIF，MATLAB 用 fitlm 逐项做辅助回归。改变了固定的条件，斜率的含义也随之改变。
