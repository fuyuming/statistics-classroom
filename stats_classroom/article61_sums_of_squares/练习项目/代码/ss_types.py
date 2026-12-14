# %% 1. 每个剂量组合有几名产妇，镇痛时间平均是多少？
# 统计课堂61（UTF-8）。用同一批人核对Ⅰ、Ⅱ、Ⅲ型平方和与F值。
# 来源：颜艳、王彤《医学统计学》第5版，例11-2、表11-7，第178—179页。
# 在 Spyder 或 VS Code 中打开“练习项目”。依赖见 requirements.txt。
# 依次运行四个单元。选中对象名运行看结果，整份运行后也可在变量浏览器查看。
# 结果供对照，见 运行结果/Python.txt。第4节默认显示图1，不保存文件。
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

root = Path.cwd()
# 从命令行运行时，如果当前目录没有输入文件，改用脚本所在目录的上一级。
if not (root / "数据/analgesic.csv").exists() and "__file__" in globals():
    root = Path(__file__).resolve().parents[1]

pain = pd.read_csv(root / "数据/analgesic.csv")
# 一行是一名产妇。A 的单位为 mg，B 的单位为 μg，duration 是镇痛时间（分钟）。
fields = pain.columns.tolist()
fields
sample = pain.head(6)
sample

# crosstab 按A分行、B分列数人数。pivot_table 对同一组合内的时间求均数。
counts27 = pd.crosstab(pain["A"], pain["B"])
counts27
cell27 = pain.pivot_table(index="A", columns="B", values="duration", aggfunc="mean")
cell27.round(2)
# loc 按实际剂量选行。用5 mg减1 mg，三列依次为26.67、−5.00、91.67分钟。
a_difference = cell27.loc[5] - cell27.loc[1]
a_difference.round(2)
# 试一试：把5改成2.5，比较同一个B剂量下另两个A剂量的均数。

# %% 2. 每格3人，交换顺序会改变A药的F值吗？
# ols 按公式建模，fit 用这27人的数据估计参数。星号包括两个主效应和交互项。
# C 把数字剂量当作分类因素。Sum 采用和为零的编码，便于比较等权行平均。
formula_ab = "duration ~ C(A, Sum) * C(B, Sum)"
formula_ba = "duration ~ C(B, Sum) * C(A, Sum)"
ab27 = ols(formula_ab, data=pain).fit()
ba27 = ols(formula_ba, data=pain).fit()

# typ=1 按顺序计算。typ=2、3在相同的完整模型上分别做Ⅱ型、Ⅲ型检验。
ab_tab27 = anova_lm(ab27, typ=1)
ba_tab27 = anova_lm(ba27, typ=1)
ii27 = anova_lm(ab27, typ=2)
iii27 = anova_lm(ab27, typ=3)
# 调换顺序后交互项的名称也改变。loc 先按名称选出A、B和交互行，再读平方和列。
rows_ab = ["C(A, Sum)", "C(B, Sum)", "C(A, Sum):C(B, Sum)"]
rows_ba = ["C(A, Sum)", "C(B, Sum)", "C(B, Sum):C(A, Sum)"]
# to_numpy 去掉原来的行标签，按已经对齐的顺序填入数值。
ss27 = pd.DataFrame(index=["A", "B", "A:B"])
ss27["A_first"] = ab_tab27.loc[rows_ab, "sum_sq"].to_numpy()
ss27["B_first"] = ba_tab27.loc[rows_ba, "sum_sq"].to_numpy()
ss27["II"] = ii27.loc[rows_ab, "sum_sq"].to_numpy()
ss27["III"] = iii27.loc[rows_ab, "sum_sq"].to_numpy()
ss27.round(2)

# 分子自由度为A的剂量数减1。完整模型估计9个格均数，分母自由度为27−9。
df_A = counts27.shape[0] - 1
df_E27 = ab27.df_resid
mse27 = ab27.ssr / df_E27
ms_A27 = ss27.loc["A"] / df_A
f_A27 = ms_A27 / mse27
f_A27.round(4)
# 四列都为8.4702。试把上面的 "A" 换为 "B"，B的自由度也为2，结果如何？
# Python 从0开始编号，rows_ab[2] 是第3项。PR(>F) 是F检验右尾概率。
interaction = ii27.loc[rows_ab[2], ["F", "PR(>F)"]]
interaction.round(6)
# 交互F约5.073，P约0.00647。回到第1节，比较三个B剂量下A的差异。

# %% 3. 同一批26人，A先进入和B先进入为什么不一样？
# 三个条件同时满足才排除。先看命中的一行，另一个105分钟应保留。
omit = (pain["A"] == 1) & (pain["B"] == 5) & (pain["duration"] == 105)
omitted_row = pain.loc[omit]
omitted_row
# ~ 取反，copy 生成副本，原数据保留27人。左上格应为2，其余为3。
p26 = pain.loc[~omit].copy()
counts26 = pd.crosstab(p26["A"], p26["B"])
counts26
ab = ols(formula_ab, data=p26).fit()
ba = ols(formula_ba, data=p26).fit()

# m0 只用总均数。ma 和 mb 分别按A和B分组。madd 同时含A、B，不含交互。
m0 = ols("duration ~ 1", data=p26).fit()
ma = ols("duration ~ C(A, Sum)", data=p26).fit()
mb = ols("duration ~ C(B, Sum)", data=p26).fit()
madd = ols("duration ~ C(A, Sum) + C(B, Sum)", data=p26).fit()
# ssr 是实测值减拟合值后，逐人平方再相加的结果。full 用上面的完整模型。
rss = pd.Series({
    "mean_only": m0.ssr,
    "A_only": ma.ssr,
    "B_only": mb.ssr,
    "A_plus_B": madd.ssr,
    "full": ab.ssr,
})
rss.round(2)
# 每次相减都用加入该项之前的RSS减去加入后的RSS，单位是分钟²。
ss_first = m0.ssr - ma.ssr
ss_after_B = mb.ssr - madd.ssr
ss_interaction = madd.ssr - ab.ssr
extra = pd.Series({"A_first": ss_first, "A_after_B": ss_after_B, "A:B": ss_interaction})
extra.round(2)

ab_tab = anova_lm(ab, typ=1)
ba_tab = anova_lm(ba, typ=1)
ii = anova_lm(ab, typ=2)
iii = anova_lm(ab, typ=3)
ss26 = pd.DataFrame(index=["A", "B", "A:B"])
ss26["A_first"] = ab_tab.loc[rows_ab, "sum_sq"].to_numpy()
ss26["B_first"] = ba_tab.loc[rows_ba, "sum_sq"].to_numpy()
ss26["II"] = ii.loc[rows_ab, "sum_sq"].to_numpy()
ss26["III"] = iii.loc[rows_ab, "sum_sq"].to_numpy()
ss26.round(2)
# 看A行。Ⅱ型只调整B，得到7634.75。Ⅲ型同时调整B和交互项，得到7274.72。
# 各列都用完整模型的误差均方。26人减9个格均数，误差自由度为17。
df_E26 = ab.df_resid
mse26 = ab.ssr / df_E26
ms_A26 = ss26.loc["A"] / df_A
f_A = ms_A26 / mse26
f_A.round(2)
# 对照表3，依次约9.23、10.34、10.34、9.85。试一试：B行的Ⅱ型与哪列相等？

# %% 4. 第一行按人数平均与按三个B剂量等权平均相差多少？
cell26 = p26.pivot_table(index="A", columns="B", values="duration", aggfunc="mean")
cell26.round(2)
# 直接按8人平均为87.50分钟。axis=1 横向平均三个格均数，第一行得到85.83分钟。
first_by_person = p26.loc[p26["A"] == 1, "duration"].mean()
first_by_person
row26 = cell26.mean(axis=1)
row26.round(4)
# 试将上一处 A 的筛选值换为2.5。该行每格3人，哪两种平均应相同？

# 三格独立，各乘1/3，方差系数为三个1/n之和乘1/9。取倒数得到行精度。
variance_factor = (1 / counts26).sum(axis=1) / 9
precision = 1 / variance_factor
precision
# average 的 weights 用于合并三个行平均。行内仍对三个B剂量等权。
center = np.average(row26, weights=precision)
center
weighted_squares = precision * (row26 - center) ** 2
ss_A_III = weighted_squares.sum()
check_III = pd.Series({"by_hand": ss_A_III, "by_model": ss26.loc["A", "III"]})
check_III.round(4)
# 两种算法应同为7274.7222。下方开关控制是否显示图1，改为 False 可以跳过绘图。
show_figure = True
if show_figure:
    import sys
    from matplotlib import pyplot as plt
    # 临时加入脚本目录，读取配套文件中自编的 figure 函数。
    sys.path.insert(0, str(root / "代码"))
    try:
        from plot_ss import figure
        chart = figure(pain)
        plt.show()
    finally:
        sys.path.pop(0)
