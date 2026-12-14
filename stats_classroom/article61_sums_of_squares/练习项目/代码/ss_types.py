# %% 1. 27名产妇，先看每个剂量组合有几人和均数
# 打开“练习项目”目录。依次运行四节，在交互窗口选中对象名运行即可查看表格。
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

root = Path.cwd()
if not (root / "数据/analgesic.csv").exists() and "__file__" in globals():
    root = Path(__file__).resolve().parents[1]

pain = pd.read_csv(root / "数据/analgesic.csv")
counts27 = pd.crosstab(pain["A"], pain["B"])
counts27
# pivot_table 先按A、B两种剂量组合求均数，九格均数便于观察交互作用。
cell27 = pain.pivot_table(index="A", columns="B", values="duration", aggfunc="mean")
cell27.round(2)

# %% 2. 27人四列平方和、交互作用的F和P
# 星号展开成两个主效应加交互项。Sum指定和为零的编码，便于解释Ⅲ型。
formula_ab = "duration ~ C(A, Sum) * C(B, Sum)"
formula_ba = "duration ~ C(B, Sum) * C(A, Sum)"
ab27 = ols(formula_ab, data=pain).fit()
ba27 = ols(formula_ba, data=pain).fit()
# 交换顺序后交互项的名称也跟着变。按行名重排，确保两张表都按A、B、交互项比较。
# anova_lm 的 typ 依次取1、2、3，对应三种平方和。先看A行，再看交互项是否相同。
rows_ab = ["C(A, Sum)", "C(B, Sum)", "C(A, Sum):C(B, Sum)"]
rows_ba = ["C(A, Sum)", "C(B, Sum)", "C(B, Sum):C(A, Sum)"]
ss27 = pd.DataFrame({
    "A_first": anova_lm(ab27, typ=1).loc[rows_ab, "sum_sq"].to_numpy(),
    "B_first": anova_lm(ba27, typ=1).loc[rows_ba, "sum_sq"].to_numpy(),
    "II": anova_lm(ab27, typ=2).loc[rows_ab, "sum_sq"].to_numpy(),
    "III": anova_lm(ab27, typ=3).loc[rows_ab, "sum_sq"].to_numpy(),
}, index=["A", "B", "A:B"])
ss27.round(2)
# PR(>F)是F检验的右尾概率，在交互项这一行读F和P。
interaction = anova_lm(ab27, typ=2).loc[rows_ab[2], ["F", "PR(>F)"]]
interaction.round(6)

# %% 3. 左上格删去105分钟后，比较两种顺序、Ⅱ型和Ⅲ型
# 另一个105分钟属于不同剂量组合，不能一起删掉。
omit = (pain["A"] == 1) & (pain["B"] == 5) & (pain["duration"] == 105)
pain.loc[omit]
p26 = pain.loc[~omit].copy()
counts26 = pd.crosstab(p26["A"], p26["B"])
counts26
ab = ols(formula_ab, data=p26).fit()
ba = ols(formula_ba, data=p26).fit()
ss26 = pd.DataFrame({
    "A_first": anova_lm(ab, typ=1).loc[rows_ab, "sum_sq"].to_numpy(),
    "B_first": anova_lm(ba, typ=1).loc[rows_ba, "sum_sq"].to_numpy(),
    "II": anova_lm(ab, typ=2).loc[rows_ab, "sum_sq"].to_numpy(),
    "III": anova_lm(ab, typ=3).loc[rows_ab, "sum_sq"].to_numpy(),
}, index=["A", "B", "A:B"])
ss26.round(2)
# 下列五个模型依次是只用总均数、只A、只B、A+B和含交互。ssr 是每个模型的残差平方和。
# 前两项相减得A先放的平方和，第三项减第四项得A后放的平方和。
m0 = ols("duration ~ 1", data=p26).fit()
ma = ols("duration ~ C(A, Sum)", data=p26).fit()
mb = ols("duration ~ C(B, Sum)", data=p26).fit()
madd = ols("duration ~ C(A, Sum) + C(B, Sum)", data=p26).fit()
rss = pd.Series({
    "mean_only": m0.ssr,
    "A_only": ma.ssr,
    "B_only": mb.ssr,
    "additive": madd.ssr,
    "interaction": ab.ssr,
})
rss.round(2)

# %% 4. 两种平均与精度加权，核算A主效应的Ⅲ型平方和
# 第一行的第一格只有两名产妇，第一行共有8人。比较按格等权和按人数的两种平均。
cell26 = p26.pivot_table(index="A", columns="B", values="duration", aggfunc="mean")
cell26.round(2)
row26 = cell26.mean(axis=1)
row26.round(4)
first_by_person = p26.loc[p26["A"] == 1, "duration"].mean()
first_by_person
# 每行三个独立格均数各占1/3。方差系数是三个1/n的和除以9，取倒数得到精度权重。
precision = 9 / (1 / pd.crosstab(p26["A"], p26["B"])).sum(axis=1)
precision
center = np.average(row26, weights=precision)
center
# 各行偏差的平方乘以精度权重再求和，与第3节中A行的III列核对。
ss_A_III = (precision * (row26 - center) ** 2).sum()
ss_A_III
