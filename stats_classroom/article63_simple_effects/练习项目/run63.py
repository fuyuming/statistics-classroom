# 统计课堂 63 · 交互作用显著以后，怎样做简单效应分析？（UTF-8）
# 分娩镇痛试验。先分析固定 B 后的9人，再看其余18人怎样参与估计误差。
# 数据出自颜艳、王彤主编《医学统计学》第5版例11-2、表11-7。
# 需要 Python 3、NumPy、pandas、SciPy 和 statsmodels，安装方法见 README。
# 在 Spyder 把工作目录设为本文件夹，从1.1开始逐单元运行，看每个单元最后的对象。
# F5 运行整份后，在变量浏览器查看同名对象。默认不写文件，原始 CSV 不变。

# %% 1.1 表1的一个格子在 CSV 里占几行？
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

# 在当前文件夹读入数据。CSV 首行是列名，head 默认取前5行。
# 每行1人。A、B 为两种药的剂量（mg 和 μg），duration 是镇痛时间（分钟）。
data_raw = pd.read_csv("analgesic.csv")
# 检验水准为0.05，置信水平为95%。最后一节用它判断调整后的 P 值。
alpha = 0.05
preview = data_raw.head()
# 对照表1左上格，前3行的镇痛时间是105、80、65分钟。
preview

# %% 1.2 怎样确认9种剂量组合各有3人？
# 首次保留0。练习时改为30，从1.1开始重新运行。copy 保留一份未改动的原表。
middle_add = 0
data = data_raw.copy()
# & 要求两个条件同时满足。loc 的逗号前选行，逗号后指定要修改的列。
target = (data["A"] == 2.5) & (data["B"] == 30)
old_times = data.loc[target, "duration"]
data.loc[target, "duration"] = old_times + middle_add

# isna 标出缺失位置。to_numpy 把标记放进数组，any 检查是否有一处缺失。
missing = data.isna()
missing_flags = missing.to_numpy()
if missing_flags.any():
    raise ValueError("请先核对表格中的缺失值")

# groupby 把 A 和 B 都相同的人分在一起。size 数每格有几人。
cells = data.groupby(["A", "B"])
cell_counts = cells.size()
# eq(3) 按格判断人数是否为3。all 要求每格都满足，后面才能使用等样本量公式。
three_each = cell_counts.eq(3)
n_groups = len(cell_counts)
balanced = three_each.all()
if n_groups != 9 or not balanced:
    raise ValueError("请核对9个剂量组合及每格3人")
# unstack 把 B 的三个剂量移到列上，A 的三个剂量留在行上，和表1方向一致。
counts = cell_counts.unstack("B")
counts

# %% 1.3 表1最右列三个均数各是多少？
# 对每格3人的 duration 求均数。loc 依照剂量标签取值，例如 [1, 30] 是第一行最后一列。
time_per_cell = cells["duration"]
mean_by_cell = time_per_cell.mean()
cell_means = mean_by_cell.unstack("B")
n_cell = counts.loc[1, 30]
# 原表中 B＝30 μg 这一列从上到下是85、135、176.67分钟。
cell_means

# %% 2.1 固定 B＝30 μg 后，哪些人参加比较？
# == 逐行判断 B 是否为30。保留这9行，逐组对照表1的最后一列。
at_30 = data["B"] == 30
b30 = data.loc[at_30]
b30

# %% 2.2 只用这9人做单因素方差分析，怎样读 F 和 P？
# statsmodels 的 ols 指定模型，fit 拟合。~ 左侧是镇痛时间，右侧只有分组因素 A。
# C(A) 把三个剂量当作三个组别，每组估计一个均数。
model9 = ols("duration ~ C(A)", data=b30)
b30_model = model9.fit()
# anova_lm 给方差分析表。typ=2 指Ⅱ型平方和，这里只有一个分组因素。
b30_anova = anova_lm(b30_model, typ=2)
# sum_sq 是平方和，df 是自由度。逐行相除，补一列 mean_sq 供手算 F。
b30_anova["mean_sq"] = b30_anova["sum_sq"] / b30_anova["df"]
# loc 用行、列标签取一个数。C(A) 是组间，Residual 是组内，df 分别是3−1和9−3。
df_a = b30_anova.loc["C(A)", "df"]
ms_a = b30_anova.loc["C(A)", "mean_sq"]
b30_error_df = b30_anova.loc["Residual", "df"]
one_contrast_mse = b30_anova.loc["Residual", "mean_sq"]
b30_F = b30_anova.loc["C(A)", "F"]
b30_p = b30_anova.loc["C(A)", "PR(>F)"]
# 原表中 6319.44 ÷ 186.11 约为33.955，PR(>F) 约为0.000535。
# 组内均方用作分母。Residual 行的 F、P 留空，在 pandas 中显示为 NaN。
b30_anova

# %% 2.3 表里组内平方和1116.67是怎样加出来的？
# transform("mean") 把本组均数填回每个人的那一行。先算离差，再逐个平方。
nine_by_a = b30.groupby("A")
times9 = nine_by_a["duration"]
own_mean = times9.transform("mean")
within_diff = b30["duration"] - own_mean
within_sq = within_diff ** 2
ss_within = within_sq.sum()
# 每人一行。前三人的离差依次为−10、10、0，squared 列前3项之和为200。
steps9 = pd.DataFrame({
    "A": b30["A"],
    "time": b30["duration"],
    "group_mean": own_mean,
    "residual": within_diff,
    "squared": within_sq
})
# 看全部9行，ss_within 应等于上表 Residual 行的 sum_sq。
steps9

# %% 2.4 如果只预先比较这层的5 mg组和1 mg组，平均相差多少分钟？
# 先取 B＝30 这一列中的高、低剂量组均数，方向与正文第四节一致。
high9 = cell_means.loc[5, 30]
low9 = cell_means.loc[1, 30]
one_contrast_estimate = high9 - low9
# 每组均数的方差估计为本层误差均方除以3。两组独立，求差时方差相加。
var_mean9 = one_contrast_mse / n_cell
one_contrast_se = np.sqrt(var_mean9 + var_mean9)
one_contrast_t = one_contrast_estimate / one_contrast_se
# SciPy 的 sf 求右尾概率。用 t 的绝对值算一侧，乘2得到双侧 P。
abs_t9 = abs(one_contrast_t)
right9 = stats.t.sf(abs_t9, b30_error_df)
one_contrast_p = 2 * right9
# ppf 按左侧累计概率查临界值。双侧95%区间两端各留0.025，所以查0.975。
critical9 = stats.t.ppf(1 - alpha / 2, b30_error_df)
half9 = critical9 * one_contrast_se
lower9 = one_contrast_estimate - half9
upper9 = one_contrast_estimate + half9
# Series 给每个数标上名字。estimate 是差值，SE 是标准误，lower 和 upper 是区间两端。
one_contrast = pd.Series({
    "estimate": one_contrast_estimate,
    "SE": one_contrast_se,
    "df": b30_error_df,
    "t": one_contrast_t,
    "p": one_contrast_p,
    "lower": lower9,
    "upper": upper9
})
# 原表差约91.67分钟，普通95%区间为64.41至118.92分钟。
one_contrast

# %% 3.1 取回全部27人，交互项和共同误差分别在哪一行？
# * 同时加入 A、B 及其交互项。这个模型为9个剂量组合各估计一个均数。
model27 = ols("duration ~ C(A) * C(B)", data=data)
full_model = model27.fit()
anova_full = anova_lm(full_model, typ=2)
anova_full["mean_sq"] = anova_full["sum_sq"] / anova_full["df"]
# C(A):C(B) 检验 A 的作用是否随 B 改变。原表 F(4,18) 约5.073，P 约0.00647。
interaction_row = anova_full.loc["C(A):C(B)"]
interaction_F = interaction_row["F"]
interaction_p = interaction_row["PR(>F)"]
# 9格的误差方差相同时，用全部格子的组内变异估计共同方差。自由度为27−9。
mse_full = anova_full.loc["Residual", "mean_sq"]
df_error = anova_full.loc["Residual", "df"]
anova_full

# %% 3.2 怎样逐格算出表2的组内平方和？
# resid 是每个人的时间减去所在格的拟合均数。** 2 对每个离差分别平方。
errors = full_model.resid
squared_errors = errors ** 2
# 仍按两种剂量分组。这次对每一格的离差平方求和，再排成和表1相同的方向。
errors_by_cell = squared_errors.groupby([data["A"], data["B"]])
ss_by_cell = errors_by_cell.sum()
cell_ss = ss_by_cell.unstack("B")
# sum 默认逐列相加。查看 ss_by_b 的最右一项，应与单因素模型的组内平方和1116.67一致。
ss_by_b = cell_ss.sum()
cell_ss

# %% 3.3 同样的三个均数，为什么算出两个 F 值？
# n 是用于估计误差的人数。两行比较相同的三个均数，所以分子均方和分子自由度相同。
n9 = len(b30)
n27 = len(data)
two_denominators = pd.DataFrame({
    "n": [n9, n27],
    "MS_A": ms_a,
    "MS_E": [one_contrast_mse, mse_full],
    "df1": df_a,
    "df2": [b30_error_df, df_error]
})
# 每一行各用自己的误差均方和分母自由度。f.sf 按 F、分子自由度、分母自由度求右尾。
two_denominators["F"] = ms_a / two_denominators["MS_E"]
f_compare = two_denominators["F"]
df_compare = two_denominators["df2"]
two_denominators["p_raw"] = stats.f.sf(f_compare, df_a, df_compare)
# 原表 MS_A 都为6319.44，MS_E 分别为186.11和387.96，F 依次为33.955和16.289。
two_denominators

# %% 4 在每个 B 剂量下检验 A 的三个均数，结果怎样？
# sort=True 按5、15、30的顺序逐列计算。b_value 是本次 B 剂量，subset 是这一列的9人。
by_b = data.groupby("B", sort=True)
simple_rows = []
for b_value, subset in by_b:
    # 每层再分成三个 A 组。比较各组均数和本层9人的均数。
    # 组间平方和为三个离差的平方和乘以每组人数3，除以组间自由度2得到均方。
    by_a = subset.groupby("A")
    group_times = by_a["duration"]
    means = group_times.mean()
    layer_times = subset["duration"]
    b_mean = layer_times.mean()
    distances = means - b_mean
    squares = distances ** 2
    ss_a = n_cell * squares.sum()
    ms_group = ss_a / df_a
    # 各层各算分子，共用27人的误差均方及18个误差自由度。
    F_value = ms_group / mse_full
    p_value = stats.f.sf(F_value, df_a, df_error)
    # 每轮把本层的结果添在列表末尾，循环结束后合成三行。
    row = {"B": b_value, "SS_A": ss_a, "df": df_a, "F": F_value, "p_raw": p_value}
    simple_rows.append(row)

simple_results = pd.DataFrame(simple_rows)
# Bonferroni 法把原始 P 乘以这组检验的次数，clip 将超过1的值限制为1。
number = len(simple_results)
multiplied = simple_results["p_raw"] * number
simple_results["p_bonferroni"] = multiplied.clip(upper=1)
# B＝30 μg 时 F 约16.289，原始 P 约0.0000916，调整后的 P 约0.000275。
simple_results

# %% 5.1 在每个 B 剂量下，5 mg组比1 mg组平均多了多久？
# 三个差都用正文式（4）的第二行。共同误差均方除以每组人数，得到单个均数的方差估计。
var_mean = mse_full / n_cell
se_contrast = np.sqrt(var_mean + var_mean)
# 每个 B 剂量下做一次高减低。三次比较均分0.05，双侧区间两端再平分。
n_comparisons = len(by_b)
tail_area = alpha / (2 * n_comparisons)
t_critical_bonf = stats.t.ppf(1 - tail_area, df_error)
half_width = t_critical_bonf * se_contrast
# 原表标准误约16.08分钟，临界值约2.639，区间半宽约42.44分钟。
contrast_rows = []
for b_value, subset in by_b:
    # loc 的5和1指剂量标签，均数相减的方向是5 mg组减1 mg组。
    by_a = subset.groupby("A")
    group_times = by_a["duration"]
    means = group_times.mean()
    estimate = means.loc[5] - means.loc[1]
    t_value = estimate / se_contrast
    abs_t = abs(t_value)
    right_tail = stats.t.sf(abs_t, df_error)
    p_value = 2 * right_tail
    # 调整的是三个高减低对比的 P。min 把最大值限制在1。
    adjusted_p = min(p_value * n_comparisons, 1.0)
    lower = estimate - half_width
    upper = estimate + half_width
    row = {
        "B": b_value,
        "estimate_A5_minus_A1": estimate,
        "SE": se_contrast,
        "t": t_value,
        "p_raw": p_value,
        "p_bonferroni": adjusted_p,
        "CI95_simultaneous_low": lower,
        "CI95_simultaneous_high": upper
    }
    contrast_rows.append(row)

# 保留完整结果 contrasts。先选出检验用的列，短表便于在控制台逐行读。
contrasts = pd.DataFrame(contrast_rows)
test_columns = ["B", "SE", "t", "p_raw", "p_bonferroni"]
contrast_tests = contrasts[test_columns]
# 先看原表最后一行，t 约5.70，p_raw 约0.00002096，p_bonferroni 约0.0000629。
contrast_tests

# %% 5.2 怎样对应正文表3，判断哪一层的差异有统计学意义？
# 给区间两端和调整后的 P 起短列名，避免窗口把中间几列省略。
table3 = pd.DataFrame()
table3["B"] = contrasts["B"]
table3["estimate"] = contrasts["estimate_A5_minus_A1"]
table3["lower"] = contrasts["CI95_simultaneous_low"]
table3["upper"] = contrasts["CI95_simultaneous_high"]
table3["p_adj"] = contrasts["p_bonferroni"]
# True 表示调整后 P 小于检验水准0.05。原表只有 B＝30 μg 这一行满足。
table3["reject"] = table3["p_adj"] < alpha
# 该行差约91.67分钟，同时区间为49.22至134.11分钟。
# 将1.2的 middle_add 改为30后，从头重跑。对照 two_denominators 的 F 和 table3 的差值。
table3
