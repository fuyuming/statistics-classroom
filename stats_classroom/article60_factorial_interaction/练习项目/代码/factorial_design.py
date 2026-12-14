# 统计课堂60｜二因素方差分析，考虑和不考虑交互作用有什么不同？（Python）
# %% 1. 两道工序都做时断裂力最大，能否说明存在交互作用？

# 在 VS Code 交互窗口或 Spyder 中逐行查看对象。各节共用前面的结果。
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import stats

# 先把表1看成总体均数。A 是打磨，B 是涂层，力的单位是牛顿。
# 练习时把第二种情形的 90 改成 80，重新运行第1节。
joint_N = 90
demo = pd.DataFrame({"neither": [50, 50], "only_A": [60, 60],
                     "only_B": [60, 60], "both": [70, joint_N]})
demo
# 在同样的涂层条件下比较打磨与不打磨。两个增量的平均值与差值回答不同问题。
no_coat = demo["only_A"] - demo["neither"]
coat = demo["both"] - demo["only_B"]
effect_table = pd.DataFrame({"no_coat": no_coat, "coat": coat,
                             "main_A": (no_coat + coat) / 2,
                             "interaction": coat - no_coat})
effect_table

# %% 2. 例11-2中，27名产妇如何随机分组？
project = Path.cwd()
if not (project / "数据" / "plan.csv").is_file() and "__file__" in globals():
    project = Path(__file__).resolve().parents[1]
# 先读 R 的 design.ab 分配表。A、B 是水平编号，A_mg、B_ug 才是剂量。
# 找101号，再核对九种组合是否各有3名产妇。
plan = pd.read_csv(project / "数据" / "plan.csv")
plan_head = plan.head(6)
plan_head
plan_counts = pd.crosstab(plan["A_mg"], plan["B_ug"])
plan_counts
# 选做。用本语言重新抽签。A2B1 代表 A 的第2个水平与 B 的第1个水平。
# 每个标签先重复3次，再一起打乱。具体顺序可与 R 不同，组合数和重复数相同。
combination_labels = []
for a in [1, 2, 3]:
    for b in [1, 2, 3]:
        combination_labels.append(f"A{a}B{b}")
random_labels = np.repeat(combination_labels, 3)
rng = np.random.default_rng(60)
randomized_labels = rng.permutation(random_labels)
randomized_labels

# %% 3. 固定B怎样看A？对B取平均又怎样看？
# 换用教材的原始记录。每行记录一名产妇分娩时的镇痛时间，切勿按顺序与上面的分配表拼接。
analgesic = pd.read_csv(project / "数据" / "analgesic.csv")
# 变式。把0改成10，从第3节开头重跑到第6节。只改变正中间一格，不改原文件。
middle_add = 0
middle = (analgesic["A"] == 2.5) & (analgesic["B"] == 15)
analgesic.loc[middle, "duration"] += middle_add
analgesic["A"] = pd.Categorical(analgesic["A"], categories=[1.0, 2.5, 5.0])
analgesic["B"] = pd.Categorical(analgesic["B"], categories=[5, 15, 30])
analgesic_head = analgesic.head()
analgesic_head
# 按A分行、B分列。先核对各格样本量，再对每格3名产妇的镇痛时间取平均。unstack 把B从索引展开为列。
grouped = analgesic.groupby(["A", "B"], observed=True)["duration"]
counts = grouped.size().unstack("B")
counts
cell_mean = grouped.mean().unstack("B")
cell_mean
# 按行求平均，给同一行的三个B剂量相同权重。按列求平均则固定B。
A_mean = cell_mean.mean(axis=1)
B_mean = cell_mean.mean(axis=0)
grand_mean = analgesic["duration"].mean()
A_mean
B_mean
grand_mean
# 每列始终按 A=5 mg 减 A=1 mg 来算。留意中间一列的负号。
doses_diff = cell_mean.loc[5.0] - cell_mean.loc[1.0]
doses_diff
average_diff = doses_diff.mean()
average_diff

# %% 4. 加不加交互项，拟合均数和F值怎样变？
# 以下平方和与标准误公式用于本题等样本量、无缺失的平衡设计。每个A水平有3×3名产妇。
n_A, n_B = cell_mean.shape
n_per_cell = counts.iloc[0, 0]
n_per_A = n_B * n_per_cell
n_per_B = n_A * n_per_cell
ss_A = n_per_A * ((A_mean - grand_mean) ** 2).sum()
ss_B = n_per_B * ((B_mean - grand_mean) ** 2).sum()
# 没有交互时，格均数的拟合值为行均数加列均数减总均数。
# 实际格均数减去这个拟合值，得到交互偏差。对偏差平方求和后要乘每格重复数。
interaction_deviation = cell_mean.sub(A_mean, axis=0).sub(B_mean, axis=1) + grand_mean
ss_AB = n_per_cell * (interaction_deviation ** 2).to_numpy().sum()
# 误差平方和来自每名产妇的镇痛时间与所在组均数的差，九格的残差都要计入。
ss_error = 0.0
for row in analgesic.itertuples(index=False):
    cell_fitted = cell_mean.loc[row.A, row.B]
    residual = row.duration - cell_fitted
    ss_error = ss_error + residual ** 2
# 交互作用有 (3−1)×(3−1) 个自由度。每一格还给出 3−1 个误差自由度。
df_A = n_A - 1
df_B = n_B - 1
df_AB = df_A * df_B
df_error = n_A * n_B * (n_per_cell - 1)
ms_A = ss_A / df_A
ms_B = ss_B / df_B
ms_AB = ss_AB / df_AB
mse = ss_error / df_error
# 各项均方除以同一个误差均方。A:B 行的 F 约为5.073，P 是 F 分布右尾面积。
F_A = ms_A / mse
F_B = ms_B / mse
F_AB = ms_AB / mse
P_A = stats.f.sf(F_A, df_A, df_error)
P_B = stats.f.sf(F_B, df_B, df_error)
P_AB = stats.f.sf(F_AB, df_AB, df_error)
anova_table = pd.DataFrame({"SS": [ss_A, ss_B, ss_AB, ss_error],
                            "df": [df_A, df_B, df_AB, df_error],
                            "MS": [ms_A, ms_B, ms_AB, mse],
                            "F": [F_A, F_B, F_AB, np.nan],
                            "P": [P_A, P_B, P_AB, np.nan]},
                           index=["A", "B", "A:B", "误差"])
anova_table

# 去掉交互项后，交互平方和及其自由度归入残差。本题平衡，两个主效应的均方不变。
mse_add = (ss_error + ss_AB) / (df_error + df_AB)
F_comparison = pd.DataFrame(
    {"残差均方": [mse_add, mse], "F_A": [ms_A / mse_add, F_A],
     "F_B": [ms_B / mse_add, F_B], "F_AB": [np.nan, F_AB]},
    index=["加性模型", "含交互模型"])
# 第一行的 NaN 表示加性模型不检验交互项。
F_comparison
# 行均数加列均数会把总均数算两次，因此要减去一次。
additive_fitted = cell_mean.copy()
for dose in cell_mean.index:
    additive_fitted.loc[dose] = A_mean.loc[dose] + B_mean - grand_mean
additive_A_range = additive_fitted.loc[5.0] - additive_fitted.loc[1.0]
interaction_fitted = cell_mean.copy()
interaction_A_range = interaction_fitted.loc[5.0] - interaction_fitted.loc[1.0]
model_comparison = pd.DataFrame({"加性模型": additive_A_range,
                                 "含交互模型": interaction_A_range})
model_comparison

# 用原始读数、含交互项的四项分解和加性模型的三项分解，分别计算同一个总平方和。
# 本例中，加性模型的残差平方和包含交互作用平方和。这里用读数与加性预测值之差独立核对。
additive_residuals = []
for row in analgesic.itertuples(index=False):
    additive_fitted_value = additive_fitted.loc[row.A, row.B]
    additive_residuals.append(row.duration - additive_fitted_value)
ss_add_error = np.square(additive_residuals).sum()
ss_check = pd.DataFrame({
    "算法": ["原始值相对总均数", "含交互模型四项", "加性模型三项"],
    "SS": [(analgesic["duration"] - grand_mean).pow(2).sum(),
            ss_A + ss_B + ss_AB + ss_error,
            ss_A + ss_B + ss_add_error]})
ss_check

# %% 5. 每列比较三个A剂量与只比较高低剂量有何区别？
# 选读。固定一个B剂量，问该列的三个总体均数是否相等，分子自由度是2。
# 三个这样的检验作为一组，P值乘3，最大记为1。
simple_rows = []
for B_level in cell_mean.columns:
    means_at_B = cell_mean[B_level]
    ss_simple = n_per_cell * ((means_at_B - means_at_B.mean()) ** 2).sum()
    F_simple = (ss_simple / 2) / mse
    P_simple_raw = stats.f.sf(F_simple, 2, df_error)
    simple_rows.append([B_level, F_simple, P_simple_raw])
simple_effect_F = pd.DataFrame(simple_rows, columns=["B", "F", "P_raw"])
simple_effect_F["P_bonferroni"] = np.minimum(1, 3 * simple_effect_F["P_raw"])
simple_effect_F
# 回到正文。现在只比较 A 的高低两行。两个格均数各贡献 MSE / 3 的方差。
# 把这一组三次双侧比较一起做 Bonferroni 校正。
SE_doses_diff = np.sqrt(mse * (1 / n_per_cell + 1 / n_per_cell))
t_doses_diff = doses_diff / SE_doses_diff
P_doses_diff_raw = 2 * stats.t.sf(np.abs(t_doses_diff), df_error)
P_doses_diff_bonferroni = np.minimum(1, 3 * P_doses_diff_raw)
# 同时95%区间每项分到 0.05 / 3，两端再平分。查看 B=30 时区间是否含零。
critical_three = stats.t.ppf(1 - 0.05 / (2 * 3), df_error)
margin_doses_diff = critical_three * SE_doses_diff
simple_effects = pd.DataFrame({"difference": doses_diff, "SE": SE_doses_diff,
                               "df": df_error, "t": t_doses_diff,
                               "P_raw": P_doses_diff_raw,
                               "P_bonferroni": P_doses_diff_bonferroni,
                               "sim95_lower": doses_diff - margin_doses_diff,
                               "sim95_upper": doses_diff + margin_doses_diff})
simple_effects

# %% 6. 两个B水平的高低差之差是多少？
# B=30 的高低差减 B=5 的高低差。四个均数来自不同的产妇，方差相加。
endpoint_difference_of_differences = doses_diff.loc[30] - doses_diff.loc[5]
SE_endpoint_difference = np.sqrt(4 * mse / n_per_cell)
t_endpoint_difference = endpoint_difference_of_differences / SE_endpoint_difference
P_endpoint_difference = 2 * stats.t.sf(abs(t_endpoint_difference), df_error)
# 假定事先只指定这一项对比。单项95%区间每侧留0.025，与第5节的同时区间不同。
t_critical = stats.t.ppf(0.975, df_error)
margin_endpoint_difference = t_critical * SE_endpoint_difference
endpoint_difference_result = pd.Series({
    "difference_of_differences": endpoint_difference_of_differences,
    "SE": SE_endpoint_difference, "df": df_error,
    "t": t_endpoint_difference, "P_two_sided": P_endpoint_difference,
    "CI95_lower": endpoint_difference_of_differences - margin_endpoint_difference,
    "CI95_upper": endpoint_difference_of_differences + margin_endpoint_difference})
endpoint_difference_result

# %% 7. 对照图1（选做）
# 弹出窗口后可在图上找三个高低差。若只练计算，把 True 改成 False。
show_figures = True
if show_figures:
    import sys
    sys.path.insert(0, str(project / "代码"))
    from plot_factorial import draw_all
    draw_all(cell_mean)
