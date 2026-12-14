# %% 1. 统计课堂61　Ⅰ型、Ⅱ型与Ⅲ型平方和
# 六节共用对象；先按顺序运行，再按需单独查看命名对象。输入是项目内 CSV。
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.formula.api import ols

project_root = Path.cwd()
if not (project_root / "数据/youden.csv").exists() and "__file__" in globals():
    project_root = Path(__file__).resolve().parents[1]

# 1. 组分资料、字段和列联表
# line 是瘤系，dose 是分类剂量，component 是组分；不把三者当连续数值。
youden = pd.read_csv(project_root / "数据" / "youden.csv")
for factor_name in ["line", "dose", "component"]:
    youden[factor_name] = youden[factor_name].astype("category")
sample_rows = youden.head()
sample_rows
line_component_table = pd.crosstab(youden["line"], youden["component"])
line_component_table
# 同样查看剂量与组分，每一格都是1。对照上一张带0的表。
dose_component_table = pd.crosstab(youden["dose"], youden["component"])
dose_component_table

# %% 2. 先后顺序改变时，I 型顺序平方和怎样变
# C() 表示按类别比较。typ=1 按公式顺序记录每一步减少的残差平方和。
# 在 C(component) 行看 sum_sq、F 和 PR(>F)，再核对两个 Residual 行是否相同。
component_first_fit = ols("response ~ C(component) + C(line) + C(dose)", data=youden).fit()
component_last_fit = ols("response ~ C(line) + C(dose) + C(component)", data=youden).fit()
component_first_anova = sm.stats.anova_lm(component_first_fit, typ=1)
component_last_anova = sm.stats.anova_lm(component_last_fit, typ=1)
component_first_anova.loc[["C(component)", "C(line)", "C(dose)", "Residual"]]
component_last_anova.loc[["C(line)", "C(dose)", "C(component)", "Residual"]]
# 拟合值相同，说明改变的是“分配平方和的顺序”，不是完整模型本身。
fitted_comparison = pd.DataFrame({"组分先入": component_first_fit.fittedvalues,
                                   "组分后入": component_last_fit.fittedvalues})
fitted_comparison

# %% 3. 两种 RSS 差和四个可追踪的平方和
# 背景模型先扣除瘤系、剂量；完整模型再加入组分。RSS 差就是组分额外 SS。
background_fit = ols("response ~ C(line) + C(dose)", data=youden).fit()
# .ssr 是残差平方和。式子右边只有1时，预测值是所有读数的总均数。
mean_fit = ols("response ~ 1", data=youden).fit()
comp_fit = ols("response ~ C(component)", data=youden).fit()
predictions = pd.DataFrame({"y": youden["response"], "bg": background_fit.fittedvalues,
                            "full": component_last_fit.fittedvalues})
predictions.round(3)
# 两行分别对应组分最先和最后加入。先保留原数作差，再决定显示位数。
rss_steps = pd.DataFrame({"before": [mean_fit.ssr, background_fit.ssr],
                          "after": [comp_fit.ssr, component_last_fit.ssr]},
                         index=["first", "last"])
rss_steps["reduction"] = rss_steps["before"] - rss_steps["after"]
rss_steps.round(2)
# 嵌套模型只相差组分一项。第二行 ss_diff 与上面 last 行的 reduction 对应。
background_full_comparison = sm.stats.anova_lm(background_fit, component_last_fit)
background_full_comparison

# %% 4. 声音资料：行内平均秩、顺序平方和和总分解
# 每名受试者的四个读数只在本人内部编秩；平均秩不是原始反应率。
sound = pd.read_csv(project_root / "数据" / "sound.csv")
sound_values = sound[["A", "B", "C", "D"]]
# axis=1 在每一行内部排序，average 让两个并列的8.6都取得3.5。
sound_ranks = sound_values.rank(axis=1, method="average")
sound_row_mean_rank = sound_ranks.mean(axis=1)
sound_ranks
sound_row_mean_rank
rank_sums = sound_ranks.sum(axis=0)
rank_sums
# melt 把四列叠为一列，subject 保留每个秩对应的受试者。
rank_long = sound_ranks.assign(subject=sound["subject"]).melt(
    id_vars="subject", var_name="condition", value_name="rank_value")
sound_condition_first_fit = ols("rank_value ~ C(condition) + C(subject)", data=rank_long).fit()
sound_condition_last_fit = ols("rank_value ~ C(subject) + C(condition)", data=rank_long).fit()
sound_condition_first_anova = sm.stats.anova_lm(sound_condition_first_fit, typ=1)
sound_condition_last_anova = sm.stats.anova_lm(sound_condition_last_fit, typ=1)
# 只对照秩平方和。这里直接用线性模型的 F 不能替代 Friedman 检验。
sound_order = pd.Series({"first": sound_condition_first_anova.loc["C(condition)", "sum_sq"],
                         "last": sound_condition_last_anova.loc["C(condition)", "sum_sq"]})
sound_order.round(4)
grand_rank = sound_ranks.to_numpy().mean()
rank_total_ss = ((sound_ranks.to_numpy() - grand_rank) ** 2).sum()
rank_condition_ss = ((rank_sums - rank_sums.mean()) ** 2).sum() / len(sound)
rank_subject_ss = sound_ranks.shape[1] * ((sound_row_mean_rank - grand_rank) ** 2).sum()
rank_error_ss = rank_total_ss - rank_condition_ss - rank_subject_ss
rank_decomposition = pd.Series({"总平方和": rank_total_ss,
                                 "声音平方和": rank_condition_ss,
                                 "受试者平方和": rank_subject_ss,
                                 "误差平方和": rank_error_ss,
                                 "误差自由度": (len(sound) - 1) * (sound_ranks.shape[1] - 1)})
rank_decomposition

# %% 5. Ⅱ型、Ⅲ型调整：只在本例无交互加性模型中对照
# statsmodels 的 typ=2/3 都按项调整；这里不把 F 解释成 Friedman Q。
youden_type2 = sm.stats.anova_lm(component_last_fit, typ=2)
youden_type3 = sm.stats.anova_lm(component_last_fit, typ=3)
sound_type2 = sm.stats.anova_lm(sound_condition_last_fit, typ=2)
sound_type3 = sm.stats.anova_lm(sound_condition_last_fit, typ=3)
# 按因素名提取，排除截距。观察哪一种顺序给出同样的组分平方和。
terms = ["C(component)", "C(line)", "C(dose)"]
adjusted = pd.DataFrame({"II": youden_type2.loc[terms, "sum_sq"],
                         "III": youden_type3.loc[terms, "sum_sq"]})
adjusted.round(2)
# 每项都调整另外两项后，把三项与残差相加，比较这个和与总平方和。
sum_check = pd.Series({"total": mean_fit.ssr, "sequential": component_first_anova["sum_sq"].sum(),
                       "adjusted": adjusted["II"].sum() + component_last_fit.ssr})
sum_check.round(2)
sound_check = pd.Series({"first": sound_order["first"], "last": sound_order["last"],
                         "II": sound_type2.loc["C(condition)", "sum_sq"],
                         "III": sound_type3.loc["C(condition)", "sum_sq"]})
sound_check.round(4)

# %% 6. 表6中的件数和均数，怎样算出表7的三类平方和？
# 每行两个均数依次表示未打磨和打磨。每行两格件数相同，各件独立且方差相同。
# 这里的 n1、n2 是两行每格的件数，不是两列的总件数。
uncoated_means = np.array([10.0, 14.0])
coated_means = np.array([20.0, 16.0])
layer_sample_sizes = np.array([2.0, 6.0])
layer_differences = np.array([uncoated_means[1] - uncoated_means[0],
                              coated_means[1] - coated_means[0]])
# 在这个布局下，Ⅱ型可按每格件数加权。Ⅲ型在含交互且两个因素均和为零编码时等权。
weighted_type2_difference = float(np.average(layer_differences, weights=layer_sample_sizes))
equal_type3_difference = float(np.mean(layer_differences))
layer_differences
weighted_type2_difference
equal_type3_difference

# 只用均数和件数计算平方和，不模拟原始数据，也不计算 P 值。
n1, n2 = layer_sample_sizes
cell_means = np.vstack([uncoated_means, coated_means])
row_means = cell_means.mean(axis=1)
row_difference = row_means[1] - row_means[0]
interaction_difference = layer_differences[1] - layer_differences[0]

# A代表打磨，B代表涂层。两列里涂层比例相同，两个主效应正交，所以Ⅰ型交换次序结果不变。
# 每个对比只有1个自由度。对比值平方除以方差系数，得到该项的平方和。
# 每列有 n1+n2 件。两列均数相减时，方差系数为 1/(n1+n2) 加 1/(n1+n2)。
ss_a_i_first = weighted_type2_difference ** 2 / (2 / (n1 + n2))
ss_a_ii = ss_a_i_first
# 每行打磨差的方差系数为 2/n。两行等权时，每个系数乘 (1/2) 的平方，再相加。
ss_a_iii = equal_type3_difference ** 2 / ((2 / n1 + 2 / n2) / 4)
# 涂层比较两行均数，件数分别为 2*n1 和 2*n2。两行里打磨件均占一半。
ss_b_i_first = row_difference ** 2 / (1 / (2 * n1) + 1 / (2 * n2))
ss_b_ii = ss_b_i_first
ss_b_iii = ss_b_i_first
# 交互作用比较两行的打磨差。两行独立，所以方差系数相加。
ss_ab = interaction_difference ** 2 / (2 / n1 + 2 / n2)
ss_table = pd.DataFrame(
    {"I先A": [ss_a_i_first, ss_b_i_first, ss_ab],
     "I先B": [ss_a_i_first, ss_b_i_first, ss_ab],
     "II": [ss_a_ii, ss_b_ii, ss_ab],
     "III": [ss_a_iii, ss_b_iii, ss_ab]},
    index=["打磨A", "涂层B", "交互作用AB"])
ss_table.round(2)

# 交换 layer_sample_sizes 的2和6，重跑本节。哪个平均差会变？

# %% 7. 可选。图1中分界线为什么会移动？
# 只练计算时改为 False。绘图函数从原始读数重新拟合两个模型，条带长度按平方和换算。
show_figure = True
if show_figure:
    import runpy
    import matplotlib.pyplot as plt
    helpers = runpy.run_path(str(project_root / "代码" / "plot_ss.py"))
    ss_figure = helpers["figure"](youden)
    plt.show()
