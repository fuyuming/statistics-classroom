# 统计课堂76　用协方差分析比较相同体重下的平均收缩压（UTF-8）
# Rosner 第8版表11.8与例11.43。16名婴儿各一行，体重在测压时称量。
# Spyder工作目录设为本文件夹。依赖见 requirements.txt，从第一个单元依次运行。
# 结果在变量浏览器或控制台。选中单独一行的对象名按F9看中间结果。图在Plots或图窗。

# %% 问题1　表1里两个人的差，和表2里两组的差一样吗？
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

data = pd.read_csv("infant_bp.csv")
data
# age 为测压日龄，weight 为测压时体重（oz），sbp 为收缩压（mmHg）。
# 先用编号找人。两个读数都是120 oz处的观测，方向是4日龄减2日龄。
by_id = data.set_index("id")
bp2 = by_id.loc[2, "sbp"]
bp11 = by_id.loc[11, "sbp"]
individual_difference = bp2 - bp11
individual_difference
# 按实际日龄分成四组，保留日龄作为行标签。w 为0代表体重120 oz。
data["g"] = data["age"].astype("category")
data["w"] = data["weight"] - 120
groups = data.groupby("age", observed=True)
group_summary = groups.agg(n=("sbp", "size"), low=("weight", "min"),
                           high=("weight", "max"), mean_x=("weight", "mean"),
                           mean_y=("sbp", "mean"))
group_summary
# loc[4]指日龄为4的组。先看两组平均体重差多少，再看收缩压均值差。
weight_gap = group_summary.loc[4, "mean_x"] - group_summary.loc[2, "mean_x"]
raw_difference = group_summary.loc[4, "mean_y"] - group_summary.loc[2, "mean_y"]
weight_gap
raw_difference

# %% 问题2　怎样利用四组资料估计共同斜率？
# transform 把本组均值放回原来的每一行，保留16个人的行序。
weights = groups["weight"]
pressures = groups["sbp"]
mean_x = weights.transform("mean")
mean_y = pressures.transform("mean")
u = data["weight"] - mean_x
v = data["sbp"] - mean_y
uv = u * v
uu = u ** 2
within_table = pd.DataFrame({"id": data["id"], "age": data["age"],
                             "u": u, "v": v, "uv": uv, "uu": uu})
# 看2号的uv与uu，分别是8.75和6.25；再看按日龄合计的表3。
within_table
grouped_terms = within_table.groupby("age")
two_columns = grouped_terms[["uv", "uu"]]
by_group = two_columns.sum()
by_group
numerator = uv.sum()
denominator = uu.sum()
common_slope = numerator / denominator
numerator
denominator
common_slope
# 从各组均数点移到120 oz。move的单位为oz，change为mmHg。
move = 120 - group_summary["mean_x"]
change = common_slope * move
adjusted = group_summary["mean_y"] + change
adjustment = pd.DataFrame({"move": move, "change": change, "adjusted": adjusted})
adjustment
adjusted_difference = adjusted.loc[4] - adjusted.loc[2]
adjusted_difference

# %% 问题3　回归方程中的哪个系数就是调整后的组间差？
# 公式中的C(g)指定组别为分类变量。截距对应2日龄、120 oz，w是共同斜率。
model = smf.ols("sbp ~ C(g) + w", data=data)
fit = model.fit()
fit_summary = fit.summary()
fit_summary
# 先读完整系数表。C(g)[T.4]这一行对应图2的g4，默认区间为95%。
ci = fit.conf_int()
ci
g4_ci = ci.loc["C(g)[T.4]"]
g4_ci
ages = [2, 3, 4, 5]
at120 = pd.DataFrame({"g": ages, "w": 0}, index=ages)
model_means = fit.predict(at120)
model_means
# 图1只画两组。这里画全四组，点和线按日龄同色，每条线只覆盖本组体重范围。
colors = {2: "#007774", 3: "#4169a6", 4: "#b04a17", 5: "#7f4891"}
fig, axis = plt.subplots(figsize=(6.4, 4.6))
for day in ages:
    part = data.loc[data["age"] == day]
    axis.scatter(part["weight"], part["sbp"], color=colors[day], label=day)
    low = group_summary.loc[day, "low"]
    high = group_summary.loc[day, "high"]
    endpoints = np.array([low, high])
    line_y = model_means.loc[day] + common_slope * (endpoints - 120)
    axis.plot(endpoints, line_y, color=colors[day])
axis.axvline(120, linestyle="--", color="gray")
axis.set(xlabel="Weight at measurement (oz)", ylabel="SBP (mmHg)")
axis.legend(title="Day", loc="lower right", ncol=2)
fig.tight_layout()
plt.show()

# %% 问题4　图3和图4为什么给出不同的P值？
# 星号同时加入组别、体重和交互项，允许各组斜率不同。
# anova_lm 比较两个嵌套模型。读标签1这一行的 F 和 Pr(>F)。
separate_model = smf.ols("sbp ~ C(g) * w", data=data)
separate = separate_model.fit()
interaction_test = anova_lm(fit, separate)
interaction_test
# 交互检验的P约0.188，不能证明四组斜率相同。5日龄只有两人。
# 换成从一条线到四条平行线，检验四组均值是否相等。具体的4减2仍读问题3。
size_model = smf.ols("sbp ~ w", data=data)
size = size_model.fit()
overall_test = anova_lm(size, fit)
overall_test

# %% 问题5　把比较体重移到125 oz，哪些差值会变？
# 先按原样运行，再只把下一行的125改成122，重跑本节。
reference_points = np.array([120, 125])
n_points = len(reference_points)
parallel_gap = np.empty(n_points)
separate_gap = np.empty(n_points)
pair_days = [2, 4]
for i, reference in enumerate(reference_points):
    # 两行在同一体重下比较。iloc 从0计数，位置1减位置0就是4日龄减2日龄。
    new_w = reference - 120
    pair = pd.DataFrame({"g": pair_days, "w": new_w})
    parallel_y = fit.predict(pair)
    separate_y = separate.predict(pair)
    parallel_gap[i] = parallel_y.iloc[1] - parallel_y.iloc[0]
    separate_gap[i] = separate_y.iloc[1] - separate_y.iloc[0]
comparison = pd.DataFrame({"reference_points": reference_points,
                           "parallel_gap": parallel_gap, "separate_gap": separate_gap})
# 两个差值列的单位均为 mmHg。同一列上下比较，哪一列随体重而变？
comparison
