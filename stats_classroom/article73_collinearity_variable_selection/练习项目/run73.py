# 统计课堂73　体重的 VIF 最高，为什么最后留下了它？——共线性与解释变量的选择（Python）
# 数据来自 NHANES 2017—2018 成人教学子样本（adult_bp.csv，UTF-8）。age 岁、weight kg、bmi kg/m²、height cm、sbp mmHg。
# 使用 Python 3 和 pandas、numpy、matplotlib、statsmodels。结果直接在 Spyder/IPython 查看。工作目录设为练习项目。
# 统一使用五列均完整的成人记录。按 # %% 逐节运行。对象名保留每一步的中间结果。

# %% 问题1　先固定分析样本，1000人中五列完整的有多少人？
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor

# 每行是一名受检者。先把至少缺一项的行标出来，后面始终用同一批人。
adult_raw = pd.read_csv("adult_bp.csv")
adult_head = adult_raw.head(6)
adult_head
adult_columns = adult_raw.columns
adult_units = pd.Series({
    "age": "岁",
    "weight": "kg",
    "bmi": "kg/m²",
    "height": "cm",
    "sbp": "mmHg"
})
adult_five = adult_raw[["age", "weight", "bmi", "height", "sbp"]]
adult_present = adult_five.notna()
# axis=1 表示沿同一行检查，五个值都存在才保留该人。
adult_ok = adult_present.all(axis=1)
adult_selected = adult_five.loc[adult_ok]
adult = adult_selected.copy()
n_raw = len(adult_raw)
n_adult = len(adult)
adult_check = pd.Series({"n_raw": n_raw, "n_complete": n_adult})
adult_check
adult_columns
adult_units

# %% 问题2　四个解释变量同时进入模型，哪些斜率的 VIF 较大？
full_model = smf.ols("sbp ~ age + weight + bmi + height", data=adult)
full_fit = full_model.fit()
full_summary = full_fit.summary2()
# 先查看完整 summary2。tables[1] 才是其中的系数表，不是原始数据的第2列。
full_summary
full_tables = full_summary.tables
full_cf = full_tables[1]
full_ci = full_fit.conf_int()
full_cf
full_ci

# exog 存放回归用的各列，exog_names 给列名。第0列是截距，从第1列起依次算各项 VIF。
# variance_inflation_factor 接受整张表和待查列的位置。shape[1] 是总列数。
full_x = full_fit.model.exog
full_names = full_fit.model.exog_names
full_vif_values = []
full_vif_names = []
for column_index in range(1, full_x.shape[1]):
    variable_name = full_names[column_index]
    vif_value = variance_inflation_factor(full_x, column_index)
    full_vif_names.append(variable_name)
    full_vif_values.append(vif_value)
full_vif = pd.DataFrame({"variable": full_vif_names, "VIF": full_vif_values})
full_vif

fig_vif, ax_vif = plt.subplots()
term_count = len(full_vif)
vif_positions = np.arange(term_count)
vif_values_series = full_vif["VIF"]
vif_plot_values = vif_values_series.to_numpy()
vif_labels_series = full_vif["variable"]
vif_plot_labels = vif_labels_series.tolist()
ax_vif.scatter(vif_positions, vif_plot_values)
ax_vif.set_xticks(vif_positions, vif_plot_labels)
ax_vif.set_yscale("log")
ax_vif.axhline(5, color="orange", linestyle="--")
ax_vif.axhline(10, color="red", linestyle="--")
ax_vif.set_ylabel("VIF (log scale)")
ax_vif.set_title("Collinearity")
fig_vif.tight_layout()
plt.show()

# %% 问题3　体重的 VIF 如何由辅助回归的 R² 推出？
# 此处先解释体重，再把体重未被解释的比例取倒数。
weight_aux_model = smf.ols("weight ~ age + bmi + height", data=adult)
weight_aux_fit = weight_aux_model.fit()
weight_values = adult["weight"]
weight_mean = weight_values.mean()
weight_dev = weight_values - weight_mean
weight_dev_sq = weight_dev ** 2
weight_tss = weight_dev_sq.sum()
weight_resid = weight_aux_fit.resid
weight_resid_sq = weight_resid ** 2
weight_rss = weight_resid_sq.sum()
weight_r2 = 1 - weight_rss / weight_tss
tolerance = 1 - weight_r2
weight_vif = 1 / tolerance
se_factor = np.sqrt(weight_vif)
weight_aux_result = pd.Series({
    "weight_tss": weight_tss,
    "weight_rss": weight_rss,
    "weight_r2": weight_r2,
    "tolerance": tolerance,
    "weight_vif": weight_vif,
    "se_factor": se_factor
})
weight_aux_result

# %% 问题4　从图1出发，只去掉身高或只去掉 BMI，哪一个能回答甲的问题？
# 这里年龄、体重和 BMI 都保留，只去掉身高。比较条件已改变，不能回答同身高问题。
fit_no_height_model = smf.ols("sbp ~ age + weight + bmi", data=adult)
fit_no_height = fit_no_height_model.fit()
vif_no_height_x = fit_no_height.model.exog
vif_no_height_names = fit_no_height.model.exog_names
vif_no_height_values = []
vif_no_height_variable_names = []
for column_index in range(1, vif_no_height_x.shape[1]):
    variable_name = vif_no_height_names[column_index]
    vif_value = variance_inflation_factor(vif_no_height_x, column_index)
    vif_no_height_variable_names.append(variable_name)
    vif_no_height_values.append(vif_value)
vif_no_height = pd.DataFrame({"variable": vif_no_height_variable_names,
                              "VIF": vif_no_height_values})
vif_no_height
# 图4中体重、BMI 的 VIF 都约为4.79。此时解释体重斜率要固定年龄和 BMI，身高可不同。

# 图5回到原来的四项方程，只去掉 BMI。按变量名读出体重的斜率、区间和 VIF。
weight_model = smf.ols("sbp ~ age + weight + height", data=adult)
fit_weight = weight_model.fit()
weight_summary = fit_weight.summary2()
weight_summary
weight_tables = weight_summary.tables
cf_weight = weight_tables[1]
weight_x = fit_weight.model.exog
weight_names = fit_weight.model.exog_names
weight_vif_values = []
weight_vif_names = []
for column_index in range(1, weight_x.shape[1]):
    variable_name = weight_names[column_index]
    vif_value = variance_inflation_factor(weight_x, column_index)
    weight_vif_names.append(variable_name)
    weight_vif_values.append(vif_value)
vif_weight = pd.DataFrame({"variable": weight_vif_names, "VIF": weight_vif_values})
weight_ci = fit_weight.conf_int()
weight_slope = fit_weight.params["weight"]
diff10 = 10 * weight_slope
# 95%置信区间两端也乘10，才对应相差10 kg。
ci10_weight = weight_ci.loc["weight"]
ci10_low = 10 * ci10_weight.iloc[0]
ci10_high = 10 * ci10_weight.iloc[1]
ci10 = pd.Series({"lower": ci10_low, "upper": ci10_high})
cf_weight
vif_weight
diff10
ci10

# %% 问题5　同年龄、同身高时比较 BMI，结果怎样改变？
# 固定年龄、身高，以 BMI 为比较指标，允许体重不同。
bmi_model = smf.ols("sbp ~ age + bmi + height", data=adult)
fit_bmi = bmi_model.fit()
bmi_summary = fit_bmi.summary2()
bmi_summary
bmi_tables = bmi_summary.tables
cf_bmi = bmi_tables[1]
bmi_x = fit_bmi.model.exog
bmi_names = fit_bmi.model.exog_names
bmi_vif_values = []
bmi_vif_names = []
for column_index in range(1, bmi_x.shape[1]):
    variable_name = bmi_names[column_index]
    vif_value = variance_inflation_factor(bmi_x, column_index)
    bmi_vif_names.append(variable_name)
    bmi_vif_values.append(vif_value)
vif_bmi = pd.DataFrame({"variable": bmi_vif_names, "VIF": bmi_vif_values})
bmi_ci = fit_bmi.conf_int()
bmi_slope = fit_bmi.params["bmi"]
diff_bmi = bmi_slope
ci_bmi_slope = bmi_ci.loc["bmi"]
ci_bmi = pd.Series({
    "lower": ci_bmi_slope.iloc[0],
    "upper": ci_bmi_slope.iloc[1]
})
cf_bmi
vif_bmi
diff_bmi
ci_bmi

# %% 问题6　同一组比较，三个方程各估计多少？
# 只改本节的身高，观察10公斤对应的 BMI 差怎样变化。
height_m = 1.70
delta_bmi = 10 / (height_m ** 2)
full_weight = full_fit.params["weight"]
full_bmi = full_fit.params["bmi"]
# 这里的两个系数都必须取自问题2的完整方程。
weight_part = 10 * full_weight
bmi_part = delta_bmi * full_bmi
via_full = weight_part + bmi_part
via_weight = diff10
via_bmi = delta_bmi * diff_bmi
comparison_height = pd.Series({
    "height_m": height_m,
    "delta_bmi": delta_bmi,
    "full_weight": full_weight,
    "full_bmi": full_bmi,
    "weight_part": weight_part,
    "bmi_part": bmi_part,
    "via_full": via_full,
    "via_weight": via_weight,
    "via_bmi": via_bmi
})
comparison_height
# 把 height_m 改为1.60，再单独运行本节。

# %% 问题7　前向、后向和双向筛选分别比较哪些模型？
# base 只含年龄、身高。weight 和 bmi 分别再加一项，full 两项都加。
base_model = smf.ols("sbp ~ age + height", data=adult)
base_fit = base_model.fit()
labels = ["base", "weight", "bmi", "full"]
rss = np.array([base_fit.ssr, fit_weight.ssr, fit_bmi.ssr, full_fit.ssr])
# p 包括截距。这里去掉各模型共同的常数，与 R 的 step 输出一致。
p = np.array([3, 4, 4, 5])
log_mse = np.log(rss / n_adult)
aic_values = n_adult * log_mse + 2 * p
aic_table = pd.DataFrame({"model": labels, "RSS": rss, "p": p, "AIC": aic_values})
aic_table

# 先示范前向第一轮，编号0是 base，1和2分别是加入 weight、bmi 的候选。
forward_first_rows = [0, 1, 2]
forward_first = aic_table.iloc[forward_first_rows]
forward_first
# 看 AIC 列，找出最小值所在行。注意编号0代表不变，编号3要一次加两项，第一轮不能选。
# 四行的编号依次为0、1、2、3。每个列表只写一步内允许去的行。
# 例如前向从0可以去1或2，到了1或2只能去3，到了3不能再加。
add = [[1, 2], [3], [3], []]
drop = [[], [0], [0], [1, 2]]
either = [[1, 2], [0, 3], [0, 3], [1, 2]]
moves = {"forward": add, "backward": drop, "both": either}
starts = {"forward": 0, "backward": 3, "both": 0}
choices = {}
paths = {}
# 外层依次试三种走法，内层反复比较当前方程和只加减一项能得到的方程。
for method in moves:
    here = starts[method]
    path = [labels[here]]
    rounds = []
    while True:
        # 首行是保持现状，等同 R 中的 <none>。其余是供比较的候选项。
        direction_moves = moves[method]
        next_rows = direction_moves[here]
        rows = [here] + next_rows
        options = aic_table.iloc[rows]
        rounds.append(options)
        candidate_aic = options["AIC"]
        # idxmin 返回 AIC 最小的原表行号。若无法继续降低，break 结束当前走法。
        best = candidate_aic.idxmin()
        if aic_values[best] >= aic_values[here]:
            break
        here = best
        path.append(labels[here])
    choices[method] = rounds
    paths[method] = path
# 每轮比较过的模型与最后实际走过的路径分别保存。
choices["forward"]
choices["backward"]
choices["both"]
paths
