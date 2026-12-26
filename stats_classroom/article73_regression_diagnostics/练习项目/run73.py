# 统计课堂73　回归模型诊断（UTF-8）
# 颜艳、王彤《医学统计学》第5版第142页表9-1，每行一名健康成人。
# 先按 README 安装 requirements.txt 中的包，Spyder 工作目录设为练习项目。
# 按 # %% 顺序运行。一个单元通常只显示最后一个对象，单独选中对象名执行即可看中间结果。
# 图在 Plots 或弹窗，数值保存在当前会话。直接运行不写文件。

# %% 问题1　原表中一行代表谁？
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
from scipy import stats

d = pd.read_csv("age.csv")
d
# id 的 P03 是第3人。年龄单位为岁，总胆固醇单位为 mmol/L。
n = len(d)
x = d["x_age_years"]
y = d["y_cholesterol_mmol_L"]
d

# %% 问题2　怎样手算斜率和截距？年龄相差10岁，平均读数相差多少？
# 先在《斜率与截距手算练习.pdf》上算好，再逐行核对。
# 每列减去本列的均数，逐行算两离差的乘积和年龄离差的平方。
x_bar = x.mean()
y_bar = y.mean()
x_bar
y_bar
centered_age = x - x_bar
centered_y = y - y_bar
deviation_product = centered_age * centered_y
squared_age = centered_age ** 2
manual_table = pd.DataFrame({"id": d["id"], "centered_age": centered_age,
                             "centered_y": centered_y,
                             "deviation_product": deviation_product,
                             "squared_age": squared_age})
manual_table
sxy = deviation_product.sum()
sxx = squared_age.sum()
slope_manual = sxy / sxx
intercept_manual = y_bar - slope_manual * x_bar
sxy
sxx
slope_manual
intercept_manual
# 左边是总胆固醇，右边是年龄。ols 默认包含截距，fit 估计系数。
formula = "y_cholesterol_mmol_L ~ x_age_years"
model = smf.ols(formula, data=d)
fit = model.fit()
# 单独选中 fit_result 查看完整回归表。年龄行的 P 值只检验总体斜率是否为零。
fit_result = fit.summary()
fit_result
cf = fit.params
cf
b0 = cf["Intercept"]
b1 = cf["x_age_years"]
# alpha=0.05 在两端合计留下5%。先看完整系数区间，再按行名取斜率。
coefficient_intervals = fit.conf_int(alpha=0.05)
coefficient_intervals
slope_ci = coefficient_intervals.loc["x_age_years"]
ten_year_difference = 10 * b1
ten_year_difference_ci = 10 * slope_ci
ten_year_difference
# 上下限都乘10。单位是 mmol/L，比较不同年龄的人群。
ten_year_difference_ci

# %% 问题3　从原始记录到图3，8号的点怎样移动？
fitted_values = fit.fittedvalues
residuals_fit = fit.resid
# 每人实测值减去自己的拟合值。iloc 按行号取，Python 从0开始。
residual_table = d.copy()
residual_table["fitted"] = fitted_values
residual_table["residual"] = residuals_fit
residual_table
residual_3 = residual_table.iloc[2]
residual_8 = residual_table.iloc[7]
residual_3
residual_8
# 年龄从小到大排列，方便从左向右连出直线。竖线只标出表1的3号和8号。
order = np.argsort(x)
sorted_x = x.iloc[order]
sorted_fit = fitted_values.iloc[order]
fig1, ax1 = plt.subplots(figsize=(6, 4))
ax1.scatter(x, y)
ax1.plot(sorted_x, sorted_fit, color="steelblue")
focus = [2, 7]
ax1.vlines(x.iloc[focus], fitted_values.iloc[focus], y.iloc[focus], color="tomato")
ax1.set(xlabel="Age (years)", ylabel="Cholesterol (mmol/L)")
fig2, ax2 = plt.subplots(figsize=(6, 4))
ax2.scatter(fitted_values, residuals_fit)
ax2.axhline(0, color="grey", linestyle="--")
ax2.set(xlabel="Fitted value (mmol/L)", ylabel="Residual (mmol/L)")
# 同一编号在两张图里代表同一个人。第二张图看弯曲和散布，不用它判断抽样独立性。
for i in range(n):
    label = str(i + 1)
    point = (x.iloc[i], y.iloc[i])
    residual_point = (fitted_values.iloc[i], residuals_fit.iloc[i])
    ax1.annotate(label, point, xytext=(4, 3), textcoords="offset points")
    ax2.annotate(label, residual_point, xytext=(4, 3), textcoords="offset points")
fig1.tight_layout()
fig2.tight_layout()
plt.show()

# %% 问题4　标准化以后，正态 Q-Q 图两端是谁？
# 对照式（4）和式（5b）。用全部9人的原始残差，两个合计应为0或极接近0。
age_times_residual = x * residuals_fit
sum_e = residuals_fit.sum()
sum_xe = age_times_residual.sum()
sum_e
sum_xe
# 遮住最后两人的残差。取前7行求和，仍用9人拟合的直线。
first7_e = residuals_fit.iloc[:7]
first7_xe = age_times_residual.iloc[:7]
sum_e7 = first7_e.sum()
sum_xe7 = first7_xe.sum()
sum_e7
sum_xe7
# 式（6）两行的右边分别是这两个合计的相反数。先消去8号，再求8号。
age8 = x.iloc[7]
age9 = x.iloc[8]
age_gap = age9 - age8
remaining_product = -sum_xe7 + age8 * sum_e7
recovered_e9 = remaining_product / age_gap
recovered_e8 = -sum_e7 - recovered_e9
recovered_e9
recovered_e8
# 对照问题3的 residual_table，核对第9行与第8行。
residual_table

# 各人的残差平方后求和。拟合截距与斜率，共减去两个自由度。
squared_residuals = residuals_fit ** 2
sse = squared_residuals.sum()
df_residual = n - 2
mse = sse / df_residual
s = np.sqrt(mse)
sse
df_residual
s
# 沿用问题2已经算好的中心化量与 sxx。
# 杠杆值只用年龄位置。标准化残差的分母按各自的杠杆值调整。
leverage = 1 / n + squared_age / sxx
remaining = 1 - leverage
root_remaining = np.sqrt(remaining)
residual_scale = s * root_remaining
z_manual = residuals_fit / residual_scale
z_manual
# 用模型的内部标准化残差核对。每个位置与原始记录顺序一致。
influence = fit.get_influence()
rstandard_values = influence.resid_studentized_internal
rstandard_values
# 下面复现 R 的小样本 qqnorm。9个点的概率位置用 R 在 n<=10 时的约定。
ranks = np.arange(1, n + 1)
probabilities = (ranks - 3 / 8) / (n + 1 / 4)
theory = stats.norm.ppf(probabilities)
sorted_z = np.sort(rstandard_values)
qq_order = np.argsort(rstandard_values)
# 参考线穿过两组相应的下、上四分位点。斜率等于纵向间隔除以横向间隔。
p = [0.25, 0.75]
sample_q = np.quantile(rstandard_values, p, method="linear")
normal_q = stats.norm.ppf(p)
rise = sample_q[1] - sample_q[0]
run = normal_q[1] - normal_q[0]
qq_slope = rise / run
qq_intercept = sample_q[0] - qq_slope * normal_q[0]
reference_y = qq_intercept + qq_slope * theory
fig3, ax3 = plt.subplots(figsize=(6, 4))
ax3.scatter(theory, sorted_z)
ax3.plot(theory, reference_y, color="grey", linestyle="--")
ax3.set(xlabel="Theoretical quantile", ylabel="Standardized residual")
# 排序后沿用原编号。两端各有很少的点，别仅凭一两个点断定误差分布。
for i in range(n):
    person = qq_order[i] + 1
    label = str(person)
    point = (theory[i], sorted_z[i])
    ax3.annotate(label, point, xytext=(4, 3), textcoords="offset points")
fig3.tight_layout()
plt.show()

# %% 问题5　每次暂时拿掉一人，斜率会变多少？
# 逐行对应图5。每次从完整 d 开始，drop 只去掉指定的一个索引。
slopes_without = np.empty(n)
intercepts_without = np.empty(n)
for i in range(n):
    row_id = d.index[i]
    others = d.drop(index=row_id)
    reduced_model = smf.ols(formula, data=others)
    reduced = reduced_model.fit()
    reduced_cf = reduced.params
    slopes_without[i] = reduced_cf["x_age_years"]
    intercepts_without[i] = reduced_cf["Intercept"]
# R 的 dfbeta 用全部9人的系数减去其余8人的系数，未再除以标准误。
slope_change = b1 - slopes_without
intercept_change = b0 - intercepts_without
change_size = np.abs(slope_change)
comparison = pd.DataFrame({"id": d["id"], "Intercept": intercept_change,
                           "x": slope_change, "slope_without": slopes_without})
comparison
# argmax 返回绝对差最大的行位置，取原编号。后面仍用含全部9人的 fit。
most_index = np.argmax(change_size)
most_id = d["id"].iloc[most_index]
most_id

# %% 问题6　40岁人群均值和新个体读数应看哪个区间？
new40 = pd.DataFrame({"x_age_years": [40]})
prediction40 = fit.get_prediction(new40)
# 先看完整结果。mean 为共同中心，mean_ci 给均值区间，obs_ci 给个体区间。
prediction40_summary = prediction40.summary_frame(alpha=0.05)
prediction40_summary
mean_fields = ["mean", "mean_ci_lower", "mean_ci_upper"]
one_fields = ["mean", "obs_ci_lower", "obs_ci_upper"]
mean40 = prediction40_summary[mean_fields]
one40 = prediction40_summary[one_fields]
mean40
one40
prediction40_summary

# %% 问题7　用式（7）至式（9）的中间量核对两组端点
age40 = new40.at[0, "x_age_years"]
fitted40 = b0 + b1 * age40
distance40 = age40 - x_bar
h40 = 1 / n + distance40 ** 2 / sxx
# 多预测一个独立新人的误差，个体方差再加一份 s 的平方。
mean_se40 = s * np.sqrt(h40)
prediction_se40 = s * np.sqrt(1 + h40)
# 两端各留2.5%，ppf 按左侧累计概率0.975取自由度为7的 t 界值。
t_critical = stats.t.ppf(0.975, df_residual)
half_mean = t_critical * mean_se40
half_one = t_critical * prediction_se40
mean_low = fitted40 - half_mean
mean_high = fitted40 + half_mean
prediction_low = fitted40 - half_one
prediction_high = fitted40 + half_one
interval_check = pd.Series({"center": fitted40, "s": s, "h40": h40,
                            "mean_se": mean_se40, "prediction_se": prediction_se40,
                            "t": t_critical, "mean_low": mean_low, "mean_high": mean_high,
                            "one_low": prediction_low, "one_high": prediction_high})
interval_check

# %% 问题8　只改预测年龄，均值区间会变宽吗？
# 第二遍只改下一行，换成50岁再运行本节。两种区间来自同一份新年龄资料。
target_age = 60
new_target = pd.DataFrame({"x_age_years": [target_age]})
target_prediction = fit.get_prediction(new_target)
target_summary = target_prediction.summary_frame(alpha=0.05)
target_summary
target_mean = target_summary[mean_fields]
target_one = target_summary[one_fields]
# 表只有一行，索引为0。用上限减下限，比较不同年龄处整个均值区间的宽度。
width40_mean = mean40.at[0, "mean_ci_upper"] - mean40.at[0, "mean_ci_lower"]
width_target_mean = target_mean.at[0, "mean_ci_upper"] - target_mean.at[0, "mean_ci_lower"]
width_comparison = pd.Series({"age": target_age, "width40": width40_mean,
                              "width_target": width_target_mean})
width_comparison

# %% 问题9　图8的检验能发现哪种方差变化？
# 这是 car::ncvTest(fit) 的默认经典正态得分检验。用常数列和拟合值解释残差平方。
# robust=False 选原始得分检验，与图8一致。默认的稳健版本用另一种方式计算统计量。
from statsmodels.stats.diagnostic import het_breuschpagan

intercept_column = np.ones(n)
constant_and_fitted = np.column_stack((intercept_column, fitted_values))
bp_result = het_breuschpagan(
    residuals_fit, constant_and_fitted, robust=False
)
bp_result
# 前两项对应图8的卡方统计量和右尾 P 值，后两项是辅助回归的 F 统计量和 P 值。
bp_lm_stat, bp_lm_pvalue, bp_f_stat, bp_f_pvalue = bp_result
score_chisq = bp_lm_stat
score_p = bp_lm_pvalue
ncv_test_results = pd.Series({
    "score_chisq": score_chisq,
    "score_p": score_p,
    "f_stat": bp_f_stat,
    "f_pvalue": bp_f_pvalue,
})
ncv_test_results
# 9人未显示方差随拟合值变化的单向趋势。P 值大仍不能证明同方差。

# %% 问题10　图9的每条线来自多少个读数？
# 每列保留原来的9个年龄。以拟合值为中心，加独立正态误差，模拟50列。
# 73 是任选的随机种子。不同软件的随机数序列不同，逐条蓝线会有差异。
rng = np.random.default_rng(73)
iterations = 50
simulated_errors = rng.normal(0, s, size=(n, iterations))
centers = fitted_values.to_numpy()
simulated = centers[:, None] + simulated_errors
# 在同一组横坐标上估计每批读数的概率密度，便于比较位置和宽窄。
observed = y.to_numpy()
all_readings = np.column_stack((observed, simulated))
grid_start = all_readings.min() - s
grid_stop = all_readings.max() + s
density_grid = np.linspace(grid_start, grid_stop, 200)
fig_sim, ax_sim = plt.subplots(figsize=(6.2, 4.1))
for j in range(iterations):
    sample_j = simulated[:, j]
    density_j = stats.gaussian_kde(sample_j)
    heights_j = density_j(density_grid)
    ax_sim.plot(density_grid, heights_j, color="steelblue", alpha=0.15)
observed_density = stats.gaussian_kde(observed)
observed_heights = observed_density(density_grid)
ax_sim.plot(density_grid, observed_heights, color="seagreen", lw=2, label="Observed")
ax_sim.set(xlabel="Cholesterol (mmol/L)", ylabel="Density")
ax_sim.legend()
fig_sim.tight_layout()
plt.show()
# 绿线是实测分布。整体重叠不能判断每个年龄上的拟合是否合适。

# %% 问题11　对照图10、图11，分别看中心和散布
# 上图用原始残差看零线两侧的中心形状；下图用标准化残差绝对值的平方根看散布。
abs_standard = np.abs(rstandard_values)
scale_location = np.sqrt(abs_standard)
fig4, (ax4, ax5) = plt.subplots(2, 1, figsize=(6, 7), sharex=True)
ax4.scatter(fitted_values, residuals_fit)
ax4.axhline(0, color="grey", linestyle="--")
ax4.set_ylabel("Residual (mmol/L)")
ax4.set_title("Figure 10  Residuals vs fitted values")
ax5.scatter(fitted_values, scale_location)
ax5.set_xlabel("Fitted value (mmol/L)")
ax5.set_ylabel("sqrt(abs(standardized residual))")
ax5.set_title("Figure 11  Scale-location")
for i in range(n):
    label = str(i + 1)
    ax4.annotate(label, (fitted_values.iloc[i], residuals_fit.iloc[i]),
                 xytext=(4, 3), textcoords="offset points")
    ax5.annotate(label, (fitted_values.iloc[i], scale_location[i]),
                 xytext=(4, 3), textcoords="offset points")
fig4.tight_layout()
plt.show()
# 3号和8号仍是原表编号。两图都只提供诊断线索，不能替代对研究设计的判断。

# %% 问题12　图12里的9个人，谁对整条直线的影响较大？
# 第一项是各人的库克距离，第二项是配套的近似概率，此处只拿距离画等值线。
cook_result = influence.cooks_distance
cook_result
cook_values = cook_result[0]
cook_values
parameter_count = len(cf)
# 本例以两个参数和7个残差自由度确定 F 分布，取中位数，和正文软件参考线一致。
cook_reference = stats.f.ppf(0.5, parameter_count, df_residual)
cook_reference
# 给定库克距离，计算相应的正、负两条标准化残差边界。用9个实际杠杆值连线。
hat_sorted = np.sort(leverage)
ratio = (1 - hat_sorted) / hat_sorted
height_squared = cook_reference * parameter_count * ratio
boundary = np.sqrt(height_squared)
hat_array = leverage.to_numpy()
fig_cook, ax_cook = plt.subplots(figsize=(6, 4.6))
ax_cook.axhline(0, color="grey", linestyle="--")
ax_cook.scatter(hat_array, rstandard_values)
ax_cook.plot(hat_sorted, boundary, "--", color="seagreen")
ax_cook.plot(hat_sorted, -boundary, "--", color="seagreen")
for i in range(n):
    label = str(i + 1)
    point = (hat_array[i], rstandard_values[i])
    ax_cook.annotate(label, point, xytext=(3, 3), textcoords="offset points")
ax_cook.set(xlabel="Leverage", ylabel="Standardized residual")
fig_cook.tight_layout()
plt.show()
# 为了对照原表，这里给全部9人编号。比较库克距离与问题5的斜率差绝对值。

# %% 问题13　图13的8号为什么比图4更靠下？
# 外部学生化残差按每个人暂不纳入后的误差标准差计算，仍按原顺序查看。
external_values = influence.resid_studentized_external
external_values
# 单独复核8号。Python 从0计数，用位置7。其余8人估计标准差。
others_8 = d.drop(index=d.index[7])
model_without_8 = smf.ols(formula, data=others_8)
fit_without_8 = model_without_8.fit()
mse_without_8 = fit_without_8.mse_resid
s_without_8 = np.sqrt(mse_without_8)
s_without_8
scale_8 = s_without_8 * root_remaining.iloc[7]
external_8 = residuals_fit.iloc[7] / scale_8
external_8
# 与问题4用同一套理论分位数。纵轴换成外部学生化残差，按四分位数画参考线。
external_sorted = np.sort(external_values)
external_order = np.argsort(external_values)
external_q = np.quantile(external_values, p, method="linear")
external_rise = external_q[1] - external_q[0]
external_slope = external_rise / run
external_line = external_q[0] + external_slope * (theory - normal_q[0])
fig_ext, ax_ext = plt.subplots(figsize=(6, 4.6))
ax_ext.scatter(theory, external_sorted)
ax_ext.plot(theory, external_line, color="seagreen")
for i in range(n):
    label = str(external_order[i] + 1)
    point = (theory[i], external_sorted[i])
    ax_ext.annotate(label, point, xytext=(3, 3), textcoords="offset points")
ax_ext.set(xlabel="Theoretical quantile", ylabel="Externally studentized residual")
fig_ext.tight_layout()
plt.show()
# 8号偏离参考线值得核查。小样本中外部学生化残差的尾部本来就比标准正态重。
