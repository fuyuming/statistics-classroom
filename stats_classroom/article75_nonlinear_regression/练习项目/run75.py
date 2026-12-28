# 统计课堂75　从线性回归到非线性回归：拟合出来是曲线，就一定是非线性回归吗？（UTF-8）
# 数据来源：R datasets::Puromycin 的 treated 组12条记录；rate 为 counts/min/min，conc 为 ppm。
# conc 的6个水平各有2条记录；它们不是12个独立生物样本，也不是处理效果比较。
# 依赖：pandas、numpy、scipy、statsmodels、matplotlib（见 requirements.txt）。
# 请把 Spyder/IPython 工作目录设为本文件所在练习项目，按 # %% 顺序运行；不写出图文件。
# Spyder 单元通常只回显最后一项。要查看中间结果，选中单独一行的对象名按 F9。图在 Plots 或弹窗中显示。

# %% 问题1　表中两列各表示什么？
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
import statsmodels.api as sm

data = pd.read_csv("treated.csv")
data
# conc 是底物浓度（ppm），rate 是反应初速（counts/min/min）。
# 同一浓度有两条记录，先保留每一条，不把它们当作独立生物样本。
concentration = data["conc"]
rate = data["rate"]
n = len(data)
n
# 优化函数接收纯数组；先命名数组，明确它们来自哪两列。
concentration_values = concentration.to_numpy()
rate_values = rate.to_numpy()
concentration_values
rate_values
# 按浓度分组，分别求平均。分组只用来读趋势，拟合仍用全部12条记录。
groups = data.groupby("conc", sort=True)
rate_groups = groups["rate"]
means = rate_groups.mean()
means

# %% 问题2　从直线到抛物线，哪一列可以预先算好？
# 先用同一批12条未汇总记录拟合带截距直线。截距和斜率分别乘以1和浓度。
linear_design = pd.DataFrame({"intercept": 1, "conc": concentration})
# OLS 的第一项是12个初速，第二项的两列分别给截距和斜率。fit 后看 params，fittedvalues 按原行序排列。
linear_model = sm.OLS(rate, linear_design)
linear_fit = linear_model.fit()
linear_summary = linear_fit.summary()
linear_summary
linear_coefficients = linear_fit.params
linear_coefficients
linear_fitted_series = linear_fit.fittedvalues
linear_fitted_rate = linear_fitted_series.to_numpy()
# 先看直线残差的符号，再比较两个起点都增加0.01时，浓度的平方增加多少。
linear_residual = rate_values - linear_fitted_rate
linear_residual
linear_change = linear_coefficients["conc"] * 0.01
linear_change
step_from = np.array([0.10, 1.00])
step_to = step_from + 0.01
square_change = step_to ** 2 - step_from ** 2
square_change
# 接着加入浓度平方项；比较时两模型仍使用同一批12条等权记录。
# statsmodels 的 OLS 在这里要手动加常数列。每行的1、浓度和浓度平方都能预先算好。
x2 = concentration ** 2
quadratic_design = pd.DataFrame({"intercept": 1, "conc": concentration, "conc2": x2})
quadratic_model = sm.OLS(rate, quadratic_design)
quadratic_fit = quadratic_model.fit()
# 先看原生结果，coef 列的 conc2 是平方项系数。这次只描述曲线，不对处理效果做检验。
quadratic_summary = quadratic_fit.summary()
quadratic_summary
quadratic_coefficients = quadratic_fit.params
quadratic_coefficients
# 把0.11 ppm代入截距、一次项和平方项，得到约113.72。
target_conc_011 = 0.11
target_conc_011_squared = target_conc_011 ** 2
quadratic_rate_011 = (quadratic_coefficients["intercept"]
                      + quadratic_coefficients["conc"] * target_conc_011
                      + quadratic_coefficients["conc2"] * target_conc_011_squared)
quadratic_rate_011
# 这两个值显示二次式在0.80 ppm达到约221.15，到了1.10 ppm降至约200.95。
quadratic_reference_concentrations = np.array([0.80, 1.10])
quadratic_reference_squared = quadratic_reference_concentrations ** 2
quadratic_reference_rates = (quadratic_coefficients["intercept"]
                             + quadratic_coefficients["conc"] * quadratic_reference_concentrations
                             + quadratic_coefficients["conc2"] * quadratic_reference_squared)
quadratic_reference_table = pd.DataFrame({"conc": quadratic_reference_concentrations,
                                          "quadratic_rate": quadratic_reference_rates})
quadratic_reference_table
# 对照图1。在实测范围内均匀取点，画出灰色直线和橙色抛物线。
comparison_concentration = np.linspace(0.02, 1.10, 300)
comparison_concentration_squared = comparison_concentration ** 2
linear_curve_rate = (linear_coefficients["intercept"]
                     + linear_coefficients["conc"] * comparison_concentration)
quadratic_curve_rate_transition = (quadratic_coefficients["intercept"]
                                   + quadratic_coefficients["conc"] * comparison_concentration
                                   + quadratic_coefficients["conc2"] * comparison_concentration_squared)
fig_transition, transition_axis = plt.subplots(figsize=(6, 4))
transition_axis.scatter(concentration, rate, color="black", label="Observed")
transition_axis.plot(comparison_concentration, linear_curve_rate, color="dimgray", label="Linear")
transition_axis.plot(comparison_concentration, quadratic_curve_rate_transition,
                     color="darkorange", linestyle="--", label="Quadratic")
transition_axis.axvline(0.80, color="steelblue", linestyle=":")
transition_axis.set(xlabel="Substrate concentration (ppm)", ylabel="Initial rate (counts/min/min)")
transition_axis.legend()
fig_transition.tight_layout()
plt.show()

# 只测了一个变量。把这列数和它的平方放进方程，两列的相关系数有多大？
# 对照练习图A。含截距，另有浓度和浓度平方两列。用 r 算 VIF，观察换原点前后的变化。
raw_correlation_matrix = np.corrcoef(concentration_values, x2)
r_raw = raw_correlation_matrix[0, 1]
vif_raw = 1 / (1 - r_raw ** 2)
r_raw
vif_raw
# 用12行浓度的均值作为新原点。先减均值，再平方。
x_mean = concentration_values.mean()
xc = concentration_values - x_mean
xc2 = xc ** 2
centered_correlation_matrix = np.corrcoef(xc, xc2)
r_center = centered_correlation_matrix[0, 1]
vif_center = 1 / (1 - r_center ** 2)
x_mean
r_center
vif_center
# 保留截距、一次项和平方项。逐行比较两次拟合值，再看最大绝对差。
quad_center_design = pd.DataFrame({"intercept": 1, "xc": xc, "xc2": xc2})
quad_center_model = sm.OLS(rate_values, quad_center_design)
quad_center = quad_center_model.fit()
quad_center_summary = quad_center.summary()
quad_center_summary
quad_center_coefficients = quad_center.params
quad_center_coefficients
quad_center_fitted = quad_center.fittedvalues
quad_raw_fitted = quadratic_fit.fittedvalues
quad_fitted_difference = quad_raw_fitted - quad_center_fitted
quad_fitted_absolute_difference = np.abs(quad_fitted_difference)
max_abs_fit_difference = np.max(quad_fitted_absolute_difference)
quad_center_residual = rate_values - quad_center_fitted
quad_center_rss = np.sum(quad_center_residual ** 2)
max_abs_fit_difference
quad_center_rss
# 对照练习图B。先画原模型的橙色实线，再在原浓度轴上叠加中心化后的蓝色虚线。
grid_centered = comparison_concentration - x_mean
grid_centered_squared = grid_centered ** 2
quad_center_grid_design = pd.DataFrame({"intercept": 1,
                                        "xc": grid_centered,
                                        "xc2": grid_centered_squared})
curve_q_center = quad_center.predict(quad_center_grid_design)
fig_centered, centered_axis = plt.subplots(figsize=(6, 4))
centered_axis.scatter(concentration, rate, color="black", label="Observed")
centered_axis.plot(comparison_concentration, quadratic_curve_rate_transition,
                   color="darkorange", linewidth=3, label="Raw x, x²")
centered_axis.plot(comparison_concentration, curve_q_center,
                   color="royalblue", linestyle="--", linewidth=1, label="Centered xc, xc²")
centered_axis.set(xlabel="Substrate concentration (ppm)",
                  ylabel="Initial rate (counts/min/min)")
centered_axis.legend()
fig_centered.tight_layout()
plt.show()

# %% 问题3　K 已知和 K 要估计，差别在哪里？
# 固定K时，先逐档计算 x、x² 和 x/(K+x)；拟合时K未知，会随参数更新而改变。
unique_concentrations = concentration.unique()
levels_x = np.sort(unique_concentrations)
levels_x_squared = levels_x ** 2
fixed_k_006 = 0.06
fixed_k_011 = 0.11
fraction_k_006 = levels_x / (fixed_k_006 + levels_x)
fraction_k_011 = levels_x / (fixed_k_011 + levels_x)
fixed_k_table = pd.DataFrame({"x": levels_x, "x_squared": levels_x_squared,
                              "x_over_006_plus_x": fraction_k_006,
                              "x_over_011_plus_x": fraction_k_011})
fixed_k_table
# 第一种情形。假定 K 为0.06，按12条记录逐行算比例。只用 z，不加常数列。
z = concentration_values / (fixed_k_006 + concentration_values)
fixed_model = sm.OLS(rate_values, z)
fixed_fit = fixed_model.fit()
fixed_coefficients = fixed_fit.params
# 此处输入是 NumPy 数组，params 也返回数组。用位置0取唯一的斜率 V。
fixed_V = fixed_coefficients[0]
fixed_V

# 第二种情形。K 也要估计，0.06只用来起步。
# 以下两个函数是本题自定义的。先完整运行每个 def，再单独调用函数。
# 参数从0编号，第0项 V 是初速上限，第1项 K 在分母中，表示初速达到 V/2 时的浓度。
def saturation_model(parameters, x_values):
    maximum_rate = parameters[0]
    half_rate_concentration = parameters[1]
    fitted_rate = maximum_rate * x_values / (half_rate_concentration + x_values)
    return fitted_rate

def saturation_residuals(parameters, x_values, observed_rate):
    fitted_rate = saturation_model(parameters, x_values)
    # 残差统一定义为实测值减拟合值；最小二乘只使用其平方。
    residuals = observed_rate - fitted_rate
    return residuals

# 高浓度时读数接近200，0.06 ppm时的两个读数接近100。
start_parameters_1 = np.array([200.0, 0.06])
initial_K = start_parameters_1[1]
initial_fraction = concentration_values / (initial_K + concentration_values)
initial_fraction
# 这里将0.06用作起点，拟合时 K 会变化，因此每次都要重算这一列。
initial_fitted = saturation_model(start_parameters_1, concentration_values)
initial_residual = rate_values - initial_fitted
initial_square = initial_residual ** 2
# 位置2和3对应0.06 ppm的两条记录。它们对起始残差平方和的贡献是多少？
initial_pair = initial_square[2] + initial_square[3]
initial_pair
initial_rss = np.sum(initial_square)
initial_rss
# least_squares 搜索使残差平方和尽可能小的 V、K。args 给残差函数提供固定的浓度数组和初速数组。
optimization_arguments = (concentration_values, rate_values)
optimization_result_1 = least_squares(
    saturation_residuals, start_parameters_1,
    args=optimization_arguments)
# success 看是否收敛，message 解释停止原因，nfev 记录函数求值次数。默认 cost 是残差平方和（RSS）的一半。
optimization_result_1
converged_1 = optimization_result_1.success
converged_1
# x 字段存放估计值，依次是上限 V 和达到上限一半时的浓度 K（ppm）。
parameters_1 = optimization_result_1.x
parameters_1
V_1 = parameters_1[0]
K_1 = parameters_1[1]
half_V_1 = V_1 / 2
half_V_1
sat_at_011 = saturation_model(parameters_1, target_conc_011)
sat_at_011

# 对照图3，单独复算高斯－牛顿法的第一步。三种软件原本的迭代过程可以不同。
# 每次固定另一个参数。scale_V 和 scale_K 是初速分别对 V、K 的变化率（偏导数）。
# 两个公式的来历和0.06 ppm这一行的数字见 README。
scale_V = initial_fraction
scale_K = -start_parameters_1[0] * concentration_values / (start_parameters_1[1] + concentration_values) ** 2
# 用这两列拟合当前残差，不加截距。两个系数是 V、K 各自的调整量。
gn_design = pd.DataFrame({"scale_V": scale_V, "scale_K": scale_K})
gn_model = sm.OLS(initial_residual, gn_design)
gn_fit = gn_model.fit()
gn_coefficients = gn_fit.params
gn_coefficients
# 分别加回起点，再用原来的米氏方程算这一整步走完后的残差平方和。
step1_V = start_parameters_1[0] + gn_coefficients["scale_V"]
step1_K = start_parameters_1[1] + gn_coefficients["scale_K"]
step1_parameters = np.array([step1_V, step1_K])
step1_fitted = saturation_model(step1_parameters, concentration_values)
step1_residual = rate_values - step1_fitted
step1_square = step1_residual ** 2
step1_rss = np.sum(step1_square)
# 对照图4第二组。这里用公式算变化率，nls 用数值近似。K 核对到小数点后六位。
# 比较 step1_rss 与 initial_rss，判断这一步有没有使12个残差的平方和下降。
step1_V
step1_K
step1_rss

# %% 问题4　换一个起点，估计值和RSS是否仍相近？
# 起点只是算法开始的位置；第二次把V、K的起点改为300、0.15。
start_parameters_2 = np.array([300.0, 0.15])
optimization_result_2 = least_squares(
    saturation_residuals, start_parameters_2,
    args=optimization_arguments)
optimization_result_2
converged_2 = optimization_result_2.success
converged_2
parameters_2 = optimization_result_2.x
parameters_2
V_2 = parameters_2[0]
K_2 = parameters_2[1]
half_V_2 = V_2 / 2
half_V_2
# 迭代次数受软件算法与版本影响，不跨语言比较；这里比较收敛状态、参数和RSS。
fitted_rate_1 = saturation_model(parameters_1, concentration_values)
fitted_rate_2 = saturation_model(parameters_2, concentration_values)
residuals_1 = rate_values - fitted_rate_1
residuals_2 = rate_values - fitted_rate_2
squared_1 = residuals_1 ** 2
squared_2 = residuals_2 ** 2
rss_1 = np.sum(squared_1)
rss_2 = np.sum(squared_2)
start_v_values = [start_parameters_1[0], start_parameters_2[0]]
start_k_values = [start_parameters_1[1], start_parameters_2[1]]
estimated_v_values = [V_1, V_2]
estimated_k_values = [K_1, K_2]
rss_values = [rss_1, rss_2]
converged_values = [converged_1, converged_2]
start_comparison = pd.DataFrame({"start_V": start_v_values, "start_K": start_k_values,
                                 "estimated_V": estimated_v_values, "estimated_K": estimated_k_values,
                                 "RSS": rss_values, "converged": converged_values})
start_comparison

# %% 问题5　两种模型逐条错在哪里？
# 二次回归也按“实测-拟合”定义残差；两种RSS使用同一批12条记录。
quadratic_fitted_series = quadratic_fit.fittedvalues
quadratic_fitted_rate = quadratic_fitted_series.to_numpy()
quadratic_residuals = rate_values - quadratic_fitted_rate
quadratic_squares = quadratic_residuals ** 2
quadratic_rss = np.sum(quadratic_squares)
residual_table = data.copy()
residual_table["quadratic_fitted"] = quadratic_fitted_rate
residual_table["quadratic_residual"] = quadratic_residuals
residual_table["saturation_fitted"] = fitted_rate_1
residual_table["saturation_residual"] = residuals_1
residual_table["quadratic_residual_squared"] = quadratic_squares
residual_table["saturation_residual_squared"] = squared_1
residual_table
rss_comparison = pd.Series({"quadratic_RSS": quadratic_rss, "saturation_RSS": rss_1})
rss_comparison
# 第5、6条是0.11 ppm的两次实测，读者可从表中看到它们的原始rate分别为123、139。
# iloc[4] 和 iloc[5] 是 Python 从0开始计数后的第5、6行。
row_5_index = 4
row_6_index = 5
row_5 = residual_table.iloc[row_5_index]
row_6 = residual_table.iloc[row_6_index]
row_5
row_6
# 像图5一样把六档浓度等距排开。unique 返回各档的浓度和每行所属的档号。
levels_x, group_index = np.unique(concentration_values, return_inverse=True)
n_levels = len(levels_x)
ticks_x = np.arange(n_levels)
# 两个子图共用浓度刻度。0和1依次指定上图、下图。
fig_residuals, residual_axes = plt.subplots(2, 1, figsize=(6, 7), sharex=True)
residual_axes[0].scatter(group_index, quadratic_residuals, color="#b74921")
residual_axes[0].axhline(0, color="grey", linestyle="--")
residual_axes[0].set_ylabel("Residual (counts/min/min)")
residual_axes[0].set_ylim(-42, 32)
residual_axes[0].set_title("Quadratic regression")
residual_axes[1].scatter(group_index, residuals_1, color="#017470")
residual_axes[1].axhline(0, color="grey", linestyle="--")
residual_axes[1].set_xticks(ticks_x, labels=levels_x)
residual_axes[1].set_xlabel("Substrate concentration (ppm)")
residual_axes[1].set_ylabel("Residual (counts/min/min)")
residual_axes[1].set_ylim(-42, 32)
residual_axes[1].set_title("Saturation nonlinear regression")
fig_residuals.tight_layout()
plt.show()

# %% 问题6　目标浓度处是内插还是外推？
# 曲线只画数据范围0.02到1.10 ppm；目标1.50 ppm超出范围，是外推。
xmin = concentration_values.min()
xmax = concentration_values.max()
curve_concentration = np.linspace(xmin, xmax, 300)
quadratic_curve_rate = (quadratic_coefficients["intercept"]
                        + quadratic_coefficients["conc"] * curve_concentration
                        + quadratic_coefficients["conc2"] * curve_concentration ** 2)
saturation_curve_rate = saturation_model(parameters_1, curve_concentration)
fig_models, model_axis = plt.subplots(figsize=(6, 4))
model_axis.scatter(concentration, rate, color="black", label="Observed")
model_axis.plot(curve_concentration, quadratic_curve_rate, label="Quadratic", linestyle="--", color="#b74921")
model_axis.plot(curve_concentration, saturation_curve_rate, label="Michaelis-Menten", color="#017470")
model_axis.set(xlabel="Substrate concentration (ppm)", ylabel="Initial rate (counts/min/min)")
model_axis.legend()
fig_models.tight_layout()
plt.show()
# 0.80和1.10 ppm在原始范围内，1.50 ppm在范围外；表中的布尔列直接标出范围判断。
target_concentrations = np.array([0.80, 1.10, 1.50])
target_concentrations_squared = target_concentrations ** 2
quadratic_target_rates = (quadratic_coefficients["intercept"]
                          + quadratic_coefficients["conc"] * target_concentrations
                          + quadratic_coefficients["conc2"] * target_concentrations_squared)
saturation_target_rates = saturation_model(parameters_1, target_concentrations)
inside_data_range = (target_concentrations >= xmin) & (target_concentrations <= xmax)
prediction_table = pd.DataFrame({"conc": target_concentrations,
                                 "quadratic_rate": quadratic_target_rates,
                                 "saturation_rate": saturation_target_rates,
                                 "inside_data_range": inside_data_range})
prediction_table
# 练习：把向量首值0.80改为0.22，重新运行本节，比较范围内的预测。
