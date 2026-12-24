# 统计课堂70：Pearson相关与偏相关（UTF-8）
# 数据来自 Rosner 第8版表11.8。先把工作目录设到“练习项目”，软件依赖见 README.md。
# 16名婴儿；weight为出生体重oz，sbp为收缩压mmHg，age为测压日龄天。
# 请在Spyder按 # %% 顺序运行；脚本不改写原始CSV。

# %% 问题1：先看完整原表
# 按表1顺序读取全部16行。x、y、z依次是出生体重、收缩压、测压日龄。编号只用于找人。
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy import stats
import statsmodels.api as sm

data = pd.read_csv("infant_bp.csv")
raw_table = data.copy()
raw_table
n = len(data)
column_names = list(data.columns)
n
column_names
x_column = data["weight"]
y_column = data["sbp"]
z_column = data["age"]
x = x_column.to_numpy(dtype=float)
y = y_column.to_numpy(dtype=float)
z = z_column.to_numpy(dtype=float)

# %% 问题2：原始体重—收缩压散点，标出1号和10号
# 对应图1。红色标记为1号和10号。虚线表示两列均数，先观察两人分别在哪个象限。
# 按本机已有字体显示中文。用编号筛选，避免把 Python 的第0行误作0号婴儿。
available_fonts = font_manager.get_font_names()
for font_name in ["Noto Sans CJK SC", "PingFang SC", "Microsoft YaHei", "SimHei", "Songti SC"]:
    if font_name in available_fonts:
        plt.rcParams["font.family"] = font_name
        break
plt.rcParams["axes.unicode_minus"] = False
ids = data["id"]
chosen = ids.isin([1, 10])
chosen_rows = data.index[chosen]
mx = x.mean()
my = y.mean()
plt.figure()
plt.axhline(my, color="grey", ls="--")
plt.axvline(mx, color="grey", ls="--")
plt.scatter(x, y, color="black")
plt.scatter(x[chosen], y[chosen], color="firebrick")
for i in chosen_rows:
    label = str(ids[i])
    plt.annotate(label, (x[i], y[i]), xytext=(5, 4), textcoords="offset points")
plt.xlabel("出生体重（oz）")
plt.ylabel("收缩压（mmHg）")
plt.title("出生体重与收缩压")
plt.show()

# %% 问题3：用离差手算 Pearson r，并用原生函数检验零相关
# 对应表2及式（1b）、（1c）。每个人的离差相乘后求和得到 Sxy。Sxx、Syy 则分别将一列离差平方后求和。
x_mean = x.mean()
y_mean = y.mean()
x_deviation = x - x_mean
y_deviation = y - y_mean
x_deviation_square = x_deviation ** 2
y_deviation_square = y_deviation ** 2
deviation_product = x_deviation * y_deviation
xy_deviation_table = pd.DataFrame({"id": data["id"], "dx": x_deviation, "dy": y_deviation,
                                   "dx_squared": x_deviation_square,
                                   "dy_squared": y_deviation_square,
                                   "dx_dy": deviation_product})
x_total = x.sum()
y_total = y.sum()
dx_total = x_deviation.sum()
dy_total = y_deviation.sum()
xy_totals = pd.Series({"x_total": x_total, "y_total": y_total, "x_mean": x_mean,
                       "y_mean": y_mean, "dx_total": dx_total, "dy_total": dy_total})
xy_deviation_table
xy_totals
Sxx = x_deviation_square.sum()
Syy = y_deviation_square.sum()
Sxy = deviation_product.sum()
Sxx
Syy
Sxy
pearson_r_manual = Sxy / np.sqrt(Sxx * Syy)
pearson_r = pearson_r_manual
pearson_df = n - 2
pearson_t_manual = pearson_r * np.sqrt(pearson_df / (1 - pearson_r ** 2))
pearson_t_abs = abs(pearson_t_manual)
# sf 取绝对值右边的尾概率，双侧 P 为它的两倍。
pearson_right_tail = stats.t.sf(pearson_t_abs, df=pearson_df)
pearson_p_manual = 2 * pearson_right_tail
pearson_manual = pd.Series({"r": pearson_r, "t": pearson_t_manual,
                            "df": pearson_df, "p": pearson_p_manual})
pearson_manual
pearson_test = stats.pearsonr(x, y)
pearson_test
pearson_fisher_z = np.arctanh(pearson_r)
pearson_fisher_se = 1 / np.sqrt(n - 3)
# 95% 双侧区间每尾留 2.5%。在 Fisher z 尺度上算上下限，再变回 r。
pearson_fisher_critical = stats.norm.ppf(0.975)
directions = np.array([-1, 1])
z_limits = pearson_fisher_z + directions * pearson_fisher_critical * pearson_fisher_se
pearson_fisher_interval = np.tanh(z_limits)
pearson_fisher_interval

# %% 问题4：分别用日龄拟合体重和收缩压，查看残差
# 对应式（2）、图2和表4。两条直线都含截距。系数第一个是截距，第二个是日龄斜率。原始值减拟合值得到残差。
# add_constant 增加截距列。OLS 用最小二乘法，fit 估计系数。
weight_age_design = sm.add_constant(z)
weight_age_model = sm.OLS(x, weight_age_design)
weight_age_fit = weight_age_model.fit()
sbp_age_design = sm.add_constant(z)
sbp_age_model = sm.OLS(y, sbp_age_design)
sbp_age_fit = sbp_age_model.fit()
weight_age_coefficients = weight_age_fit.params
sbp_age_coefficients = sbp_age_fit.params
z_mean = z.mean()
z_deviation = z - z_mean
z_deviation_square = z_deviation ** 2
z_dx_product = z_deviation * x_deviation
z_dy_product = z_deviation * y_deviation
z_deviation_table = pd.DataFrame({"id": data["id"], "dz": z_deviation,
                                  "dz_squared": z_deviation_square,
                                  "dz_dx": z_dx_product, "dz_dy": z_dy_product})
z_total = z.sum()
dz_total = z_deviation.sum()
Szz = z_deviation_square.sum()
Szx = z_dx_product.sum()
Szy = z_dy_product.sum()
z_totals = pd.Series({"z_total": z_total, "z_mean": z_mean, "dz_total": dz_total,
                      "Szz": Szz, "Szx": Szx, "Szy": Szy})
# 两条直线的横轴都是日龄，分母共用 Szz。
weight_age_slope_manual = Szx / Szz
weight_age_intercept_manual = x_mean - weight_age_slope_manual * z_mean
sbp_age_slope_manual = Szy / Szz
sbp_age_intercept_manual = y_mean - sbp_age_slope_manual * z_mean
age_line_manual = pd.DataFrame({"response": ["weight", "sbp"],
    "intercept_manual": [weight_age_intercept_manual, sbp_age_intercept_manual],
    "slope_manual": [weight_age_slope_manual, sbp_age_slope_manual],
    "intercept_fit": [weight_age_coefficients[0], sbp_age_coefficients[0]],
    "slope_fit": [weight_age_coefficients[1], sbp_age_coefficients[1]]})
z_deviation_table
z_totals
age_line_manual
weight_age_coefficients
sbp_age_coefficients
weight_fitted = weight_age_fit.fittedvalues
sbp_fitted = sbp_age_fit.fittedvalues
weight_residual = weight_age_fit.resid
sbp_residual = sbp_age_fit.resid
residual_table = pd.DataFrame({"id": data["id"], "age": z, "weight": x, "sbp": y,
                               "weight_residual": weight_residual,
                               "sbp_residual": sbp_residual})
residual_table
residual_check = residual_table.loc[chosen]
residual_check
# 表3中的3天拟合值来自全部16人的回归直线。另算日龄为3天的7人均数，比较两种估计。
age3_rows = data["age"] == 3
age3_weight = x[age3_rows]
age3_sbp = y[age3_rows]
age3_weight_mean = age3_weight.mean()
age3_sbp_mean = age3_sbp.mean()
age3_raw_means = pd.Series({"weight_mean": age3_weight_mean, "sbp_mean": age3_sbp_mean})
person1 = ids == 1
person1_index = data.index[person1][0]
age3_person1_fitted = pd.Series({"weight_fitted": weight_fitted[person1_index],
                                "sbp_fitted": sbp_fitted[person1_index]})
age3_raw_means
age3_person1_fitted

# %% 问题5：残差散点图
# 对应图3。虚线交点为两个零。1号在右上，10号在左上。所有16人都参与计算。
plt.figure()
plt.scatter(weight_residual, sbp_residual, color="black")
plt.axhline(0, color="grey", ls="--")
plt.axvline(0, color="grey", ls="--")
plt.scatter(weight_residual[chosen], sbp_residual[chosen], color="firebrick")
for i in chosen_rows:
    label = str(ids[i])
    point = (weight_residual[i], sbp_residual[i])
    plt.annotate(label, point, xytext=(5, 4), textcoords="offset points")
plt.xlabel("控制日龄后的体重残差（oz）")
plt.ylabel("控制日龄后的收缩压残差（mmHg）")
plt.title("控制日龄后的残差散点")
plt.show()

# %% 问题6：用两列残差计算偏相关，不直接把普通相关的P当作偏相关P
# 对应式（3）和式（4c）。把同一个人的两个残差相乘，再对16人求和。控制一个变量，自由度为 n−3。
# 表5每一行对应同一名婴儿。两列残差各自平方，再把同一人的两项残差相乘。
ex = weight_residual
ey = sbp_residual
ex2 = ex ** 2
ey2 = ey ** 2
ex_ey = ex * ey
ex_total = ex.sum()
ey_total = ey.sum()
residual_cross_product = ex_ey.sum()
weight_residual_square_sum = ex2.sum()
sbp_residual_square_sum = ey2.sum()
residual_square_product = weight_residual_square_sum * sbp_residual_square_sum
residual_product_table = pd.DataFrame({"id": data["id"], "ex": ex,
                                       "ey": ey, "ex2": ex2, "ey2": ey2,
                                       "ex_ey": ex_ey})
residual_product_totals = pd.Series({"ex_total": ex_total, "ey_total": ey_total,
                                     "ex2_total": weight_residual_square_sum,
                                     "ey2_total": sbp_residual_square_sum,
                                     "ex_ey_total": residual_cross_product})
residual_product_table
residual_product_totals
partial_r_manual = residual_cross_product / np.sqrt(residual_square_product)
partial_r = partial_r_manual
residual_cross_product
weight_residual_square_sum
sbp_residual_square_sum
partial_df = n - 3
partial_t_manual = partial_r * np.sqrt(partial_df / (1 - partial_r ** 2))
partial_t_abs = abs(partial_t_manual)
partial_right_tail = stats.t.sf(partial_t_abs, df=partial_df)
partial_p_manual = 2 * partial_right_tail
partial_manual = pd.Series({"r": partial_r, "t": partial_t_manual,
                            "df": partial_df, "p": partial_p_manual})
partial_manual

# %% 问题7：从回归结果核对相关检验，比较加入体重前后的残差平方和
# 另一种核对方法。用体重与血压、体重与日龄、血压与日龄这三个相关系数也能算出相同的偏相关。
r_xy = pearson_test.statistic
xz_test = stats.pearsonr(x, z)
yz_test = stats.pearsonr(y, z)
r_xz = xz_test.statistic
r_yz = yz_test.statistic
partial_numerator = r_xy - r_xz * r_yz
partial_denominator = np.sqrt((1 - r_xz**2) * (1 - r_yz**2))
partial_formula_check = partial_numerator / partial_denominator
partial_formula_check

# column_stack 把体重和日龄并排放置。加截距后，索引0为截距，1为体重，2为日龄。
predictors = np.column_stack([x, z])
partial_design = sm.add_constant(predictors)
partial_model = sm.OLS(y, partial_design)
partial_test = partial_model.fit()
partial_coefficient_table = pd.DataFrame({"coefficient": partial_test.params,
                                          "t": partial_test.tvalues,
                                          "p": partial_test.pvalues},
                                         index=["intercept", "weight", "age"])
partial_coefficient_table
partial_t_from_ols = partial_test.tvalues[1]
partial_p_from_ols = partial_test.pvalues[1]
partial_lm_check = pd.Series({"t_difference": partial_t_manual - partial_t_from_ols,
                              "p_difference": partial_p_manual - partial_p_from_ols})
partial_lm_check

# 表6与式（4c）。先看加入体重前的平方和，再减去加入体重后的平方和。
ordinary_design = sm.add_constant(x)
ordinary_model = sm.OLS(y, ordinary_design)
ordinary_test = ordinary_model.fit()
ordinary_residual = ordinary_test.resid
# 普通相关以全体收缩压均数为基准，加入体重后估计截距和体重系数。
ordinary_q_before = Syy
ordinary_q_after = np.sum(ordinary_residual ** 2)
ordinary_ss_gain = ordinary_q_before - ordinary_q_after
ordinary_df = n - 2
ordinary_mse = ordinary_q_after / ordinary_df
# 表6普通相关。用表2的离差计算体重斜率和估计标准误。
ordinary_slope = Sxy / Sxx
ordinary_slope_variance = ordinary_mse / Sxx
ordinary_se = np.sqrt(ordinary_slope_variance)
# t 用体重系数除以标准误，F 从加入体重后减少的平方和另算。新增一项，自由度为 1。
ordinary_t = ordinary_slope / ordinary_se
ordinary_F = ordinary_ss_gain / ordinary_mse
ordinary_t_abs = abs(ordinary_t)
ordinary_p = 2 * stats.t.sf(ordinary_t_abs, df=ordinary_df)
# 偏相关先用日龄解释收缩压。保留日龄，再加入体重，新增一个系数。
partial_q_before = sbp_residual_square_sum
partial_fitted = partial_test.fittedvalues
partial_residual = y - partial_fitted
partial_q_after = np.sum(partial_residual ** 2)
partial_ss_gain = partial_q_before - partial_q_after
partial_mse = partial_q_after / partial_df
# 表6偏相关。保留日龄后，用表5两列残差的乘积和与体重残差平方和。
partial_slope = residual_cross_product / weight_residual_square_sum
partial_slope_variance = partial_mse / weight_residual_square_sum
partial_se = np.sqrt(partial_slope_variance)
# t 用体重系数除以标准误，F 从加入体重后减少的平方和另算。新增一项，自由度为 1。
partial_t = partial_slope / partial_se
partial_F = partial_ss_gain / partial_mse
partial_t_abs = abs(partial_t)
partial_p = 2 * stats.t.sf(partial_t_abs, df=partial_df)
test_decomposition = pd.DataFrame({"test": ["普通", "偏相关"],
    "q_before": [ordinary_q_before, partial_q_before],
    "q_after": [ordinary_q_after, partial_q_after],
    "ss_gain": [ordinary_ss_gain, partial_ss_gain],
    "df": [ordinary_df, partial_df], "mse": [ordinary_mse, partial_mse],
    "slope": [ordinary_slope, partial_slope], "se": [ordinary_se, partial_se],
    "F": [ordinary_F, partial_F],
    "t": [ordinary_t, partial_t], "p": [ordinary_p, partial_p]})
test_decomposition
test_decomposition_check = pd.Series({
    "ordinary_F_difference": ordinary_F - ordinary_t**2,
    "partial_F_difference": partial_F - partial_t**2,
    "ordinary_t_difference": ordinary_t - pearson_t_manual,
    "ordinary_p_difference": ordinary_p - pearson_test.pvalue,
    "partial_t_difference": partial_t - partial_t_from_ols,
    "partial_p_difference": partial_p - partial_p_from_ols})
test_decomposition_check

# %% 问题8：把oz换成g，检查相关系数和拟合值是否保持
# 比较同一人的拟合值和不同单位下的体重斜率。拟合值的最大绝对差通常接近0。
weight_g = x * 28.3495
predictors_g = np.column_stack([weight_g, z])
weight_g_design = sm.add_constant(predictors_g)
weight_g_model = sm.OLS(y, weight_g_design)
weight_g_fit = weight_g_model.fit()
weight_g_coefficients = weight_g_fit.params
weight_g_coefficients
original_r_for_unit = pearson_test.statistic
grams_test = stats.pearsonr(weight_g, y)
grams_r_for_unit = grams_test.statistic
fitted_difference = partial_test.fittedvalues - weight_g_fit.fittedvalues
fitted_difference_abs = np.abs(fitted_difference)
fitted_difference_max = np.max(fitted_difference_abs)
unit_check = pd.Series({"r_original": original_r_for_unit,
                        "r_grams": grams_r_for_unit,
                        "fitted_difference": fitted_difference_max})
unit_check
