# 统计课堂70　Pearson 相关与偏相关（UTF-8）
# 同一批婴儿，控制测压日龄后，出生体重与收缩压的相关系数为什么从0.44升到了0.71？
# 原始资料见 Rosner 第8版表11.8。把工作目录设为解压后的“练习项目”，确认其中有 infant_bp.csv。
# 在 Spyder 的同一控制台中按问题1至8顺序运行各节。所需包见 requirements.txt。
# 在变量浏览器双击表名，或在 IPython 输入对象名回车。每节末尾只显示最后一个结果时也可这样查。

# %% 问题1：读表1，核对16名婴儿的记录
# 每行代表一名婴儿。用 id 核对1号，age 是测压日龄3天，weight 是出生体重135 oz，sbp 是收缩压89 mmHg。
# 下文的 x、y、z 分别取 weight、sbp、age 三列。id 只用于找人。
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
# 选出一整列后，用 to_numpy 转成数值数组。三列沿用同一行序，体重和收缩压才能一一配对。
x_column = data["weight"]
y_column = data["sbp"]
z_column = data["age"]
x = x_column.to_numpy(dtype=float)
y = y_column.to_numpy(dtype=float)
z = z_column.to_numpy(dtype=float)
raw_table

# %% 问题2：在体重与收缩压散点图上找1号和10号
# 图1的每个点代表一人。竖线是体重均数，横线是收缩压均数。红点只作标记，仍用16人计算。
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
# i 依次取两人的行索引。标签取 ids[i]，把编号标在相应的点旁。
plt.scatter(x[chosen], y[chosen], color="firebrick")
for i in chosen_rows:
    label = str(ids[i])
    plt.annotate(label, (x[i], y[i]), xytext=(5, 4), textcoords="offset points")
plt.xlabel("出生体重（oz）")
plt.ylabel("收缩压（mmHg）")
plt.title("出生体重与收缩压")
plt.show()

# 1号在右上方，体重和收缩压都高于均数。10号在左上方，两项离差的符号相反。

# %% 问题3：从协方差算 Pearson r，检验总体相关系数是否为0
# 3.1　表2先算每个人的离差。用实测值减去16人的均数，再把同一个人的两个离差相乘。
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
# 在 xy_deviation_table 中看 dx_dy 列。1号约为13.77，10号约为−210.29。
# 将 dx_squared、dy_squared、dx_dy 三列各自相加，依次得到 Sxx、Syy、Sxy。
Sxx = x_deviation_square.sum()
Syy = y_deviation_square.sum()
Sxy = deviation_product.sum()
Sxx
Syy
Sxy

# 3.2　式（1b）先用样本协方差除以两个样本标准差的乘积。
# 每列离差的和都为0。算样本方差和样本协方差，用 n−1 作分母，本例是15。
sample_df = n - 1
sample_cov_xy = Sxy / sample_df
sample_var_x = Sxx / sample_df
sample_var_y = Syy / sample_df
sample_sd_x = np.sqrt(sample_var_x)
sample_sd_y = np.sqrt(sample_var_y)
sd_product = sample_sd_x * sample_sd_y
r_from_cov = sample_cov_xy / sd_product
sample_cov_xy
sample_sd_x
sample_sd_y
r_from_cov
# 原表得到样本协方差55.3125 oz·mmHg。两个标准差约为18.75 oz、6.688 mmHg，单位在相除时抵消。
# 分母中两个根号各带一个 1/√(n−1)，相乘后与分子的 1/(n−1) 约去。用式（1c）再算一次。
raw_square_product = Sxx * Syy
raw_denominator = np.sqrt(raw_square_product)
pearson_r_manual = Sxy / raw_denominator
pearson_r_manual
# 对照 r_from_cov。两种算法都得到约0.4411。这16人中，出生体重较大的婴儿，收缩压也倾向于较高。
pearson_r = pearson_r_manual

# 3.3　检验总体相关系数是否为0。相应的一元回归估计截距和体重系数，检验自由度为 n−2＝14。
pearson_df = n - 2
pearson_t_manual = pearson_r * np.sqrt(pearson_df / (1 - pearson_r ** 2))
pearson_t_abs = abs(pearson_t_manual)
# sf 取绝对值右边的尾概率，双侧 P 为它的两倍。
pearson_right_tail = stats.t.sf(pearson_t_abs, df=pearson_df)
pearson_p_manual = 2 * pearson_right_tail
pearson_manual = pd.Series({"r": pearson_r, "t": pearson_t_manual,
                            "df": pearson_df, "p": pearson_p_manual})

# SciPy 的 pearsonr 默认做双侧检验。看 pearson_test 的 statistic 和 pvalue，对照 pearson_manual 的 r 和 p。
pearson_test = stats.pearsonr(x, y)
pearson_test
# 原表双侧 P 约为0.0872。在0.05水平上，证据不足以认定总体存在线性相关。

# 3.4　用 Fisher 变换估计总体相关系数的区间。arctanh 把 r 变到 z 尺度，tanh 再变回去。
# 这里的 1/√(n−3) 是 z 的近似标准误。上面检验 r 用的自由度仍是14。
pearson_fisher_z = np.arctanh(pearson_r)
pearson_fisher_se = 1 / np.sqrt(n - 3)
# 95% 双侧区间每尾留 2.5%。在 Fisher z 尺度上算上下限，再变回 r。
pearson_fisher_critical = stats.norm.ppf(0.975)
directions = np.array([-1, 1])
z_limits = pearson_fisher_z + directions * pearson_fisher_critical * pearson_fisher_se
pearson_fisher_interval = np.tanh(z_limits)
pearson_fisher_interval
# pearson_fisher_interval 依次给下限、上限。近似95%置信区间为 −0.070 至 0.769，包含0。
pearson_manual

# %% 问题4：分别用日龄拟合体重和收缩压，查看残差
# 4.1　本例各测压日龄组的平均出生体重也有差异。用日龄分别拟合两列，扣去各自与日龄有关的直线趋势。
# add_constant 增加截距列。OLS 用最小二乘法，fit 估计系数。
weight_age_design = sm.add_constant(z)
weight_age_model = sm.OLS(x, weight_age_design)
weight_age_fit = weight_age_model.fit()
sbp_age_design = sm.add_constant(z)
sbp_age_model = sm.OLS(y, sbp_age_design)
sbp_age_fit = sbp_age_model.fit()
# params 的索引0是截距，索引1是日龄斜率。先核对两条拟合直线的全部系数。
weight_age_coefficients = weight_age_fit.params
sbp_age_coefficients = sbp_age_fit.params
weight_age_coefficients
sbp_age_coefficients

# 4.2　从表4复算式（2）。日龄的离差平方和 Szz 是13.4375，分别用 Szx、Szy 作分子。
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
# 在 age_line_manual 里逐行比较 manual 和 fit 的两组系数。日龄斜率分别约为2.1163 oz/天和6.1535 mmHg/天。

# 4.3　对照图2。每一列的残差都是实测值减去此人测压日龄对应的拟合值。
weight_fitted = weight_age_fit.fittedvalues
sbp_fitted = sbp_age_fit.fittedvalues
weight_residual = weight_age_fit.resid
sbp_residual = sbp_age_fit.resid
residual_table = pd.DataFrame({"id": data["id"], "age": z, "weight": x, "sbp": y,
                               "weight_fitted": weight_fitted, "sbp_fitted": sbp_fitted,
                               "weight_residual": weight_residual,
                               "sbp_residual": sbp_residual})
residual_table
# loc 用问题2的 chosen 选中1号和10号两行，列全部保留。
residual_check = residual_table.loc[chosen]
residual_check
# 看 residual_check 中1号的 weight_fitted 和 sbp_fitted。135−119.6512＝15.3488 oz，89−86.1395＝2.8605 mmHg。
# 表3中1号的体重离差是135−120.3125＝14.6875 oz。两次相减用的基准不同。

# 4.4　比较3天组7人的均数和16人拟合的直线在第3天的值。age3_rows 只选测压日龄为3天的记录。
age3_rows = data["age"] == 3
age3_weight = x[age3_rows]
age3_sbp = y[age3_rows]
age3_weight_mean = age3_weight.mean()
age3_sbp_mean = age3_sbp.mean()
age3_raw_means = pd.Series({"weight_mean": age3_weight_mean, "sbp_mean": age3_sbp_mean})
person1 = ids == 1
# 按 id 找出1号，再取这一行的索引。Python 从0开始编号。
person1_rows = data.index[person1]
person1_index = person1_rows[0]
age3_person1_fitted = pd.Series({"weight_fitted": weight_fitted[person1_index],
                                "sbp_fitted": sbp_fitted[person1_index]})
age3_raw_means
age3_person1_fitted
# 控制台输入 residual_check 可查看标出的两人。节末保留这张表供直接对照图2。
residual_check

# age3_raw_means 为120 oz、86 mmHg。算残差时用 age3_person1_fitted 中的两个拟合值。

# %% 问题5：残差散点图
# 图3每个点仍是同一名婴儿。横轴是体重残差，纵轴是收缩压残差。虚线交点是两个零。
# 看问题4的 residual_check。1号的两个残差都为正，在右上方。10号的体重残差为负、收缩压残差为正，在左上方。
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

# %% 问题6：用两列残差求偏相关，解释为什么从0.44升到0.71
# 6.1　两次回归都含截距，每列残差的均数都为0。计算残差之间的相关时，式（1b）中的离差就等于残差本身。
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
# 在 residual_product_totals 中核对表5合计行。ex2_total 和 ey2_total 约为5213.2558和162.1209。
# 将两者相乘再开平方，得分母约919.3356。分子用 ex_ey_total，约654.6977。
residual_denominator = np.sqrt(residual_square_product)
partial_r_manual = residual_cross_product / residual_denominator
partial_r = partial_r_manual
partial_r

# 6.2　对照问题3。分子用两次的乘积和相除，分母用两次的平方和乘积开方后相除。
numerator_kept = residual_cross_product / Sxy
denominator_kept = residual_denominator / raw_denominator
numerator_kept
denominator_kept
# 本例分子保留约79%，分母只保留约49%，所以比值升到约0.7121。


# 对照正文中体重同为120 oz的4人。先从16人中选出这4行，再分别求实测值和残差的极差。
# 这里沿用16人拟合的直线。计算全样本的偏相关时仍用全部16人。
same_weight = x == 120
raw_at_120 = y[same_weight]
raw_max = raw_at_120.max()
raw_min = raw_at_120.min()
raw_range_120 = raw_max - raw_min
resid_at_120 = ey[same_weight]
resid_max = resid_at_120.max()
resid_min = resid_at_120.min()
resid_range_120 = resid_max - resid_min
raw_range_120
resid_range_120
# 原表四人的收缩压极差为16 mmHg，扣除日龄趋势后，残差极差约为2.46 mmHg。

# 6.3　检验总体偏相关系数是否为0。截距、日龄和体重各占一个自由度，故用 n−3＝13。
# 直接对残差调用普通相关检验会按 n−2 计算 P 值。这里用式（4c）和13个自由度计算双侧 P 值。
partial_df = n - 3
partial_t_manual = partial_r * np.sqrt(partial_df / (1 - partial_r ** 2))
partial_t_abs = abs(partial_t_manual)
partial_right_tail = stats.t.sf(partial_t_abs, df=partial_df)
partial_p_manual = 2 * partial_right_tail
partial_manual = pd.Series({"r": partial_r, "t": partial_t_manual,
                            "df": partial_df, "p": partial_p_manual})
partial_manual

# 看 partial_manual 的 r、df 和 p。原表双侧 P 约为0.0029，支持控制测压日龄后出生体重与收缩压呈正相关。

# %% 问题7：用回归核对偏相关检验，读懂表6的两个 F 值
# 7.1　先用三个普通相关系数复算偏相关。下标 xy、xz、yz 分别表示体重与收缩压、体重与日龄、收缩压与日龄。
r_xy = pearson_test.statistic
xz_test = stats.pearsonr(x, z)
yz_test = stats.pearsonr(y, z)
xz_test
yz_test
# statistic 取两列的样本相关系数。这里仅用系数复算，不合并各自的 P 值。
r_xz = xz_test.statistic
r_yz = yz_test.statistic
partial_numerator = r_xy - r_xz * r_yz
partial_denominator = np.sqrt((1 - r_xz**2) * (1 - r_yz**2))
partial_formula_check = partial_numerator / partial_denominator
partial_formula_check
# partial_formula_check 应与问题6的 partial_r 相同，本例约为0.7121。

# 7.2　保留日龄，单独检验体重系数。读体重这一行，模型整体的 F 同时检验体重和日龄两项。

# column_stack 把体重和日龄并排放置。加截距后，索引0为截距，1为体重，2为日龄。
predictors = np.column_stack([x, z])
partial_design = sm.add_constant(predictors)
partial_model = sm.OLS(y, partial_design)
partial_test = partial_model.fit()
# 在控制台输入 partial_summary 看完整回归结果。x1 代表体重，x2 代表日龄。
partial_summary = partial_test.summary()
partial_summary
# 将各行改标为变量名。核对 weight 行的 t 和 p，再用索引1取出体重这一行。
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

# 原表体重的 t 约为3.6575，双侧 P 约为0.0029。partial_lm_check 给出与问题6手算结果的差，应接近0。

# 7.3　表6的普通相关列。比较只含截距的模型和加入体重的模型。
ordinary_design = sm.add_constant(x)
ordinary_model = sm.OLS(y, ordinary_design)
ordinary_test = ordinary_model.fit()
ordinary_residual = ordinary_test.resid
# 普通相关以全体收缩压均数为基准，加入体重后估计截距和体重系数。
ordinary_q_before = Syy
ordinary_residual_sq = ordinary_residual ** 2
ordinary_q_after = np.sum(ordinary_residual_sq)
ordinary_ss_gain = ordinary_q_before - ordinary_q_after
ordinary_df = n - 2
ordinary_mse = ordinary_q_after / ordinary_df
# 表6普通相关。用表2的离差计算体重斜率和估计标准误。
ordinary_slope = Sxy / Sxx
ordinary_slope_variance = ordinary_mse / Sxx
ordinary_se = np.sqrt(ordinary_slope_variance)
# 只加一个体重系数，分子自由度为1。F 用减少的平方和除以误差均方，t 用体重系数除以标准误。
ordinary_t = ordinary_slope / ordinary_se
ordinary_F = ordinary_ss_gain / ordinary_mse
ordinary_t_abs = abs(ordinary_t)
ordinary_right_tail = stats.t.sf(ordinary_t_abs, df=ordinary_df)
ordinary_p = 2 * ordinary_right_tail

# 7.4　表6的偏相关列。先保留日龄，再加入体重。起点是表5中收缩压残差的平方和约162.1209。
partial_q_before = sbp_residual_square_sum
partial_fitted = partial_test.fittedvalues
partial_residual = y - partial_fitted
partial_residual_sq = partial_residual ** 2
partial_q_after = np.sum(partial_residual_sq)
partial_ss_gain = partial_q_before - partial_q_after
partial_mse = partial_q_after / partial_df
# 表6偏相关。保留日龄后，用表5两列残差的乘积和与体重残差平方和。
partial_slope = residual_cross_product / weight_residual_square_sum
partial_slope_variance = partial_mse / weight_residual_square_sum
partial_se = np.sqrt(partial_slope_variance)
# 这里检验在已知日龄后，体重能否进一步解释收缩压的变异。分母用含日龄和体重的模型误差均方。
partial_t = partial_slope / partial_se
partial_F = partial_ss_gain / partial_mse
partial_t_abs = abs(partial_t)
partial_right_tail = stats.t.sf(partial_t_abs, df=partial_df)
partial_p = 2 * partial_right_tail

# 7.5　把表6的两列排成两行。先看 q_before 和 q_after，再看减少的平方和 ss_gain。
# 普通相关行用 130.5375 ÷ 38.6000 得 F≈3.3818。偏相关行用 82.2191 ÷ 6.1463 得体重的部分 F≈13.3770。
test_decomposition = pd.DataFrame({"test": ["普通", "偏相关"],
    "q_before": [ordinary_q_before, partial_q_before],
    "q_after": [ordinary_q_after, partial_q_after],
    "ss_gain": [ordinary_ss_gain, partial_ss_gain],
    "df": [ordinary_df, partial_df], "mse": [ordinary_mse, partial_mse],
    "slope": [ordinary_slope, partial_slope], "se": [ordinary_se, partial_se],
    "F": [ordinary_F, partial_F],
    "t": [ordinary_t, partial_t], "p": [ordinary_p, partial_p]})

# 每行只添加体重一个系数，所以同一行 F 应等于 t 的平方。下面各项差值应接近0，微小非零值可来自舍入。
test_decomposition_check = pd.Series({
    "ordinary_F_difference": ordinary_F - ordinary_t**2,
    "partial_F_difference": partial_F - partial_t**2,
    "ordinary_t_difference": ordinary_t - pearson_t_manual,
    "ordinary_p_difference": ordinary_p - pearson_test.pvalue,
    "partial_t_difference": partial_t - partial_t_from_ols,
    "partial_p_difference": partial_p - partial_p_from_ols})
test_decomposition_check
# 在变量浏览器打开 test_decomposition 查看全部列。要检查具体误差，打开 test_decomposition_check。
test_decomposition

# %% 问题8：把出生体重由盎司换成克，比较斜率、相关系数和拟合值
# 沿用问题7含日龄的模型。1 oz 约为28.3495 g。看 weight_g_coefficients 的体重项，与 partial_slope 比较。
weight_g = x * 28.3495
predictors_g = np.column_stack([weight_g, z])
weight_g_design = sm.add_constant(predictors_g)
weight_g_model = sm.OLS(y, weight_g_design)
weight_g_fit = weight_g_model.fit()
# 顺序仍为截距、体重、日龄。索引1对应每增加1 g 时收缩压拟合均数的变化。
weight_g_coefficients = weight_g_fit.params
weight_g_coefficients
# 换算后体重系数约为原来的 1/28.3495。再比较两种单位下的普通相关及每个人的拟合值。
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
# 看 unit_check。r_original 与 r_grams 应相同，fitted_difference 是16人拟合值之差的最大绝对值，应接近0。
# 练习　把本节的换算系数改为0.0283495，再运行问题8。此时体重单位为 kg，每千克对应的斜率是每克的多少倍？
