# 统计课堂72　多元线性回归（UTF-8）
# 用16名婴儿的记录估计同一日龄下体重相差10盎司的平均收缩压差。
# 问题10另用 NHANES 成人教学数据。比较两个模型时使用相同的951人，查看 BMI 的估计、标准误及 VIF。
# 例11.43说明 Rosner 第8版表11.8 的体重在测血压时称量。
# 每行一人，age 为测压日龄（天），
# weight 为测压时体重（oz），sbp 为收缩压（mmHg）。问题1至10在同一会话中依次运行。
# 依赖见 requirements.txt。Spyder 工作目录设为本文件夹，按 # %% 依次运行或整份运行。
# IPython 通常只显示单元末项。在控制台输入注释所指的对象名查看其余结果，不写出文件。

# %% 问题1　表1中同为3日龄且体重相差10盎司的两次比较，平均实测收缩压差多少？
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.outliers_influence import variance_inflation_factor

d = pd.read_csv("infant_bp.csv")
d
n = len(d)
# 输入 d 查看16行原表。iloc 从0开始，首尾位置为0、n−1，first_last 保留全部字段。
first_last = d.iloc[[0, n - 1]]
first_last
gap_oz = d["weight"].iloc[0] - d["weight"].iloc[n - 1]
gap_sbp = d["sbp"].iloc[0] - d["sbp"].iloc[n - 1]
# 两人都在3日龄测压。看 raw_difference 的两项，1号重10 oz，实测收缩压高1 mmHg。
raw_difference = pd.Series({
    "gap_oz": gap_oz,
    "gap_sbp": gap_sbp
})
raw_difference
# 另一组取8号减12号：体重差（oz）与实测收缩压差（mmHg）。
other_gap_oz = d["weight"].iloc[7] - d["weight"].iloc[11]
other_gap_sbp = d["sbp"].iloc[7] - d["sbp"].iloc[11]
# 只平均这两次实测差，得到3.5 mmHg。这里只用4人，问题2的回归仍使用全部16人。
pair_average = (gap_sbp + other_gap_sbp) / 2
other_gap_oz
other_gap_sbp
pair_average

# %% 问题2　图1中哪个系数表示体重每相差1盎司的平均差？
# 左边是收缩压，右边同时放入日龄和体重。加号指定共同斜率，默认估计截距。
# 先看 fit_result 的完整输出。weight 行的系数约0.12558 mmHg/oz，标准误约0.03434。
# 双侧检验的原假设是控制日龄后体重斜率为0。t 约3.657，P 约0.0029。
# ols 先定义模型，fit 求最小二乘估计。summary 的 coef、std err、P>|t| 对应估计、标准误、双侧 P。
model = smf.ols("sbp ~ age + weight", data=d)
fit = model.fit()
fit_result = fit.summary()
fit_result

# %% 问题3　图2中实测差和拟合均值差为什么不同？
# prediction_table 保留16人。拟合值是同一日龄和体重条件下估计的均值，残差为实测减拟合。
fitted_sbp = fit.fittedvalues
residual_sbp = fit.resid
prediction_table = d.assign(fitted_sbp=fitted_sbp, residual_sbp=residual_sbp)
prediction_table
ref_age = d["age"].iloc[0]
ref_weight = d["weight"].iloc[0]
ref_mean = fitted_sbp.iloc[0]
# 看表中1号、16号，拟合均值约88.07、86.81，残差约0.93、1.19 mmHg。
# 再看10号，95 减去约88.30，残差约6.70 mmHg。先核对这条观测，拟合仍使用全部16人。
# 固定1号的日龄和体重，另设一组日龄相同、测压时轻10 oz 的婴儿。
# 第二遍只把 comparison_gap 改为5，重跑问题3和4。predict 在新条件下估计均值。
comparison_gap = 10
target_weight = ref_weight - comparison_gap
target = pd.DataFrame({"age": [ref_age], "weight": [target_weight]})
target_means = fit.predict(target)
target_mean = target_means.iloc[0]
# 看 comparison_mean_difference。主例约1.26 mmHg，5 oz 的变式约0.63 mmHg。
comparison_mean_difference = ref_mean - target_mean
comparison_mean_difference

# %% 问题4　图3中怎样把斜率区间变成相差10盎司时的平均差区间？
# conf_int 默认计算95%区间。先看全部行，再按行名取 weight，列0和1是下限和上限。
ci_all = fit.conf_int()
ci_all
ci_weight = ci_all.loc["weight"]
ci_weight
# 1 oz 时约为0.0514至0.1998 mmHg。差距为正时，两个端点都乘同一个体重差。
# ci_10 保留图3中约0.51至2.00 mmHg 的区间。ci_gap 随问题3的差距变化。
ci_10 = 10 * ci_weight
ci_10
ci_gap = comparison_gap * ci_weight
ci_gap

# %% 问题5　图1的整体 F、决定系数与调整后的决定系数怎样计算？
# 先看表2第一行和第三行。总平方和以收缩压均数88.0625为中心，完整模型还剩79.902。
# 从只含截距到含3个回归参数，新增2个斜率，用去2个自由度。残差自由度为16−3＝13。
response_mean = d["sbp"].mean()
deviations = d["sbp"] - response_mean
squares = deviations ** 2
total_ss = squares.sum()
# ssr 是残差平方和。fvalue 检验日龄与体重的总体斜率是否同时为0。
residual_ss = fit.ssr
overall_F = fit.fvalue
model_df = fit.df_model
residual_df = fit.df_resid
# 分子是两个斜率共同解释的平方和除以2，分母是完整模型的残差平方和除以13。
model_ss = total_ss - residual_ss
model_ms = model_ss / model_df
residual_ms = residual_ss / residual_df
overall_F_recomputed = model_ms / residual_ms
# R² 衡量解释的比例。调整 R² 时，分子和分母都先除以各自的自由度。
# 有截距时，复相关系数等于拟合值与实测值的相关系数，也等于 R² 的非负平方根。
r_squared = model_ss / total_ss
total_ms = total_ss / (n - 1)
adjusted_r_squared = 1 - residual_ms / total_ms
multiple_correlation = fitted_sbp.corr(d["sbp"])
# 看 regression_overview。整体 F 两种算法都约48.08，R² 约0.8809，调整后约0.8626，复相关约0.9386。
regression_overview = pd.Series({
    "total_ss": total_ss,
    "residual_ss": residual_ss,
    "overall_F": overall_F,
    "overall_F_recomputed": overall_F_recomputed,
    "r_squared": r_squared,
    "adjusted_r_squared": adjusted_r_squared,
    "multiple_correlation": multiple_correlation
})
regression_overview

# %% 问题6　图4中只检验体重一项，为什么可以用 t² 核对？
# 用同样16人，保留日龄，只增加体重。新增1项，残差自由度由14降为13。
# 原假设为控制日龄后体重斜率为0。看新增项的 F 和右尾概率，再对照问题2的双侧检验。
# anova_lm 的两个模型按从简到繁排列。完整表的第二行索引为1。
age_model = smf.ols("sbp ~ age", data=d)
fit_age = age_model.fit()
added_weight = sm.stats.anova_lm(fit_age, fit)
added_weight
partial_F = added_weight.loc[1, "F"]
partial_p = added_weight.loc[1, "Pr(>F)"]
age_ss = fit_age.ssr
weight_coefficient = fit.params["weight"]
weight_t = fit.tvalues["weight"]
# 看 test_decomposition。减少约82.219，除以完整模型的残差均方，得到13.377，P 约0.0029。
gain = age_ss - residual_ss
partial_F_recomputed = gain / residual_ms
weight_t_squared = weight_t**2
test_decomposition = pd.Series({
    "gain": gain,
    "partial_F": partial_F,
    "partial_F_recomputed": partial_F_recomputed,
    "weight_t_squared": weight_t_squared,
    "partial_p": partial_p
})
test_decomposition

# %% 问题7　偏相关与体重斜率的分母各是什么？
# 收缩压对日龄的回归已在问题6拟合。再让测压时体重对日龄回归，保留同一人的两项残差。
# 两个回归都含截距，每一列残差的均值都为0，残差本身就是相对于该列均值的离差。
weight_model = smf.ols("weight ~ age", data=d)
weight_fit = weight_model.fit()
ex = weight_fit.resid
ey = fit_age.resid
partial_residual_table = pd.DataFrame({"id": d["id"], "ex": ex, "ey": ey})
partial_residual_table
partial_correlation = ex.corr(ey)
products = ex * ey
squares_x = ex ** 2
partial_crossproduct = products.sum()
partial_weight_ss = squares_x.sum()
# 看 partial_residual_table 的1号。ex 约15.35 oz，ey 约2.86 mmHg。
# 斜率分母只用 ex 平方和，相关系数分母还用 ey 平方和（即问题6的 age_ss）。
# 两列乘积和约654.70，ex 平方和约5213.26。核对模型输出与残差算法。
partial_slope = partial_crossproduct / partial_weight_ss
corr_denominator = np.sqrt(partial_weight_ss * age_ss)
residual_r = partial_crossproduct / corr_denominator
# 同一减少量82.219，除以日龄模型剩余的162.121得到偏 R²，除以总平方和670.9375得到 R² 增量。
# 看 partial_results。无单位的偏相关约0.7121，斜率约0.12558 mmHg/oz，偏 R² 约0.5071，R² 增量约0.1225。
partial_r_squared = gain / age_ss
r_squared_increment = gain / total_ss
partial_results = pd.Series({
    "partial_correlation": partial_correlation,
    "residual_r": residual_r,
    "weight_coefficient": weight_coefficient,
    "partial_slope": partial_slope,
    "partial_r_squared": partial_r_squared,
    "r_squared_increment": r_squared_increment
})
partial_results

# %% 问题8　把盎司改成克，同一体重差对应的平均收缩压差会改变吗？
# 另存一张表。用1盎司约等于28.3495克换算全部体重，日龄和收缩压不变。
# 看 fit_grams_summary 的 weight_g 行，斜率改为每克约0.00443 mmHg。
d_grams = d.copy()
d_grams["weight_g"] = d["weight"] * 28.3495
model_grams = smf.ols("sbp ~ age + weight_g", data=d_grams)
fit_grams = model_grams.fit()
fit_grams_summary = fit_grams.summary()
fit_grams_summary
weight_g_slope = fit_grams.params["weight_g"]
# 别忘了把比较差距也换成克。10 oz 约为283.495 g。看 unit_check，最后两个均值差应相同。
# 改用克后，系数会缩小，实际比较的两种体重不变，估计的收缩压差也不变。
expected_g_slope = weight_coefficient / 28.3495
gap_g = comparison_gap * 28.3495
mean_difference_g = gap_g * weight_g_slope
unit_check = pd.Series({
    "weight_g_slope": weight_g_slope,
    "expected_g_slope": expected_g_slope,
    "gap_g": gap_g,
    "comparison_mean_difference": comparison_mean_difference,
    "mean_difference_g": mean_difference_g
})
unit_check

# %% 问题9　婴儿体重与日龄的相关和VIF怎样核对？
# 保留问题2的 fit。先读两条系数行，再取日龄系数的95%区间。
# summary2 的 tables[1] 是第二张表，按 age、weight 行名取出估计值、标准误和双侧 P。
fit_summary_table = fit.summary2()
coefficient_table = fit_summary_table.tables[1]
age_row = coefficient_table.loc["age"]
weight_row = coefficient_table.loc["weight"]
age_b = age_row["Coef."]
age_se = age_row["Std.Err."]
age_p = age_row["P>|t|"]
weight_b = weight_row["Coef."]
weight_se = weight_row["Std.Err."]
weight_p = weight_row["P>|t|"]
fit_ci = fit.conf_int()
age_ci = fit_ci.loc["age"]
age_lo = age_ci.iloc[0]
age_hi = age_ci.iloc[1]
# 图1的 age 和 weight 两行检验不同的斜率。age 的区间约4.42至7.36 mmHg，比较体重相同、日龄差1天的婴儿。
# 图5只看两个自变量。相关约0.1068，两个方向的辅助回归都有 R²＝r²，所以两项 VIF 都约1.012。
infant_r = d["age"].corr(d["weight"])
# 取问题2的设计矩阵，保留截距。列号0、1、2依次为截距、日龄、体重，VIF 只读两个斜率。
infant_x = fit.model.exog
infant_vif_age = variance_inflation_factor(infant_x, 1)
infant_vif_weight = variance_inflation_factor(infant_x, 2)
infant_vif_table = pd.Series({
    "age": infant_vif_age,
    "weight": infant_vif_weight
})
infant_vif_table
infant_vif = infant_vif_table["weight"]
infant_r_squared = infant_r ** 2
infant_vif_formula = 1 / (1 - infant_r_squared)
age_row
weight_row
age_lo
age_hi
infant_r
infant_vif
infant_vif_formula

# %% 问题10　年龄和身高相同，比较 BMI 时是否还要固定体重？
# 成人表来自 NHANES 2017–2018 教学子样本，1000人。age 用岁，weight 用 kg，height 用 cm。
# bmi 用 kg/m²，sbp 为第2、3次收缩压的平均值（mmHg）。查看 adult_head 的前6行，原表保留在 adult_raw。
adult_raw = pd.read_csv("adult_bp.csv")
adult_head = adult_raw.head(6)
adult_head
adult_present = adult_raw.notna()
# axis=1 沿每行检查5列。全部有值才取 True，两个模型使用相同的行。
adult_ok = adult_present.all(axis=1)
adult = adult_raw.loc[adult_ok]
n_adult = len(adult)
n_adult
# 两次都用5列均完整的951人，无权重，仅用于演示。先拟合图6，再拟合图7，只有后者允许体重不同。
# 看 adult_full_summary 和 adult_reduced_summary 的 bmi 行。图6中系数约−0.509，图7约0.529。
adult_full_model = smf.ols("sbp ~ age + weight + bmi + height", data=adult)
adult_full = adult_full_model.fit()
adult_reduced_model = smf.ols("sbp ~ age + bmi + height", data=adult)
adult_reduced = adult_reduced_model.fit()
adult_full_summary = adult_full.summary()
adult_reduced_summary = adult_reduced.summary()
adult_full_summary
adult_reduced_summary
adult_full_summary_table = adult_full.summary2()
adult_reduced_summary_table = adult_reduced.summary2()
adult_full_coefficient_table = adult_full_summary_table.tables[1]
adult_reduced_coefficient_table = adult_reduced_summary_table.tables[1]
bmi_full_b = adult_full_coefficient_table.loc["bmi", "Coef."]
bmi_full_se = adult_full_coefficient_table.loc["bmi", "Std.Err."]
bmi_full_p = adult_full_coefficient_table.loc["bmi", "P>|t|"]
bmi_reduced_b = adult_reduced_coefficient_table.loc["bmi", "Coef."]
bmi_reduced_se = adult_reduced_coefficient_table.loc["bmi", "Std.Err."]
bmi_reduced_p = adult_reduced_coefficient_table.loc["bmi", "P>|t|"]
# exog 含截距，列号从0开始。图6的列1至4为年龄、体重、BMI、身高。图7的列1至3为年龄、BMI、身高。
adult_full_x = adult_full.model.exog
adult_reduced_x = adult_reduced.model.exog
adult_full_vif_age = variance_inflation_factor(adult_full_x, 1)
adult_full_vif_weight = variance_inflation_factor(adult_full_x, 2)
adult_full_vif_bmi = variance_inflation_factor(adult_full_x, 3)
adult_full_vif_height = variance_inflation_factor(adult_full_x, 4)
adult_full_vif = pd.Series({
    "age": adult_full_vif_age,
    "weight": adult_full_vif_weight,
    "bmi": adult_full_vif_bmi,
    "height": adult_full_vif_height
})
adult_full_vif
adult_reduced_vif_age = variance_inflation_factor(adult_reduced_x, 1)
adult_reduced_vif_bmi = variance_inflation_factor(adult_reduced_x, 2)
adult_reduced_vif_height = variance_inflation_factor(adult_reduced_x, 3)
adult_reduced_vif = pd.Series({
    "age": adult_reduced_vif_age,
    "bmi": adult_reduced_vif_bmi,
    "height": adult_reduced_vif_height
})
adult_reduced_vif
bmi_full_vif = adult_full_vif["bmi"]
bmi_reduced_vif = adult_reduced_vif["bmi"]
weight_full_vif = adult_full_vif["weight"]
# 表3中，BMI 的标准误从约0.578降到0.069，VIF 从约69.93降到1.0003。
# 身高和体重固定时，几乎无法单独比较 BMI。保留哪些变量取决于研究问题，不能为了减小 P 值去掉一项。
bmi_full_b
bmi_full_se
bmi_full_p
bmi_full_vif
bmi_reduced_b
bmi_reduced_se
bmi_reduced_p
bmi_reduced_vif
weight_full_vif
