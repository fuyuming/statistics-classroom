# 统计课堂70：一元线性回归（UTF-8）
# 数据为颜艳、王彤《医学统计学》第5版例9-1表9-1。请在Spyder按 # %% 单元顺序运行。
# 需要 Python 3、NumPy、pandas、matplotlib、statsmodels；本脚本不改写 age.csv。

# %% 问题1：先看完整原表，9个人是否都进入计算？
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm

# 按本机可用字体顺序绘制中文。负号使用常用字符。
plt.rcParams["font.sans-serif"] = ["Hiragino Sans GB", "Microsoft YaHei", "SimHei",
                                    "Noto Sans CJK SC", "Noto Sans CJK JP", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

data = pd.read_csv("age.csv")
raw_table = data.copy()
# 直接查看完整对象，先确认每行是一人、三列依次为编号、年龄和血清总胆固醇。
raw_table
n_rows = len(data)
column_names = list(data.columns)
n_rows
column_names

# %% 问题2：先画9个人的年龄—胆固醇散点图
x = data["x_age_years"].to_numpy(dtype=float)
y = data["y_cholesterol_mmol_L"].to_numpy(dtype=float)
# 横轴是年龄，纵轴是胆固醇；每个点代表一名成年人。从左往右看，9个点大体向右上方分布。
plt.figure()
plt.scatter(x, y, color="black")
plt.xlabel("年龄（岁）")
plt.ylabel("血清总胆固醇（mmol/L）")
plt.title("9名成年人：年龄与血清总胆固醇")
plt.show()

# %% 问题3：逐人计算离差和离差乘积
x_mean = x.mean()
y_mean = y.mean()
# 离差是“个人值−全体均数”；同号离差的乘积为正，给离差乘积和增加一项正数。
x_deviation = x - x_mean
y_deviation = y - y_mean
deviation_product = x_deviation * y_deviation
step_table = pd.DataFrame({"id": data["id"], "age": x, "cholesterol": y,
                           "age_deviation": x_deviation,
                           "cholesterol_deviation": y_deviation,
                           "product": deviation_product})
step_table
# P01的两个离差都为正，乘积约17.44。P08的年龄高于均数，胆固醇低于均数，乘积为负。

# %% 问题4：用 Sxy/Sxx 手算斜率，再由均数点求截距
x_deviation_square = x_deviation ** 2
y_deviation_square = y_deviation ** 2
# Sxx、Syy是两列离差平方和，Sxy是配对离差乘积和。
Sxx = x_deviation_square.sum()
Sxy = deviation_product.sum()
Syy = y_deviation_square.sum()
# 比较正文式（6）。自变量是年龄，所以分母用年龄离差平方和 Sxx。
slope_manual = Sxy / Sxx
intercept_manual = y_mean - slope_manual * x_mean
manual_coefficients = pd.DataFrame({"intercept": [intercept_manual],
                                    "slope": [slope_manual], "x_mean": [x_mean],
                                    "y_mean": [y_mean], "Sxx": [Sxx], "Sxy": [Sxy], "Syy": [Syy]})
manual_coefficients
mean_point_check = pd.Series({"predicted_at_x_mean": intercept_manual + slope_manual * x_mean,
                              "observed_y_mean": y_mean})
mean_point_check
# 把平均年龄代入回归线，应得到平均胆固醇4.148889。这个结果检验直线是否通过均数点。

# %% 问题5：用statsmodels的线性回归函数核验手算系数
design = sm.add_constant(x)
# add_constant加入截距列；OLS拟合 y = 截距 + 斜率×年龄。
model = sm.OLS(y, design)
fit = model.fit()
# Python从0开始编号，系数0对应常数列，系数1对应年龄。
fit_coefficients = fit.params
fit_coefficients
coefficient_check = pd.DataFrame({"manual_intercept": [intercept_manual],
                                  "ols_intercept": [fit_coefficients[0]],
                                  "manual_slope": [slope_manual],
                                  "ols_slope": [fit_coefficients[1]]})
coefficient_check
# 对照两种算法，截距约1.29098，斜率约0.06952 mmol/L 每岁。

# %% 问题6：估计40、41、50岁人群的平均胆固醇，并看41岁这人的纵向残差
ages_to_estimate = np.array([40, 41, 50], dtype=float)
# 新表的第二列必须与原模型自变量排列一致，predict返回条件均数估计。
new_design = sm.add_constant(ages_to_estimate)
estimated_mean = fit.predict(new_design)
age_estimates = pd.DataFrame({"age": ages_to_estimate,
                              "estimated_mean_cholesterol": estimated_mean})
age_estimates
# 第一行是40岁人群均数的估计。用第三行减第一行，得到50岁和40岁两组的估计均数差。
difference_10 = estimated_mean[2] - estimated_mean[0]
difference_10

fitted_value = fit.fittedvalues
residual = fit.resid
# residual=观测值−拟合值；41岁残差就是图中红色竖线的长度和方向。
residual_table = pd.DataFrame({"id": data["id"], "age": x, "observed": y,
                               "fitted": fitted_value, "residual": residual})
residual_table
# .loc 用布尔条件选中年龄为41的那一整行。
is_41 = residual_table["age"] == 41
person_41 = residual_table.loc[is_41]
person_41
# 看 residual 列。4.67 减去约4.1412，得到正残差约0.529 mmol/L。

# %% 问题7：在散点图上加最优直线，并标出41岁个体的纵向残差
plt.figure()
plt.scatter(x, y, color="black")
# 先按年龄排序，让拟合线从左向右画，年龄与拟合值按同一顺序排列。
order = np.argsort(x)
plt.plot(x[order], fitted_value[order], color="steelblue", linewidth=2)
plt.scatter(person_41["age"], person_41["observed"], color="firebrick", zorder=3)
plt.vlines(person_41["age"], person_41["fitted"], person_41["observed"], color="firebrick", linewidth=2)
plt.xlabel("年龄（岁）")
plt.ylabel("血清总胆固醇（mmol/L）")
plt.title("回归线与41岁个体的纵向残差")
plt.show()

# %% 问题8：练习两条候选斜率，比较它们和最优线的RSS
# 各条线都经过均数点，每换一次斜率，截距也要跟着重算。
candidate_slopes = np.array([0.05, 0.09, slope_manual])

candidate_rss = []
# 每次循环只算一条线，用 append 按顺序保存三个残差平方和。
for slope in candidate_slopes:
    candidate_intercept = y_mean - slope * x_mean
    candidate_fitted = candidate_intercept + slope * x
    candidate_residual = y - candidate_fitted
    candidate_squared_residual = candidate_residual ** 2
    candidate_rss_value = candidate_squared_residual.sum()
    candidate_rss.append(candidate_rss_value)
rss_comparison = pd.DataFrame({"slope": candidate_slopes,
                               "RSS": candidate_rss})
rss_comparison
# 看RSS列，哪一行的残差平方和最小？再把第一条线的斜率改成手算斜率，比较并列的两行。
