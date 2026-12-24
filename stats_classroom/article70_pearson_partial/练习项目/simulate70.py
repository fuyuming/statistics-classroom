# 统计课堂70  一元线性回归的蒙特卡洛练习（含截距）
# 先将工作目录设为本脚本所在的练习项目文件夹，再从第一节开始运行。
# %% 第一节：读入表1的16个体重，固定横坐标
import numpy as np
import pandas as pd
from scipy import stats
d = pd.read_csv('infant_bp.csv')
x = d['weight'].to_numpy(dtype=float)
n = len(x)
# 每次模拟都使用这16个体重，收缩压由模型重新生成。B是重复次数。
# 直线估计截距和斜率，误差自由度为16－2＝14。
B = 10000
df_error = n - 2
x_mean = x.mean()
x_deviation = x - x_mean
x_deviation_square = x_deviation ** 2
Sxx = x_deviation_square.sum()

# %% 第二节：重复生成Y并计算斜率、标准误、相关及两种统计量
rng = np.random.default_rng(70)
results = np.empty((B, 7))
for i in range(B):
    # 设总体斜率为0。所有人的收缩压均数都是88，误差标准差设为4 mmHg。
    epsilon = rng.normal(0, 4, n)
    y = 88 + epsilon
    y_mean = y.mean()
    y_deviation = y - y_mean
    y_deviation_square = y_deviation ** 2
    cross_deviation = x_deviation * y_deviation
    Sxy = cross_deviation.sum()
    Syy = y_deviation_square.sum()
    # 用本次16人拟合直线，实测值减去拟合值，得到残差。
    slope = Sxy / Sxx
    intercept = y_mean - slope * x_mean
    fitted = intercept + slope * x
    residual = y - fitted
    residual_square = residual ** 2
    RSS = residual_square.sum()
    # 式（4a）和（4b）。用残差平方和算误差均方，再估计斜率标准误。
    mse = RSS / df_error
    se = np.sqrt(mse / Sxx)
    r = Sxy / np.sqrt(Sxx * Syy)
    # 两条路径分别从线性回归的斜率和相关系数出发，式（4c）中的自由度为14。
    t_slope = slope / se
    t_cor = r * np.sqrt(df_error / (1 - r ** 2))
    # F的分子是回归均方。只增加一项，回归自由度为1。
    gain = Syy - RSS
    F = gain / mse
    t_sq = t_slope ** 2
    results[i] = [slope, se, r, t_slope, t_cor, F, t_sq]
columns = ['slope', 'se', 'r', 't_slope', 't_cor', 'F', 't_sq']
mc = pd.DataFrame(results, columns=columns)
mc_first = mc.iloc[:5].copy()
mc_first

# %% 第三节：检查模拟均值、斜率标准差和恒等关系
F_minus_t_sq = mc['F'] - mc['t_sq']
abs_F_minus_t_sq = F_minus_t_sq.abs()
t_slope_minus_t_cor = mc['t_slope'] - mc['t_cor']
abs_t_slope_minus_t_cor = t_slope_minus_t_cor.abs()
theoretical_sd = 4 / np.sqrt(Sxx)
# 模拟的斜率平均应在0附近，样本标准差应接近理论值。两个最大绝对差应接近0。
mean_slope = mc['slope'].mean()
sd_slope = mc['slope'].std(ddof=1)
max_abs_F_minus_t_sq = abs_F_minus_t_sq.max()
max_abs_t_slope_minus_t_cor = abs_t_slope_minus_t_cor.max()
mc_check = pd.DataFrame({
    "mean_slope": [mean_slope],
    "sd_slope": [sd_slope],
    "theoretical_sd": [theoretical_sd],
    "max_abs_F_minus_t_sq": [max_abs_F_minus_t_sq],
    "max_abs_t_slope_minus_t_cor": [max_abs_t_slope_minus_t_cor]
})
mc_check

# %% 第四节：双侧t与F右尾的拒绝次数和蒙特卡洛标准误
# t检验看左右两尾，F检验只看右尾。临界值按原始精度比较。
# different按每次模拟比较两个判断，不能只比较最后的总次数。
alpha = 0.05
t_critical_two_sided = stats.t.ppf(1 - alpha / 2, df_error)
F_critical_right = stats.f.ppf(1 - alpha, 1, df_error)
t_absolute = mc["t_slope"].abs()
t_two_sided_reject = t_absolute > t_critical_two_sided
F_right_reject = mc['F'] > F_critical_right
different = t_two_sided_reject != F_right_reject
t_proportion = t_two_sided_reject.mean()
F_proportion = F_right_reject.mean()
t_mc_se = np.sqrt(t_proportion * (1 - t_proportion) / B)
F_mc_se = np.sqrt(F_proportion * (1 - F_proportion) / B)
t_two_sided_count = t_two_sided_reject.sum()
F_right_count = F_right_reject.sum()
different_count = different.sum()
mc_reject = pd.DataFrame({
    "t_critical_two_sided": [t_critical_two_sided],
    "F_critical_right": [F_critical_right],
    "t_two_sided_count": [t_two_sided_count],
    "F_right_count": [F_right_count],
    "different_count": [different_count],
    "t_proportion": [t_proportion],
    "F_proportion": [F_proportion],
    "t_mc_se": [t_mc_se],
    "F_mc_se": [F_mc_se]
})
mc_reject
