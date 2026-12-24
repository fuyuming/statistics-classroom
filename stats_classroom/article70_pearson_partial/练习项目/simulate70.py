# 统计课堂70　图4的一元回归模拟（UTF-8）
# 当总体斜率为0时，斜率检验和相关检验的 t 值相同吗？双侧 t 检验和右尾 F 检验会作出相同判断吗？
# 把工作目录设为“练习项目”。本脚本可单独运行，无需先运行主练习。
# Spyder 中逐节运行。在变量浏览器或 IPython 查看结果。需要 NumPy、pandas 和 SciPy。
# 表1取自 Rosner 第8版表11.8。只取原表的16个出生体重，收缩压由模拟生成。

# %% 第一节：读入表1的16个体重，固定横坐标
# 先看原表的 id 和 weight。1号体重135 oz，共16人。每轮模拟都使用相同的16个体重。
import numpy as np
import pandas as pd
from scipy import stats
d = pd.read_csv('infant_bp.csv')
d
weight_column = d['weight']
x = weight_column.to_numpy(dtype=float)
n = len(x)
# n 是一批样本中的婴儿人数，B 是要生成的样本批数。
# 直线估计截距和斜率，误差自由度为16－2＝14。
B = 10000
df_error = n - 2
x_mean = x.mean()
x_deviation = x - x_mean
x_deviation_square = x_deviation ** 2
Sxx = x_deviation_square.sum()
Sxx
df_error
# 核对体重的离差平方和 Sxx＝5273.4375，误差自由度 df_error＝14。

# %% 第二节：重复生成Y并计算斜率、标准误、相关及两种统计量
# 每一轮生成16个收缩压值，拟合一条直线。i 是模拟批次编号，一行保存一批的7项结果。
# 固定随机种子70便于在同一软件中复算。不同软件的随机数序列可以不同。
rng = np.random.default_rng(70)
results = np.empty((B, 7))
for i in range(B):
    # 生成16个独立的正态误差，均数为0，标准差为4 mmHg。加上88后，各体重的收缩压期望相同，总体斜率为0。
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
# iloc 按位置选行。[:5] 取索引0至4，保留前5轮的全部列。
mc_first = mc.iloc[:5]
mc_first
# 看 mc_first 前5行。每行比较 t_slope 与 t_cor，再比较 F 与 t_sq。下一节核对全部10000行。

# %% 第三节：检查模拟均值、斜率标准差和恒等关系
# 这里计算 B 个斜率的样本标准差，方差的分母为 B−1＝9999。std 的 ddof=1 就是减去1。
# 由式（4a）可知，斜率的理论标准差等于误差标准差4除以体重离差平方和的平方根。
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
# 在 mc_check 中对照 sd_slope 和 theoretical_sd，均应接近0.05508。两项最大绝对差可能因浮点舍入略大于0。

# %% 第四节：双侧t与F右尾的拒绝次数和蒙特卡洛标准误
# t检验看左右两尾，F检验只看右尾。临界值按原始精度比较。
# different按每次模拟比较两个判断，不能只比较最后的总次数。
# ppf(1-alpha/2)给双侧t的正侧界值，F的ppf(1-alpha)给右尾界值。
# t 检验两端各留0.025。F 检验右尾留0.05，回归与误差自由度分别为1和14。
# 每轮拒绝记为1，未拒绝记为0。取均值得到拒绝比例，求和得到拒绝次数。
# 将拒绝比例记为 p。√[p(1−p)/B] 估计重复整项模拟时拒绝比例的标准差。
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
# 原例用本软件跑10000次，两种检验各拒绝506次。看 different_count＝0，表示每一轮的判断都一致。
# 练习　把 alpha 改为0.10，只重跑本节。观察两种拒绝比例如何变化，再检查 different_count。
