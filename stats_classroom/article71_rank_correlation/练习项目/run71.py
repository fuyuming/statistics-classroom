# 统计课堂71 Spearman与Kendall秩相关（UTF-8）
# 在 Spyder/IPython 中按问题1至问题8逐节运行。工作目录设为本文件所在练习项目。
# 需要 numpy、pandas、scipy、matplotlib。结果直接查看命名对象，每节沿用前面算好的对象。
# 从数值到秩，再从单个人到不同人的配对，复算正文图1、表1至表3与式（1）至（4）。
# age.csv 来自颜艳等《医学统计学》第5版表9-1，apgar.csv 来自 Rosner 第8版表11.15。
# 三幅散点图在绘图窗口中查看。表格和系数保留在当前会话，直接输入相应对象名即可查看。

# %% 问题1　每一步翻倍，原值、对数与秩各给出什么结果？
from itertools import permutations
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

# 与图1对照。X 从0到15，growth_base 是相邻两行 Y 的倍数。第二遍可将2改为3，只重跑问题1。
curve_x = np.arange(16, dtype=float)
growth_base = 2
curve_y = growth_base ** curve_x
curve_raw = pd.DataFrame({"x": curve_x, "y": curve_y})
curve_raw
# 三个函数都返回系数和检验结果。这里只读 statistic，人工构造的16个点只用来作图和比较系数。
curve_pearson_result = stats.pearsonr(curve_x, curve_y)
curve_r = curve_pearson_result.statistic
curve_spearman_result = stats.spearmanr(curve_x, curve_y)
curve_rs = curve_spearman_result.statistic
curve_kendall_result = stats.kendalltau(curve_x, curve_y)
curve_tau = curve_kendall_result.statistic
curve_log2_y = np.log2(curve_y)
log_result = stats.pearsonr(curve_x, curve_log2_y)
log_r = log_result.statistic
# 查看 curve_coefficients。原值的 Pearson 约0.6774，另外三项都为1。取对数改变距离，保留次序。
curve_coefficients = pd.Series({"curve_r": curve_r, "curve_rs": curve_rs,
                                "curve_tau": curve_tau, "log_r": log_r})
plt.figure()
plt.scatter(curve_x, curve_y)
plt.xlabel("x")
plt.ylabel("y")
plt.title("Exponential curve: raw values")
plt.show()
# log2 把倍数变成相同的增量，第二张图的点在一条直线上。
plt.figure()
plt.scatter(curve_x, curve_log2_y)
plt.xlabel("x")
plt.ylabel("log2(y)")
plt.title("Log2-transformed curve")
plt.show()

# 图1下图以7.5为对称轴。fold_coefficients 的三项均为0或接近机器舍入误差，散点仍有明确规律。
fold_y = (curve_x - 7.5) ** 2
fold_raw = pd.DataFrame({"x": curve_x, "y": fold_y})
fold_raw
fold_pearson_result = stats.pearsonr(curve_x, fold_y)
fold_r = fold_pearson_result.statistic
fold_spearman_result = stats.spearmanr(curve_x, fold_y)
fold_rs = fold_spearman_result.statistic

fold_kendall_result = stats.kendalltau(curve_x, fold_y)
fold_tau = fold_kendall_result.statistic
fold_coefficients = pd.Series({"fold_r": fold_r, "fold_rs": fold_rs,
                               "fold_tau": fold_tau})
fold_coefficients
plt.figure()
plt.scatter(curve_x, fold_y)
plt.xlabel("x")
plt.ylabel("(x - 7.5)^2")
plt.title("Fold-back curve")
plt.show()
curve_coefficients

# %% 问题2　表1中哪两个人的名次换了？
# age.csv 每行1人。P03 是表1的3号。原始两列是年龄（岁）和血清总胆固醇（mmol/L）。
# 检查 age_ranks 的两列秩。P03 的 x_rank、y_rank 分别是5、6，P08 分别是6、5。
age_data = pd.read_csv("age.csv")
age_raw = age_data.copy()
# 运行整个单元后可在控制台输入 age_raw，核对列名和9人的原始顺序。
age_raw
age_n = len(age_data)
age_x_column = age_data["x_age_years"]
age_x = age_x_column.to_numpy(dtype=float)
age_y_column = age_data["y_cholesterol_mmol_L"]
age_y = age_y_column.to_numpy(dtype=float)
# rankdata 从小到大编秩，average 让同分的人平分所占名次。本例两列都无并列。
age_x_rank = stats.rankdata(age_x, method="average")
age_y_rank = stats.rankdata(age_y, method="average")
# x_rank 和 y_rank 是年龄秩 X、胆固醇秩 Y，保留每个人的两列秩配对。
age_ranks = pd.DataFrame({"id": age_data["id"], "x_age_years": age_x,
                          "x_rank": age_x_rank,
                          "y_cholesterol_mmol_L": age_y, "y_rank": age_y_rank})
age_ranks = age_ranks.sort_values("x_age_years")
# 两列各自平均秩。sort_values 只改变展示，id 保持同一人的配对关系。
age_sorted_index = age_ranks.index
# pandas 读取时的原始行号从0开始。按这些行号同步重排两列，不能分别重排读数。
age_sorted_x = age_x[age_sorted_index]
age_sorted_y = age_y[age_sorted_index]
age_id_column = age_ranks["id"]
age_sorted_id = age_id_column.to_numpy()
age_ranks

# %% 问题3　对两列秩算 Pearson，和对原值算 Spearman 一样吗？
# 式（1）要用两列秩的离差。先各减均秩5，再逐人求平方与乘积。
age_rank_x_mean = age_x_rank.mean()
age_rank_y_mean = age_y_rank.mean()
age_rank_x_deviation = age_x_rank - age_rank_x_mean
age_rank_y_deviation = age_y_rank - age_rank_y_mean
age_rank_x_square = age_rank_x_deviation ** 2
age_rank_y_square = age_rank_y_deviation ** 2
age_rank_product = age_rank_x_deviation * age_rank_y_deviation
# age_Sxx 和 age_Syy 是两列秩的离差平方和，都为60。age_Sxy 是两列秩的离差乘积和，为59。
age_Sxx = age_rank_x_square.sum()
age_Syy = age_rank_y_square.sum()
age_Sxy = age_rank_product.sum()
age_square_product = age_Sxx * age_Syy
age_denominator = np.sqrt(age_square_product)
age_rs = age_Sxy / age_denominator
# 对秩使用 pearsonr 只取相关系数 statistic。问题5按原始的配对和秩重新计算检验概率。
age_rank_pearson_result = stats.pearsonr(age_x_rank, age_y_rank)
age_rank_pearson = age_rank_pearson_result.statistic
# 这里只取 statistic 核对系数。spearmanr 的默认 pvalue 是近似值，表1的精确 P 在问题5另算。
age_spearman_result = stats.spearmanr(age_x, age_y)
age_rs_software = age_spearman_result.statistic
# 比较下面三项。按式（1）手算、对两列秩算 Pearson、对原值算 Spearman，均约为0.9833。
age_spearman_check = pd.Series({"manual": age_rs, "rank_pearson": age_rank_pearson,
                                "software": age_rs_software})

# 和正文图3比较。现在对原始的年龄和胆固醇计算 Pearson，衡量线性关系。
# pearsonr 的 statistic 是系数本身。pvalue 是双侧 P 值，检验总体线性相关系数是否为0。
age_pearson_result = stats.pearsonr(age_x, age_y)
age_pearson_result
age_pearson_raw = age_pearson_result.statistic
age_pearson_p = age_pearson_result.pvalue
# 比较原值上的0.9456和两列秩上的0.9833。原值检验假定观测对独立、总体服从二元正态。
# 整节只显示最后一项时，单独输入 age_pearson_result 查看两项原始输出。
age_spearman_check

# %% 问题4　图2中一处交叉代表几对逆向？
age_concordant = 0
age_discordant = 0
# 下标 i、j 只取 i 小于 j，每对只比较一次。两差同号记同向 C，异号记逆向 D。
age_inverse_i = []
age_inverse_j = []
# 这里按年龄升序后的 age_sorted_x、age_sorted_y 比较36对。编号来自同一排序后的 id。
for i in range(age_n - 1):
    for j in range(i + 1, age_n):
        age_pair_product = (age_sorted_x[i] - age_sorted_x[j]) * (age_sorted_y[i] - age_sorted_y[j])
        if age_pair_product > 0:
            age_concordant += 1
        if age_pair_product < 0:
            age_discordant += 1
            age_inverse_i.append(i)
            age_inverse_j.append(j)
left_ids = age_sorted_id[age_inverse_i]
right_ids = age_sorted_id[age_inverse_j]
age_inverse_pair = pd.DataFrame({"id_1": left_ids, "id_2": right_ids})
age_C = age_concordant
age_D = age_discordant
# 图2中 P03 和 P08 的线交叉。查看 age_inverse_pair，再看 age_kendall_check 的35对同向、1对逆向，τ 为34/36。
age_tau = (age_C - age_D) / (age_C + age_D)
# 两列无并列，method="exact" 指定精确法。statistic 是系数，pvalue 留给问题5。
age_kendall_result = stats.kendalltau(age_x, age_y, method="exact", alternative="two-sided")
age_kendall_result
age_tau_software = age_kendall_result.statistic
age_kendall_check = pd.Series({"C": age_C, "D": age_D, "manual": age_tau,
                               "software": age_tau_software})
age_inverse_pair
age_kendall_check

# %% 问题5　9人的两种精确检验为什么得到相同的 P 值？
# 固定年龄秩，重排胆固醇秩。每行是一种配法，9人共有 9! 行。
# 本节只给表1的9人无并列例使用。排列数按阶乘增长，不能拿24人逐行枚举。
# 按表1从小到大固定年龄顺序，本例无并列，年龄秩依次为1到9。只重新分配胆固醇秩。
rank_order = np.arange(1, age_n + 1)
possible_orders = permutations(rank_order)
order_rows = list(possible_orders)
permutation_ranks = np.asarray(order_rows, dtype=np.int16)
age_permutation_count = len(order_rows)
del order_rows

# 年龄秩固定。每行换一种胆固醇秩的排列，两列各减均秩5后逐人相乘。
permutation_rank_deviation = permutation_ranks - age_rank_y_mean
fixed_rank_deviation = rank_order - age_rank_x_mean
permutation_products = permutation_rank_deviation * fixed_rank_deviation
permutation_Sxy = permutation_products.sum(axis=1)
# axis=1 沿每一行横向加，得到该排列的秩离差乘积和。
# 每次排列的分母都是60，直接比较分子的绝对值是否达到59，就能同时数到正负两端。
rs_scores = np.abs(permutation_Sxy)
observed_score = abs(age_Sxy)
rs_extreme = rs_scores >= observed_score
age_count_rs = rs_extreme.sum()
age_p_exact = age_count_rs / age_permutation_count

# 问题4的 Kendall 结果给出了精确双侧 P。乘回总排列数，核对两端计数。
age_kendall_p = age_kendall_result.pvalue
kendall_hits = age_kendall_p * age_permutation_count
age_count_tau = round(kendall_hits)
# 若表中只显示0.00005，可单独输入 age_p_exact 或 age_kendall_p 查看更多小数。
age_p_exact
age_kendall_p
age_exact_check = pd.DataFrame({"method": ["Spearman","Kendall"],
    "extreme": [age_count_rs, age_count_tau], "p_two_sided": [age_p_exact, age_kendall_p]})
# extreme 两行都是18。双侧 P 均为 18/362880，约 0.0000496。更换次序后未必相等。
age_exact_check

# %% 问题6　表2中同分者的平均秩怎样配回每个孩子？
# apgar.csv 每行1名新生儿。原始两列为1分钟、5分钟的 Apgar 评分（分）。
apgar_data = pd.read_csv("apgar.csv")
apgar_raw = apgar_data.copy()
# 要核对原表或交叉表，在控制台分别输入 apgar_raw 和 apgar_frequency_table。
apgar_raw
apgar_n = len(apgar_data)
apgar_x_column = apgar_data["apgar_1min"]
apgar_x = apgar_x_column.to_numpy(dtype=float)
apgar_y_column = apgar_data["apgar_5min"]
apgar_y = apgar_y_column.to_numpy(dtype=float)
# crosstab 的第一个参数放行，第二个参数放列。margins=True 补上合计。
apgar_frequency_table = pd.crosstab(apgar_x_column, apgar_y_column, margins=True)
apgar_frequency_table
apgar_x_counts = apgar_x_column.value_counts()
apgar_x_frequency = apgar_x_counts.sort_index()
apgar_y_counts = apgar_y_column.value_counts()
apgar_y_frequency = apgar_y_counts.sort_index()
# 对照表2的 apgar_frequency_table，1分钟8分、5分钟9分这组有7人。两列都在24人中排秩，同分取所占位置的平均数。
apgar_x_rank = stats.rankdata(apgar_x, method="average")
apgar_y_rank = stats.rankdata(apgar_y, method="average")
# 核对 apgar_ranks 的 N03。8分占第6至14位，平均秩10。9分占第3至14位，平均秩8.5。
apgar_ranks = pd.DataFrame({"id": apgar_data["id"], "apgar_1min": apgar_x,
                            "x_rank": apgar_x_rank,
                            "apgar_5min": apgar_y, "y_rank": apgar_y_rank})
apgar_ranks
# 同分者取所占秩区间的平均位置，再按 id 配回两列原值。

# %% 问题7　由两列秩计算 Spearman 系数，核对 F＝t² 并求近似 P 值
# 7.1　两列均秩都是12.5。问题6已给同分者取平均秩，按式（3a）计算系数。
apgar_x_rank_mean = apgar_x_rank.mean()
apgar_y_rank_mean = apgar_y_rank.mean()
apgar_x_rank_deviation = apgar_x_rank - apgar_x_rank_mean
apgar_y_rank_deviation = apgar_y_rank - apgar_y_rank_mean
apgar_x_rank_square = apgar_x_rank_deviation ** 2
apgar_y_rank_square = apgar_y_rank_deviation ** 2
apgar_rank_product = apgar_x_rank_deviation * apgar_y_rank_deviation
# 在 apgar_rank_deviation_table 中看 N03 那一行。dx 为−2.5，dy 为−4，乘积为10。有7人相同，合计70。
apgar_rank_deviation_table = pd.DataFrame({"id": apgar_data["id"],
    "dx": apgar_x_rank_deviation, "dy": apgar_y_rank_deviation,
    "dx2": apgar_x_rank_square, "dy2": apgar_y_rank_square,
    "dxdy": apgar_rank_product})
apgar_rank_deviation_table
apgar_Sxx = apgar_x_rank_square.sum()
apgar_Syy = apgar_y_rank_square.sum()
apgar_Sxy = apgar_rank_product.sum()
apgar_deviation_sums = pd.Series({"Sxx": apgar_Sxx, "Syy": apgar_Syy, "Sxy": apgar_Sxy})
# 式（3a）的分子为583，分母是1046.5和924.5乘积的平方根。使用完整精度计算后续的 t。
apgar_square_product = apgar_Sxx * apgar_Syy
apgar_denominator = np.sqrt(apgar_square_product)
apgar_rs = apgar_Sxy / apgar_denominator
apgar_rs

# 7.2　用回归核对式（3b）的 t 值。先用1分钟的秩 X 拟合5分钟的秩 Y。
# 斜率等于离差乘积和除以 X 的离差平方和。拟合值的离差等于 X 的离差乘以斜率。
apgar_slope = apgar_Sxy / apgar_Sxx
apgar_slope_sq = apgar_slope ** 2
apgar_ss_reg = apgar_slope_sq * apgar_Sxx
apgar_ss_error = apgar_Syy - apgar_ss_reg
# 7.3　为什么要减去两个自由度？用问题7.1的两列秩离差检查残差的两个约束。
# 直线经过均数点。拟合值的离差为斜率乘以 X 离差，残差为 Y 离差减去拟合值的离差。
apgar_fitted_deviation = apgar_slope * apgar_x_rank_deviation
apgar_residual = apgar_y_rank_deviation - apgar_fitted_deviation
# 第一项是残差的和。第二项先把同一人的 X 离差和残差相乘，再将24个乘积相加。
apgar_residual_sum = apgar_residual.sum()
apgar_dx_residual = apgar_x_rank_deviation * apgar_residual
apgar_dx_residual_sum = apgar_dx_residual.sum()
# 第二个和等于 Sxy − b × Sxx。由于 b = Sxy / Sxx，两个和都应为0。极小的非零值来自舍入。
apgar_residual_sum
apgar_dx_residual_sum
# 整节运行后，在控制台分别输入上面两个对象名，可以看到两项检查结果。
# 只用截距时，每人的预测秩都是12.5。加入 X 后只多估计一个斜率，回归自由度为1。
# 拟合直线共估计截距和斜率两个参数，残差自由度为24−2＝22。
apgar_df_reg = 1
apgar_df = apgar_n - 2
apgar_ms_reg = apgar_ss_reg / apgar_df_reg
apgar_ms_error = apgar_ss_error / apgar_df
apgar_F = apgar_ms_reg / apgar_ms_error
# 回归平方和约324.79，残差平方和约599.71。两者相加应等于式（3a）中 Y 的离差平方和924.5。
apgar_ss_reg
apgar_ss_error
apgar_F

# 7.4　双侧检验的原假设是两次评分的总体 Spearman 秩相关系数为0。
# 式（3b）用保留正负号的 r_s 求 t。比较 t 的平方和上面的均方比 F。
apgar_rs_sq = apgar_rs ** 2
apgar_unexplained = 1 - apgar_rs_sq
apgar_scale_sq = apgar_df / apgar_unexplained
apgar_scale = np.sqrt(apgar_scale_sq)
apgar_t = apgar_rs * apgar_scale
apgar_t_sq = apgar_t ** 2
# Rosner 第8版式11.38的 n≥10 针对用 t 分布近似求 P 值这一步。本例有24人。
# stats.t.sf 取 |t| 右侧的概率。t 分布对称，乘2得到双侧 P。
apgar_abs_t = abs(apgar_t)
apgar_right_tail = stats.t.sf(apgar_abs_t, df=apgar_df)
apgar_p = 2 * apgar_right_tail
apgar_deviation_sums
apgar_rs
apgar_t
apgar_p
# 输出中 statistic 对应式（3a），pvalue 对应这次的近似双侧 P。
apgar_spearman_test = stats.spearmanr(apgar_x, apgar_y)
apgar_spearman_test
apgar_rs_software = apgar_spearman_test.statistic
# 在控制台输入 apgar_spearman_test 查看 SciPy 给出的系数和近似双侧 P 值。
# 在 apgar_test_check 中，F 和 t_squared 都约为11.91。r_s 约为0.5927，t 约为3.452。
# 本例双侧 p 约为0.0023，小于0.05。结合正号，1分钟评分较高的孩子，5分钟评分也倾向于较高。
apgar_test_check = pd.Series({"r_s": apgar_rs, "df": apgar_df, "F": apgar_F,
                              "t_squared": apgar_t_sq, "t": apgar_t, "p": apgar_p})
apgar_test_check

# %% 问题8　复算表3的同向对、逆向对，再校正并列计算 Kendall τ-b
# 逐对比较两次评分。一列同分就在该列计为并列。只要有一列并列，这对就不进 C 或 D。
apgar_C = 0
apgar_D = 0
apgar_x_tie_total = 0
apgar_y_tie_total = 0
apgar_both_tie_total = 0
# 表3按两人中较低的1分钟评分归行。unique 得到从小到大的得分，[:-1] 去掉没有更高对手的10分。
scores = np.unique(apgar_x)
lower_score = scores[:-1]
n_rows = len(lower_score)
row_C = np.zeros(n_rows, dtype=int)
row_D = np.zeros(n_rows, dtype=int)
# 这里按 apgar.csv 原行号逐对比较。id 保持原表顺序，秩并列由数值相等判断。
for i in range(apgar_n - 1):
    for j in range(i + 1, apgar_n):
        dx_pair = apgar_x[i] - apgar_x[j]
        dy_pair = apgar_y[i] - apgar_y[j]
        if dx_pair == 0 and dy_pair == 0:
            apgar_both_tie_total += 1
        if dx_pair == 0:
            apgar_x_tie_total += 1
        if dy_pair == 0:
            apgar_y_tie_total += 1
        low = min(apgar_x[i], apgar_x[j])
        slot = lower_score == low
        if dx_pair * dy_pair > 0:
            apgar_C += 1
            row_C[slot] += 1
        if dx_pair * dy_pair < 0:
            apgar_D += 1
            row_D[slot] += 1
# 找到 apgar_pair_rows 中较低分为8的一行，49对同向，6对逆向。
apgar_pair_rows = pd.DataFrame({"lower_score": lower_score, "C": row_C, "D": row_D})
apgar_pair_rows
# 同向118对、逆向16对。67和111各自都包含36对双重并列。只在一列并列的对数用于核账。
apgar_x_tie_only = apgar_x_tie_total - apgar_both_tie_total
apgar_y_tie_only = apgar_y_tie_total - apgar_both_tie_total
apgar_total_pairs = apgar_n * (apgar_n - 1) // 2
apgar_x_ordered_pairs = apgar_total_pairs - apgar_x_tie_total
apgar_y_ordered_pairs = apgar_total_pairs - apgar_y_tie_total
# 式（4）的两列各用276减去本列并列数，得到209和165。取几何平均，不再重复扣除36对。
apgar_ordered_product = apgar_x_ordered_pairs * apgar_y_ordered_pairs
apgar_tau_denominator = np.sqrt(apgar_ordered_product)
apgar_tau = (apgar_C - apgar_D) / apgar_tau_denominator
# variant="b" 按每列的并列数校正分母。这里用 statistic 核对式（4），method="asymptotic" 指定近似检验。
apgar_kendall_result = stats.kendalltau(apgar_x, apgar_y, variant="b", method="asymptotic")
apgar_kendall_result
apgar_tau_software = apgar_kendall_result.statistic
# 对照图5。评分有并列，Kendall 使用近似检验，双侧 P 约0.00286。
apgar_tau_p = apgar_kendall_result.pvalue
apgar_tau_p
apgar_kendall_counts = pd.Series({"C": apgar_C, "D": apgar_D,
    "x_tie_total": apgar_x_tie_total, "y_tie_total": apgar_y_tie_total,
    "both_tie": apgar_both_tie_total, "x_tie_only": apgar_x_tie_only,
    "y_tie_only": apgar_y_tie_only})
apgar_kendall_check = pd.Series({"manual": apgar_tau, "software": apgar_tau_software,
    "x_ordered_pairs": apgar_x_ordered_pairs, "y_ordered_pairs": apgar_y_ordered_pairs})
apgar_kendall_counts
apgar_kendall_check
# 核对 apgar_kendall_check 中的手算和软件结果，均约0.5493。两次评分的相对次序倾向于一致。
