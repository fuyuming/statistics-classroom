# 统计课堂67：希腊—拉丁方设计（UTF-8）
# 数据来源：杜荣骞《生物统计学》第4版，例13.2、13.3，表13-19。
# 目标：检查希腊—拉丁方的均衡，拟合四因素加性模型，理解Ⅱ型平方和与误差自由度。
# 依赖：numpy、pandas、scipy、statsmodels（见requirements.txt）。
# 在Spyder中把本文件所在目录设为工作目录，按问题0到问题8逐节运行；
# F5可整文件运行。
# Spyder的变量浏览器可直接打开new_plan、dat、anova_type2、hand_check、square_df等对象；
# 控制台可输入对象名查看完整表格。命令行备选：python3 -B run67.py。
# 代码和注释使用UTF-8；本脚本不写出缓存或结果文件。

# %% 问题0：怎样生成一张新的希腊—拉丁方？
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

# 从同一套行号和列号生成两张方：第一张用(i+j)模5，第二张用(2i+j)模5。
# 模5表示除以5后取余数，余数0、1、2、3、4分别给出五个符号的位置。
# 种子只用于行、列和符号置换，不会凭空生成产量观测。
levels = np.arange(5)
# seed固定随机数生成器；同一个种子会得到同一套行、列和符号置换。
rng = np.random.default_rng(1407)
row_order = rng.permutation(5)
col_order = rng.permutation(5)
variety_order = rng.permutation(5)
management_order = rng.permutation(5)
# None增加一个维度，把行号排成一列、列号排成一行，相加后得到5×5的格子。
row_numbers = levels[row_order]
col_numbers = levels[col_order]
row_grid = row_numbers[:, None]
col_grid = col_numbers[None, :]
latin_variety = (row_grid + col_grid) % 5
latin_management = (2 * row_grid + col_grid) % 5
# 按原编号，行号加1时品种编号加1、管理人员编号加2。两者的编号差依次走遍0到4。
variety_symbols = np.array(["A", "B", "C", "D", "E"])
management_symbols = np.array(["a", "b", "c", "d", "e"])
variety_indices = variety_order[latin_variety]
management_indices = management_order[latin_management]
variety_plan = variety_symbols[variety_indices]
management = management_symbols[management_indices]
# 先在原来的位置显示每一对字母，再按行拉直，数一数各对出现的次数。
paired_symbols = np.char.add(variety_plan, management)
new_plan = pd.DataFrame(paired_symbols)
plan_variety = variety_plan.ravel()
plan_management = management.ravel()
new_plan
plan_pair_counts = pd.crosstab(plan_variety, plan_management)
plan_pair_counts
# 两个方向分别数不同符号的个数。每个方向都应得到5个5，检查品种和管理人员的均衡。
variety_grid = pd.DataFrame(variety_plan)
management_grid = pd.DataFrame(management)
plan_row_variety = variety_grid.nunique(axis=1)
plan_col_variety = variety_grid.nunique(axis=0)
plan_row_management = management_grid.nunique(axis=1)
plan_col_management = management_grid.nunique(axis=0)
plan_row_variety
plan_col_variety
plan_row_management
plan_col_management

# %% 问题1：先看完整原表，正确叠法是否每个因素都均衡？
# 在练习项目目录运行。先查看原始记录，a到e表示原表的5名管理人员。
dat = pd.read_csv("graeco_latin.csv")
dat
# 数字行列号只标记位置，不假定相邻两行的平均产量相差相同。
row_levels = [1, 2, 3, 4, 5]
col_levels = [1, 2, 3, 4, 5]
dat["row_id"] = pd.Categorical(dat["row_id"], categories=row_levels)
dat["col_id"] = pd.Categorical(dat["col_id"], categories=col_levels)
dat["variety"] = pd.Categorical(dat["variety"], categories=variety_symbols)
dat["management"] = pd.Categorical(
    dat["management"], categories=management_symbols
)
# CSV即使倒序保存，也按行、列恢复阅读顺序；因此首格应是Aα。
sorted_dat = dat.sort_values(["row_id", "col_id"])
dat = sorted_dat.reset_index(drop=True)
n = len(dat)
missing_cells = dat.isna()
missing_array = missing_cells.to_numpy()
complete_data = not missing_array.any()
finite_response = np.isfinite(dat["response"])
finite_data = finite_response.all()
if n != 25 or not complete_data or not finite_data:
    raise ValueError("请核对25条完整记录和产量数值。")
# iloc从0开始。排序后的第一个位置应是第1行第1列，原例产量为53。
first_cell = dat.iloc[0]
first_cell
# dropna=False让没出现的类别也留在表中，方便查找缺格。
row_col_table = pd.crosstab(dat["row_id"], dat["col_id"], dropna=False)
row_variety = pd.crosstab(dat["row_id"], dat["variety"], dropna=False)
col_variety = pd.crosstab(dat["col_id"], dat["variety"], dropna=False)
row_management = pd.crosstab(dat["row_id"], dat["management"], dropna=False)
col_management = pd.crosstab(dat["col_id"], dat["management"], dropna=False)
variety_management = pd.crosstab(dat["variety"], dat["management"], dropna=False)
# 六张表分别检查行×列、行×品种、列×品种、行×管理人员、列×管理人员和品种×管理人员。
# 每个交叉表都应是5×5且每个格子为1，不要只看整理后的均数。
six_tables = [row_col_table, row_variety, col_variety, row_management,
              col_management, variety_management]
# 每次检查一张表，任一格不等于1都提示先回到原表核对。
for counts in six_tables:
    values = counts.to_numpy()
    every_pair_once = values == 1
    balanced = every_pair_once.all()
    if not balanced:
        raise ValueError("请对照表1核对各小区的位置、品种和管理人员。")
row_col_table
row_variety
col_variety
row_management
col_management
variety_management

# %% 问题2：错误叠法为什么会混杂？
overlay_columns = dat[["row_id", "col_id", "variety"]]
wrong_overlay = overlay_columns.copy()
# 管理人员按品种固定绑定：A-a、B-b……。这样行列仍各有一次，但每个品种只配同一位管理人员。
variety_to_management = {"A": "a", "B": "b", "C": "c", "D": "d", "E": "e"}
wrong_overlay["management"] = wrong_overlay["variety"].map(variety_to_management)
wrong_pair_table = pd.crosstab(wrong_overlay["variety"], wrong_overlay["management"], dropna=False)
wrong_pair_table

# %% 问题3：怎样计算五个品种的均数和总均数？
response_values = dat["response"]
grand_mean = response_values.mean()
# observed=True 只给实际出现的品种分组，再按组计算产量均数。
variety_groups = dat.groupby("variety", observed=True)
variety_readings = variety_groups["response"]
variety_means = variety_readings.mean()
management_groups = dat.groupby("management", observed=True)
management_readings = management_groups["response"]
management_means = management_readings.mean()
grand_mean
variety_means
management_means
# 原表总均数为47.08，A和B的均数分别为54.2和46.4，相差7.8。

# %% 问题4：四项加性模型的拟合值、残差和完整原生Ⅱ型方差分析
# 公式中的C表示按类别拟合。品种与管理人员的每对组合只有一个小区，这里假设交互可忽略。
model_formula = "response ~ C(row_id) + C(col_id) + C(variety) + C(management)"
model_specification = smf.ols(model_formula, data=dat)
fit = model_specification.fit()
fit
fitted_values = fit.fittedvalues
residual_values = fit.resid
# 取第一个小区的记录。实测值减拟合值得残差，原例为53−52.96＝0.04。
first_record = dat.iloc[[0]]
cell_check = first_record.copy()
cell_check["fitted"] = fitted_values.iloc[0]
cell_check["residual"] = residual_values.iloc[0]
cell_check
# typ=2 逐项调整另外三个因素，读C(variety)与Residual两行。
anova_type2 = anova_lm(fit, typ=2)
anova_type2

# %% 问题5：手算品种平方和、误差均方和F检验，并核对软件
# 每个品种有5个观测，因此平方和要把5乘进每个品种偏差平方。
# 分别按行、列取均数。四个均数相加会把总均数算四遍，减去重复的三份。
row_groups = dat.groupby("row_id", observed=True)
row_readings = row_groups["response"]
row_means = row_readings.mean()
col_groups = dat.groupby("col_id", observed=True)
col_readings = col_groups["response"]
col_means = col_readings.mean()
first_sum = row_means.loc[1] + col_means.loc[1] + variety_means.loc["A"] + management_means.loc["a"]
first_fitted_by_means = first_sum - 3 * grand_mean
first_residual_by_means = response_values.iloc[0] - first_fitted_by_means
first_fitted_by_means
first_residual_by_means
variety_deviations = variety_means - grand_mean
variety_squares = variety_deviations ** 2
variety_weighted_squares = 5 * variety_squares
# 对照图3。五项按品种A至E排列，合计就是调整后的品种平方和。
variety_weighted_squares
ss_variety = variety_weighted_squares.sum()
ss_variety
# 误差平方和按定义逐格平方后求和；不把模型的ssr当作手算过程。
residual_squares = residual_values ** 2
sse = residual_squares.sum()
df_variety = variety_means.size - 1
df_row = row_means.size - 1
df_col = col_means.size - 1
df_management = management_means.size - 1
df_error = n - 1 - df_row - df_col - df_variety - df_management
ms_variety = ss_variety / df_variety
mse = sse / df_error
f_variety = ms_variety / mse
# sf是右尾概率，正好对应F统计量大于当前值的概率。
p_variety = stats.f.sf(f_variety, df_variety, df_error)
alpha = 0.05
reject = p_variety < alpha
hand_check = pd.DataFrame({"SS": [ss_variety], "df": [df_variety], "MS": [ms_variety],
                           "F": [f_variety], "P": [p_variety], "SSE": [sse],
                           "error_df": [df_error], "MSE": [mse],
                           "alpha": [alpha], "reject": [reject]})
hand_check
# 原表中MSE为7.76，F约为11.0387，P约为0.002428。
# reject为True时，按所选水准拒绝五个品种总体平均产量相同的原假设。

# %% 问题6：变式——把管理人员a负责的五个小区的产量各加10，品种的F值会变吗？
changed = dat.copy()
selected = changed["management"] == "a"
changed.loc[selected, "response"] = changed.loc[selected, "response"] + 10
changed_specification = smf.ols(model_formula, data=changed)
changed_fit = changed_specification.fit()
changed_anova = anova_lm(changed_fit, typ=2)
changed_anova
# loc按行名、列名选值。ssr是把完整模型的残差平方后相加得到的数。
changed_ss = changed_anova.loc["C(variety)", "sum_sq"]
changed_sse = changed_fit.ssr
changed_f = changed_anova.loc["C(variety)", "F"]
changed_p = changed_anova.loc["C(variety)", "PR(>F)"]
changed_reject = changed_p < alpha
changed_summary = pd.DataFrame({
    "variety_SS": [changed_ss], "SSE": [changed_sse],
    "F": [changed_f], "P": [changed_p], "alpha": [alpha], "reject": [changed_reject]
})
# 管理人员a负责的五个小区产量各加10，五个品种均数都增加2，品种间的差仍相同。
changed_summary

# %% 问题7：把品种A的五个原始读数各加5，结果怎样变化？
changed2 = dat.copy()
changed2_a = changed2["variety"] == "A"
changed2_a_values = changed2.loc[changed2_a, "response"]
changed2.loc[changed2_a, "response"] = changed2_a_values + 5
changed2_specification = smf.ols(model_formula, data=changed2)
changed2_fit = changed2_specification.fit()
changed2_anova = anova_lm(changed2_fit, typ=2)
changed2_anova
# loc按行名、列名选值。ssr是把完整模型的残差平方后相加得到的数。
changed2_ss = changed2_anova.loc["C(variety)", "sum_sq"]
changed2_sse = changed2_fit.ssr
changed2_f = changed2_anova.loc["C(variety)", "F"]
changed2_p = changed2_anova.loc["C(variety)", "PR(>F)"]
changed2_reject = changed2_p < alpha
changed2_summary = pd.DataFrame({
    "variety_SS": [changed2_ss], "SSE": [changed2_sse],
    "F": [changed2_f], "P": [changed2_p], "alpha": [alpha], "reject": [changed2_reject]
})
# 品种A的五个小区产量各加5，只改变A的均数。对照原始结果，看看品种平方和与残差平方和各有什么变化。
changed2_summary

# %% 问题8：重复整个3阶希腊—拉丁方后，误差自由度从哪儿来？
# 这一节也可单独在Spyder新会话运行；所需包和数组在此重新声明。
import numpy as np
import pandas as pd

# 复算正文表2的自由度，只需要试验安排，无须假设具体心率。
# 每个方有3×3=9格；重复两个完整方后，每格仍只有一个观测。
order_k = 3
squares = np.array([1, 2])
cells_per_square = order_k ** 2
observation_count = squares * cells_per_square
total_df = observation_count - 1
between_df = squares - 1
# 每个方内分别估计马匹、时期效应，所以都要乘方数。
horse_df = squares * (order_k - 1)
period_df = squares * (order_k - 1)
# 两方共同估计音乐和马厩效应，各占2个自由度。
music_df = order_k - 1
stall_df = order_k - 1
error_df = total_df - between_df - horse_df - period_df - music_df - stall_df
square_df = pd.DataFrame({
    "squares": squares,
    "N": observation_count,
    "total": total_df,
    "between": between_df,
    "horse": horse_df,
    "period": period_df,
    "music": music_df,
    "stall": stall_df,
    "error": error_df,
})
square_df
# 单个3阶方时，误差平方和与误差自由度都为0。误差均方为0÷0，没有定义。
# 两个方时共同估计音乐和马厩，各只占2个自由度，误差自由度为4。
# 若改为3个方，按同一模型会得到8个误差自由度；这不等同于论文实际的3轮试验。

