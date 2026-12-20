# 统计课堂66　每个瘤系只有3只裸鼠，怎样比较4种药物组分？（UTF-8）
# 《试验设计与数据分析——基于R语言应用》例9-1，表9-1。每行一只裸鼠。
# 剂量为0、5、50 μg/g，按类别处理。0照录，不推断给药方式。移植瘤增殖读数未注明单位。
# 目标是认出尧敦方，再用两次残差平方和的减少量区分组分先入和调整后比较。
# 依赖见requirements.txt。在Spyder选本文件夹为工作目录，从问题0按顺序运行。
# 结果保留在变量浏览器，不写文件。也可用 python3 -i run66.py，随后输入对象名。

# %% 0. 怎样给新试验排一张4行3列的尧敦方？
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

# 用0至3代表四种组分。每行向左轮换一格，先排出四行，每行只保留三个位置。
components = np.array(["A", "B", "C", "D"])
base = np.array([[0, 1, 2], [1, 2, 3], [2, 3, 0], [3, 0, 1]])
# 固定随机种子便于复现。permutation给出无重复的随机排列，分别打乱行、列和标签。
rng = np.random.default_rng(1406)
row_order = rng.permutation(4)
column_order = rng.permutation(3)
labels = rng.permutation(components)
# 逗号前选行，后选列，冒号表示全选。最后用编号作下标换成字母。
by_row = base[row_order, :]
by_cell = by_row[:, column_order]
plan = labels[by_cell]
plan
# 横看每行3个字母互不重复，竖看每列A至D各一次。不要用新表替换已观察的组分。

# %% 1. 教材里每个组分出现几次？A和B在哪些瘤系同现？
# read_csv按首行列名读入。先看12行，首行是Ⅰ号瘤系、剂量0、组分A、读数80。
yd = pd.read_csv("youden.csv")
yd
# 按分类变量处理，0、5、50只作教材标签，不推断给药含义。
# categories列出允许的水平，其他编码会变为缺失。读数转不成数时，coerce也将它记为缺失。
yd["line"] = pd.Categorical(yd["line"], categories=[1, 2, 3, 4])
yd["dose"] = pd.Categorical(yd["dose"], categories=[0, 5, 50])
yd["component"] = pd.Categorical(yd["component"], categories=components)
yd["response"] = pd.to_numeric(yd["response"], errors="coerce")
n = len(yd)
missing = yd.isna()
missing_cells = missing.to_numpy()
has_missing = np.any(missing_cells)
finite_y = np.isfinite(yd["response"])
valid_y = np.all(finite_y)
if n != 12 or has_missing or not valid_y:
    raise ValueError("请核对表9-1的12条记录、三个分类编码和响应读数。")

# crosstab数每种组合有几条记录。dropna=False保留计数为0的类别，以免整行缺失时看不出来。
cell_check = pd.crosstab(yd["line"], yd["dose"], dropna=False)
incidence = pd.crosstab(yd["line"], yd["component"], dropna=False)
dose_check = pd.crosstab(yd["dose"], yd["component"], dropna=False)
# 出现表incidence中，1表示用过该组分，0表示未安排。不是把响应记为0。
# A、B两列逐行相乘，都出现才得1。按True选取对应的行标签，原表为第3、4瘤系。
ab = incidence["A"] * incidence["B"]
ab_lines = incidence.index[ab == 1]
# T交换行列，@把每对组分列的逐行乘积相加。对角线读出现次数，其他格读同现次数。
transposed = incidence.T
cooccur = transposed @ incidence
# 把表转成数组后用all逐格核对。每个剂量含四种组分各一次，瘤系内不能重复。
cells = cell_check.to_numpy()
doses = dose_check.to_numpy()
lines = incidence.to_numpy()
matrix = cooccur.to_numpy()
cells_ok = np.all(cells == 1)
doses_ok = np.all(doses == 1)
lines_ok = np.all(lines <= 1)
# diag取对角线。triu_indices中k=1从对角线的上一条斜线开始，挑出6对不同组分。
counts = np.diag(matrix)
pairs = np.triu_indices(4, k=1)
counts_ok = np.all(counts == 3)
pairs_ok = np.all(matrix[pairs] == 2)
if not (cells_ok and doses_ok and lines_ok and counts_ok and pairs_ok):
    raise ValueError("请核对表9-1的瘤系、剂量和组分，检查重复、漏记及同现次数。")

# 单元格末尾用字典收在一起。变量浏览器里也可以单独打开任一张表。
checks = {"原表": yd, "位置": cell_check, "出现": incidence, "各剂量": dose_check,
          "A与B同现的瘤系": ab_lines, "同现次数": cooccur}
checks

# %% 2. 直接比较四个组分的均数，哪些瘤系的读数算进去了？
# groupby按指定列分组，observed=True只汇总有记录的组。再选读数列，逐组求均数。
y = yd["response"]
grand = y.mean()
by_line = yd.groupby("line", observed=True)
line_readings = by_line["response"]
line_means = line_readings.mean()
by_dose = yd.groupby("dose", observed=True)
dose_readings = by_dose["response"]
dose_means = dose_readings.mean()
by_component = yd.groupby("component", observed=True)
component_readings = by_component["response"]
means = component_readings.mean()
# A用Ⅰ、Ⅲ、Ⅳ的80、8、38，均数42。B缺Ⅰ，A缺Ⅱ。B减A还带着瘤系构成差异。
gap_ba = means["B"] - means["A"]
averages = {"总均数": grand, "瘤系": line_means, "剂量": dose_means, "组分": means, "B减A": gap_ba}
averages

# %% 3. 加上组分，哪一个模型的残差平方和减少了多少？
# statsmodels的ols先说明模型，fit再按最小二乘拟合。~左边为读数，右边的1表示只拟合总均数。
# 三个因素在问题1已设为分类变量。+只加主效应，假定交互作用可忽略，误差独立、正态且方差相同。
spec_mean = ols("response ~ 1", data=yd)
fit_mean = spec_mean.fit()
spec_component = ols("response ~ component", data=yd)
fit_component = spec_component.fit()
spec_blocks = ols("response ~ line + dose", data=yd)
fit_blocks = spec_blocks.fit()
spec_full = ols("response ~ line + dose + component", data=yd)
fit_full = spec_full.fit()
# 残差为读数减拟合值。ssr是残差平方和RSS，df_resid是误差自由度。
rss_mean = fit_mean.ssr
rss_component = fit_component.ssr
rss_blocks = fit_blocks.ssr
rss_full = fit_full.ssr
df_mean = fit_mean.df_resid
df_component = fit_component.df_resid
df_blocks = fit_blocks.df_resid
df_error = fit_full.df_resid
model = ["仅均数", "仅组分", "瘤系和剂量", "三项齐全"]
rss = [rss_mean, rss_component, rss_blocks, rss_full]
error_df = [df_mean, df_component, df_blocks, df_error]
models = pd.DataFrame({"model": model, "rss": rss, "error_df": error_df})
# 怎样从原读数算出第3行的RSS？fittedvalues给出每只裸鼠的拟合值，顺序与原表相同。
# 只放瘤系和剂量时，第一只是行均数56加列均数75再减总均数，约74.0833。
block_fit = fit_blocks.fittedvalues
block_error = y - block_fit
block_square = block_error ** 2
# full_fit是再放入组分后的拟合值。第一只变为68.75。
full_fit = fit_full.fittedvalues
block_cells = pd.DataFrame({"line": yd["line"], "dose": yd["dose"], "y": y,
                            "block_fit": block_fit, "block_error": block_error,
                            "block_square": block_square, "full_fit": full_fit})
# 将每只的残差平方按瘤系分组求和。再加四个小计，核对models里的第3行。
block_groups = block_cells.groupby("line", observed=True)
squares_by_line = block_groups["block_square"]
line_rss = squares_by_line.sum()
block_by_line = pd.DataFrame({"line_rss": line_rss})
block_total = line_rss.sum()
# 前两行相减，组分先进入。后两行相减，先放瘤系和剂量，再看组分能额外解释多少。
ss_first = rss_mean - rss_component
ss_adjusted = rss_blocks - rss_full
# 各组分都恰有3只，可用组分均数复核第一种算法。**2逐个平方，按各组只数加权后求和。
departures = means - grand
squared = departures ** 2
weighted = counts * squared
ss_by_means = weighted.sum()
reductions = {"first": ss_first, "by_means": ss_by_means, "adjusted": ss_adjusted}
# 原表前两个数都约2284.92。约1799.42才是控制两个区组后组分带来的减少量。
model_check = {"四个模型": models, "逐只核对": block_cells, "各瘤系小计": block_by_line,
               "小计之和": block_total, "组分平方和": reductions}
model_check

# 两组嵌套模型各自显示12行原始残差。
mean_error = fit_mean.resid
component_error = fit_component.resid
blocks_error = fit_blocks.resid
full_error = fit_full.resid
residuals_3 = pd.DataFrame({"y": y, "before": mean_error,
                            "after": component_error})
residuals_4 = pd.DataFrame({"y": y, "before": blocks_error,
                            "after": full_error})
residuals_3
residuals_4
rss_3 = pd.DataFrame({"before": [rss_mean],
                      "after": [rss_component]})
rss_3["drop"] = rss_3["before"] - rss_3["after"]
rss_4 = pd.DataFrame({"before": [rss_blocks],
                      "after": [rss_full]})
rss_4["drop"] = rss_4["before"] - rss_4["after"]
rss_3
rss_4

# %% 4. 控制瘤系和剂量后怎样检验组分？
# anova_lm的typ=1表示I型（顺序）平方和，按公式从左到右分配。
# 同样三个因素，让组分先入，再与上节组分最后进入的完整模型比较。
spec_first = ols("response ~ component + line + dose", data=yd)
fit_first = spec_first.fit()
# 主分析改用Ⅱ型，控制其余两项。
type2 = anova_lm(fit_full, typ=2)
type2
# I型表只作进入顺序核对。
first = anova_lm(fit_first, typ=1)
last = anova_lm(fit_full, typ=1)
# 比较component行和Residual行。再把每只的拟合值和残差一一相减。
fit_a = fit_first.fittedvalues
fit_b = fit_full.fittedvalues
err_a = fit_first.resid
err_b = fit_full.resid
fit_gap = np.abs(fit_a - fit_b)
err_gap = np.abs(err_a - err_b)
max_fit_gap = fit_gap.max()
max_err_gap = err_gap.max()
# 先取绝对值再取最大值，避免正负抵消。约10的负13次方量级可视为数值舍入。
order_check = {"max_fit_gap": max_fit_gap, "max_err_gap": max_err_gap}
orders = {"组分先入": first, "组分后入": last, "两种顺序的最大差": order_check}
orders

# %% 5. 控制瘤系和剂量后，怎样手算并核对组分的F检验？
# 新增自由度是嵌套模型误差自由度之差。nunique数不同水平，分别扣掉水平数减1。
df_added = df_blocks - df_error
df_line = yd["line"].nunique() - 1
df_dose = yd["dose"].nunique() - 1
df_group = yd["component"].nunique() - 1
df_check = n - 1 - df_line - df_dose - df_group
# 两种顺序共用完整模型的误差均方。这里只用调整后组分均方作分子。
mse = rss_full / df_error
ms_adjusted = ss_adjusted / df_added
f_hand = ms_adjusted / mse
# sf给出F分布的右尾概率。后两个参数依次是分子和分母自由度，原表分别是3和3。
p_hand = stats.f.sf(f_hand, df_added, df_error)
# loc中逗号前选行，后选列。按手算顺序取出组分行，PR(>F)是软件算出的右尾P。
type2_group = type2.loc["component"]
fields = ["sum_sq", "df", "mean_sq", "F", "PR(>F)"]
from_model = np.array([type2_group["sum_sq"], type2_group["df"],
                       type2_group["sum_sq"] / type2_group["df"],
                       type2_group["F"], type2_group["PR(>F)"]])
from_rss = [ss_adjusted, df_added, ms_adjusted, f_hand, p_hand]
comparison = pd.DataFrame([from_rss, from_model], columns=fields, index=["from_rss", "from_model"])
# 偏η²只对控制后组分计算，分母是调整后组分平方和加完整模型误差平方和。
partial_eta2 = ss_adjusted / (ss_adjusted + rss_full)
# 事先定α为0.05。用未舍入的P判断。False表示证据不足，不能推断四个组分等效。
alpha = 0.05
reject_equal = p_hand < alpha
test = {"误差自由度": df_check, "误差均方": mse, "核对": comparison,
        "调整后组分偏η²": partial_eta2, "拒绝组分效应相同": reject_equal}
test

# %% 6. 只把Ⅰ号瘤系的三个读数各加30，哪一种组分平方和会变？
# 用==筛出Ⅰ号瘤系的三行。在副本上改读数，教材原表yd保留。练习时可把30改成-30。
shift = 30
selected = yd["line"] == 1
bonus = shift * selected
changed = yd.copy()
changed["response"] = y + bonus
changed_rows = changed.loc[selected, :]
# 减去原均数，看看谁分到了额外的30。Ⅰ缺B，另外三种组分各有一条读数来自Ⅰ。
new_groups = changed.groupby("component", observed=True)
new_readings = new_groups["response"]
new_means = new_readings.mean()
gain = new_means - means
mean_change = pd.DataFrame({"原表": means, "变式": new_means, "增量": gain})
# 重拟合两种顺序，并保留只含区组的模型。用完整模型中的组分行读取SS、F和P。
new_spec_first = ols("response ~ component + line + dose", data=changed)
new_fit_first = new_spec_first.fit()
new_spec_full = ols("response ~ line + dose + component", data=changed)
new_fit_full = new_spec_full.fit()
new_spec_blocks = ols("response ~ line + dose", data=changed)
new_fit_blocks = new_spec_blocks.fit()
new_first = anova_lm(new_fit_first, typ=1)
new_last = anova_lm(new_fit_full, typ=1)
new_ss_first = new_first.loc["component", "sum_sq"]
new_ss_adjusted = new_last.loc["component", "sum_sq"]
new_sse = new_fit_full.ssr
new_rss_blocks = new_fit_blocks.ssr
new_reduction = new_rss_blocks - new_sse
# 变式也按正文图4、图5的两行算。
new_spec_mean = ols("response ~ 1", data=changed)
new_fit_mean = new_spec_mean.fit()
new_spec_component = ols("response ~ component", data=changed)
new_fit_component = new_spec_component.fit()
new_rss_mean = new_fit_mean.ssr
new_rss_component = new_fit_component.ssr
# 第一行只用总均数和组分均数比较。第二行在瘤系和剂量基础上加入组分。
# 转成数组后，减号逐行相减，得到两种顺序的组分平方和。
new_before = np.array([new_rss_mean, new_rss_blocks])
new_after = np.array([new_rss_component, new_sse])
new_drop = new_before - new_after
# 只改读数，自由度不变。两行各自的组分均方都要除以变式完整模型的误差均方。
new_mse = new_sse / df_error
new_group_ms = new_drop / df_added
new_f_hand = new_group_ms / new_mse
new_f_model = [new_first.loc["component", "F"], new_last.loc["component", "F"]]
entry = ["first", "last"]
new_rss_check = pd.DataFrame({"entry": entry, "before": new_before, "after": new_after,
                              "drop": new_drop, "F_hand": new_f_hand, "F_model": new_f_model})
# Ⅰ整行加30时，第一行约为8290.92减6786，F约1.6895。回答调整后的问题仍看第二行。
# 每行的F和P都取组分最后进入时的结果，SSE指完整模型误差平方和。
scenario = ["原表", "变式"]
first_SS = [ss_first, new_ss_first]
adjusted_SS = [ss_adjusted, new_ss_adjusted]
SSE = [rss_full, new_sse]
F_adjusted = [f_hand, new_last.loc["component", "F"]]
P_adjusted = np.array([p_hand, new_last.loc["component", "PR(>F)"]])
reject = P_adjusted < alpha
variant = pd.DataFrame({"scenario": scenario, "first_SS": first_SS, "adjusted_SS": adjusted_SS,
                        "SSE": SSE, "F_adjusted": F_adjusted, "P_adjusted": P_adjusted, "reject": reject})
experiment = {"改动的记录": changed_rows, "均数": mean_change, "两模型RSS之差": new_reduction,
              "变式的两种顺序": new_rss_check, "对照": variant}
experiment

# %% 7. 数据已经变了，为什么完整模型的误差平方和还能相同？
# 与问题4区别开。这里固定模型，比较改数前后每只的拟合值和残差。
new_fitted = new_fit_full.fittedvalues
new_residuals = new_fit_full.resid
fit_change = new_fitted - fit_b
err_change = new_residuals - err_b
# 第1条原拟合值68.75，原残差11.25。读数和拟合值各加30，残差怎样变？
trace = pd.DataFrame({"line": yd["line"], "y": y, "fit_b": fit_b, "err_b": err_b,
                      "bonus": bonus, "fit_change": fit_change, "err_change": err_change})
# 预期fit_change逐行跟随bonus。容许1e-8以内的浮点舍入，再检查残差是否保持不变。
tol = 1e-8
fit_diff = np.abs(fit_change - bonus)
err_diff = np.abs(err_change)
tracks_shift = np.all(fit_diff < tol)
same_residuals = np.all(err_diff < tol)
shift_check = {"逐条核对": trace, "拟合值跟着读数走": tracks_shift, "残差不变": same_residuals}
shift_check
# 再试一次。只在副本里将selected改为只选Ⅰ的A，重跑问题6和7，原来两项判断还成立吗？
