# 统计课堂69：正交设计与交互作用（UTF-8）
# 目标：先生成并分配8种方案，再用教材数据核对差中差、平方和与F检验。
# 数据来源：颜艳、王彤《医学统计学》第5版例11-4，教材表11-16；同目录 snail_l8.csv。
# 环境：Python 3，需安装 pyDOE3、numpy、pandas、scipy、statsmodels（见 requirements.txt）。
# 运行：在 Spyder 中打开本文件，按 # %% 逐节运行，或从本目录运行 python3 run69.py。
# 查看：在 Spyder 的变量浏览器查看命名对象。命令行执行只验算，默认不显示结果。

# %% 问题1：用pyDOE3从零生成L8设计
import numpy as np
import pandas as pd
from pyDOE3 import fracfact
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

# 图1中AB和CD共用一列。低、高用-1和+1表示时，A×B=C×D。
# 由于C的平方为1，两边同时乘C，得到D=A×B×C。
# 'a b c abc' 告诉软件，先排A、B、C的8种组合，第四列由前三列相乘得到。
fractional_matrix = fracfact("a b c abc")
fractional_matrix

# 本例生成的行序已经与教材一致。每列把-1换成第1档、+1换成第2档。
A_code = np.where(fractional_matrix[:, 0] == -1, 1, 2)
B_code = np.where(fractional_matrix[:, 1] == -1, 1, 2)
C_code = np.where(fractional_matrix[:, 2] == -1, 1, 2)
D_code = np.where(fractional_matrix[:, 3] == -1, 1, 2)
# 比较档号。两因素同档记1，异档记2。
AB_code = np.where(A_code == B_code, 1, 2)
AC_code = np.where(A_code == C_code, 1, 2)
BC_code = np.where(B_code == C_code, 1, 2)
run_numbers = np.arange(1, 9)

# 这里按教材列序排成 A、B、AB、C、AC、BC、D，便于逐行核对。
design_codes = pd.DataFrame({"A": A_code, "B": B_code, "AB": AB_code,
                             "C": C_code, "AC": AC_code, "BC": BC_code,
                             "D": D_code})
design_codes.index = run_numbers
design_codes.index.name = "run"
design_codes

# %% 问题2：怎样将8种方案随机分给8个泥盒？
# A、B、C、D分别对应温度、含氧量、含水量和pH；先准备每一列的实际水平。
temp_levels = np.array([5, 25])
oxygen_levels = np.array([0.5, 5.0])
water_levels = np.array([10, 30])
ph_levels = np.array([6, 8])

# 代码1/2是档号，所以用档号减1作为NumPy下标，得到实际测量条件。
temp = temp_levels[A_code - 1]
oxygen = oxygen_levels[B_code - 1]
water = water_levels[C_code - 1]
ph = ph_levels[D_code - 1]

actual_design = pd.DataFrame({"run": run_numbers, "temp": temp,
                              "oxygen": oxygen, "water": water, "ph": ph,
                              "A": A_code, "B": B_code, "AB": AB_code,
                              "C": C_code, "AC": AC_code, "BC": BC_code,
                              "D": D_code})
actual_design

# 把方案随机分配给8个可独立设置条件的泥盒。每个方案恰好抽中一次。
# 用种子69复现本次抽签。比较三种语言生成的方案时，先按run排序。
# permutation 将所有方案号打乱一次。返回的第一个数是1号盒的方案号。
np.random.seed(69)
assignment_order = np.random.permutation(run_numbers)
# 方案号从1开始，iloc的位置从0开始。
positions = assignment_order - 1
assigned_design = actual_design.iloc[positions]
assigned_design = assigned_design[["run", "temp", "oxygen", "water", "ph"]]
sheet = assigned_design.copy()
box_numbers = np.arange(1, 9)
sheet.insert(0, "box", box_numbers)
# 试验后按盒号填写每盒的产卵总数。缺失值表示尚未观察。
sheet["eggs"] = np.nan
sheet = sheet.reset_index(drop=True)
sheet
# 需要保存本次分配时，可取消下一行注释，不覆盖教材数据。
# sheet.to_csv("my_plan.csv", index=False)

# %% 问题3：CSV中的8行是否与排好的设计逐列一致？
# 先完整读入原始表，确认run、四个实际因素和产卵数都在输入中。
snail_data = pd.read_csv("snail_l8.csv")
snail_data

# 按run排序后再比较，避免执行顺序变化时把不同方案错配。
snail_by_run = snail_data.sort_values("run")
snail_by_run = snail_by_run.reset_index(drop=True)
design_by_run = actual_design.sort_values("run")
design_by_run = design_by_run.reset_index(drop=True)
factor_columns = ["run", "temp", "oxygen", "water", "ph"]
csv_factors = snail_by_run[factor_columns]
design_factors = design_by_run[factor_columns]
factor_match = csv_factors.equals(design_factors)

# True 表示该列8行均与设计一致。若有 False，先按 run 查明差异再往下算。
run_match = csv_factors["run"].equals(design_factors["run"])
temp_match = csv_factors["temp"].equals(design_factors["temp"])
oxygen_match = csv_factors["oxygen"].equals(design_factors["oxygen"])
water_match = csv_factors["water"].equals(design_factors["water"])
ph_match = csv_factors["ph"].equals(design_factors["ph"])
column_match = pd.DataFrame({"column": factor_columns,
                             "csv_equals_design": [run_match, temp_match,
                                                    oxygen_match, water_match,
                                                    ph_match]})
column_match
factor_match

# %% 问题4：怎样从产卵数算出4个条件均数、两个温度效应和差中差？
# 先按含氧量分组、再按温度分列求均数；unstack把温度水平展开为列。
condition_groups = snail_by_run.groupby(["oxygen", "temp"], sort=True)
condition_eggs = condition_groups["eggs"]
condition_means_long = condition_eggs.mean()
condition_means = condition_means_long.unstack("temp")
condition_means

# 每个含氧量下，25℃均数减5℃均数，得到两组产卵数的均数差。
temperature_difference = condition_means[25] - condition_means[5]
temperature_difference

# 高含氧量下的均数差减低含氧量下的均数差。这个差中差也可能含有CD的影响。
interaction_difference = temperature_difference.loc[5.0] - temperature_difference.loc[0.5]
interaction_difference
# 对照图4，低氧和高氧两行的均数差分别为+3、−7枚，差中差为−10枚。

# %% 问题5：第3、5、6列的两档合计、平方和和F检验怎样核对？
# 先把教材第3、5、6列放回数据；每列两档各有4行，按列水平分组求合计。
analysis_data = snail_by_run.copy()
analysis_data["AB"] = design_by_run["AB"].to_numpy()
analysis_data["AC"] = design_by_run["AC"].to_numpy()
analysis_data["BC"] = design_by_run["BC"].to_numpy()
effect_columns = ["AB", "AC", "BC"]
# 循环按AB、AC、BC依次取列。每轮算一列，append把这一列的结果存为一行。
effect_summaries = []
for effect_name in effect_columns:
    effect_groups = analysis_data.groupby(effect_name, sort=True)
    groups_of_eggs = effect_groups["eggs"]
    effect_totals = groups_of_eggs.sum()
    # loc按档号取值。1为同档，2为异档。
    level1_total = effect_totals.loc[1]
    level2_total = effect_totals.loc[2]
    # 两组各有4行，因此该列平方和为两组总数之差的平方除以8。
    total_difference = level1_total - level2_total
    effect_ss = total_difference ** 2 / 8
    effect_summaries.append({"column": effect_name,
                             "level1_total": level1_total,
                             "level2_total": level2_total,
                             "SS": effect_ss})
effect_summary = pd.DataFrame(effect_summaries)
effect_summary

# 用列名查找上一张表的平方和。第5、6列未安排要研究的效应。
# 假设它们代表的交互可以忽略，才能将两列的变异合并估计误差。
ss_by_column = effect_summary.set_index("column")
ab_ss = ss_by_column.at["AB", "SS"]
ac_ss = ss_by_column.at["AC", "SS"]
bc_ss = ss_by_column.at["BC", "SS"]
error_ss = ac_ss + bc_ss
error_df = 2
error_ms = error_ss / error_df

# 第3列只有1个自由度。sf给出相应F分布的右尾概率。
ab_ms = ab_ss
ab_f = ab_ms / error_ms
ab_p = stats.f.sf(ab_f, 1, error_df)
ab_test = pd.DataFrame({"SS_AB": [ab_ss], "df_AB": [1], "MS_AB": [ab_ms],
                        "SSE_AC_plus_BC": [error_ss], "df_error": [error_df],
                        "MSE": [error_ms], "F": [ab_f], "P": [ab_p]})
ab_test

# %% 问题6：含四个主效应和temp:oxygen的完整ANOVA表怎样读取？
# C()把数字水平当作分类变量；*展开为两个主效应及temp:oxygen交互项。
# 该模型对应“温度、含氧量、含水量、pH和温度×含氧量”，P值以误差独立、同方差且近似正态为前提。
anova_data = analysis_data
model_specification = smf.ols(
    "eggs ~ C(temp) * C(oxygen) + C(water) + C(ph)", data=anova_data)
fitted_model = model_specification.fit()

# 先看完整方差分析表。此例L8各列正交，各项的Ⅰ型平方和等于对应列的平方和。
# 第5、6列合入误差。AB和CD共用第3列，假定CD可忽略时才把差异归给AB。
anova_table = anova_lm(fitted_model, typ=1)
anova_table

# 完整表看清后，再提取交互项的平方和、F和P，用于对照正文的第3列检验。
interaction_row_name = "C(temp):C(oxygen)"
interaction_test = anova_table.loc[interaction_row_name, ["sum_sq", "df", "F", "PR(>F)"]]
interaction_test

# 从模型交互项的 PR(>F) 列读出P值。alpha 是分析前选定的检验水准。
# 在上述模型假定下，True 表示拒绝“两个含氧量下温度效应相同”的原假设。
p_model = interaction_test["PR(>F)"]
alpha = 0.05
reject_null = p_model < alpha
p_model
reject_null

# %% 问题7：补第9种方案后，AB和CD两种解释如何逐行比较？
# 第9行用来比较AB与CD的分组，产卵数用NaN表示尚未观测。
new_design = pd.DataFrame({"run": [9], "temp": [5], "oxygen": [0.5],
                           "water": [10], "ph": [8], "eggs": [np.nan]})

# 只用实际因素和原始读数保留原8行，再接上无读数的新设计。
original_for_comparison = snail_by_run[["run", "temp", "oxygen", "water", "ph", "eggs"]]
comparison_with_new = pd.concat([original_for_comparison, new_design], ignore_index=True)
# 把实际水平映射回各因素自己的1/2档后再判断同档，不能直接比较不同单位的数值。
temp_code_map = pd.Series([1, 2], index=temp_levels)
oxygen_code_map = pd.Series([1, 2], index=oxygen_levels)
water_code_map = pd.Series([1, 2], index=water_levels)
ph_code_map = pd.Series([1, 2], index=ph_levels)
comparison_with_new["A_code"] = comparison_with_new["temp"].map(temp_code_map)
comparison_with_new["B_code"] = comparison_with_new["oxygen"].map(oxygen_code_map)
comparison_with_new["C_code"] = comparison_with_new["water"].map(water_code_map)
comparison_with_new["D_code"] = comparison_with_new["ph"].map(ph_code_map)
comparison_with_new["AB_same"] = comparison_with_new["A_code"] == comparison_with_new["B_code"]
comparison_with_new["CD_same"] = comparison_with_new["C_code"] == comparison_with_new["D_code"]
comparison_with_new

# 变式：手动把上面的新行pH从8改回6，再从本节开头重跑；此时第9行AB_same和CD_same都应为True。
