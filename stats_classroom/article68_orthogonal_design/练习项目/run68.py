# 统计课堂68　正交试验设计（UTF-8）
# 目标是用9种方案比较开始时间、时长和速度的主效应，再判断哪些效应不能区分。
# 数据取自颜艳、王彤主编《医学统计学》第5版第529—530页，表31-5、表31-6。
# Python，需安装 numpy、pandas、scipy、statsmodels。
# 用 Spyder 打开练习项目文件夹，将其设为工作目录。按 # %% 顺序运行各节，也可按 F5 跑完整稿。
# 在变量浏览器双击下方对象，或在 IPython 控制台单独输入对象名。命令行执行 python run68.py 默认不打印结果。
# 先看 plan 中的9种方案，再读 anova_fit 完整表，最后用 hand_start 核对开始时间的检验。
# 第7节查看 comparison_with_new 的最后两列。所有结果留在当前会话，不另存文件。

# %% 问题1：L9表怎样安排3个三水平因素？
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm

# 每行是一个标准L9编码；三列分别是A、B、C的1/2/3档。
standard_l9 = np.array([[1, 1, 1], [1, 2, 2], [1, 3, 3],
                        [2, 1, 3], [2, 2, 1], [2, 3, 2],
                        [3, 1, 2], [3, 2, 3], [3, 3, 1]])
start_levels = np.array([10, 20, 30])
duration_levels = np.array([20, 30, 40])
speed_levels_plan = np.array([4, 8, 6])
# 第1、2、4列的编码从1开始，NumPy数组下标从0开始，因此先减1再取相应的实际水平。
plan_start = start_levels[standard_l9[:, 0] - 1]
plan_duration = duration_levels[standard_l9[:, 1] - 1]
plan_speed = speed_levels_plan[standard_l9[:, 2] - 1]
plan = pd.DataFrame({"start_min": plan_start, "duration_min": plan_duration,
                     "speed_kmh": plan_speed})
n_plan = len(plan)
plan.index = np.arange(1, n_plan + 1)
plan.index.name = "standard_run"
plan

# %% 问题2：怎样核对两两搭配，再随机安排执行次序？
# 以水平为行列计数。每个3×3表的9格都为1，就配齐了这一对因素的所有搭配。
start_duration_count = pd.crosstab(plan["start_min"], plan["duration_min"])
start_speed_count = pd.crosstab(plan["start_min"], plan["speed_kmh"])
duration_speed_count = pd.crosstab(plan["duration_min"], plan["speed_kmh"])
start_duration_count
start_speed_count
duration_speed_count
# 位置从0起，方案编号从1起。打乱执行次序时，保留原来的编号。
rng = np.random.default_rng(6801)
plan_run_ids = np.arange(n_plan)
random_order = rng.permutation(plan_run_ids)
randomized_plan = plan.iloc[random_order].copy()
randomized_plan["run"] = randomized_plan.index
random_order
randomized_plan

# %% 问题3：同一方案的3个AUC怎样合成一个方案均数？
# 先在变量浏览器查看 dat 的9行原始记录，确认末三列为同一方案下的3个读数。
dat = pd.read_csv("exercise_l9.csv")
dat
response_columns = ["auc1", "auc2", "auc3"]
three_readings = dat[response_columns]
# axis=1横着算每行三个读数的均值。这里要求三列读数齐全。
dat["auc"] = three_readings.mean(axis=1, skipna=False)
dat[["run", "start_min", "duration_min", "speed_kmh", "auc"]]

# %% 问题4：各水平的平均响应怎样比较？
# groupby按数值排序，且分组对象、取列、求均数分开，便于新手逐步查看。
start_groups = dat.groupby("start_min", sort=True)
start_auc = start_groups["auc"]
start_means = start_auc.mean()
duration_groups = dat.groupby("duration_min", sort=True)
duration_auc = duration_groups["auc"]
duration_means = duration_auc.mean()
speed_groups = dat.groupby("speed_kmh", sort=True)
speed_auc = speed_groups["auc"]
speed_means = speed_auc.mean()
start_means
duration_means
speed_means

# %% 问题5：完整加性方差分析怎样判断主效应？
# C()将数字看作三个类别，避免强加线性趋势。加号只列主效应，模型假定交互可以忽略。
model_specification = smf.ols("auc ~ C(start_min) + C(duration_min) + C(speed_kmh)", data=dat)
fit = model_specification.fit()
# Ⅱ型检验调整另外两个主效应。这里三列两两正交，与R的顺序检验一致。
# 整节执行后，可在控制台输入 anova_fit，查看含残差行的完整表。
anova_fit = anova_lm(fit, typ=2)
anova_fit
# PR(>F)是右尾概率。先看三行各自的P值，再判断是否小于检验水准。
alpha = 0.05
anova_p = anova_fit.loc[["C(start_min)", "C(duration_min)", "C(speed_kmh)"], "PR(>F)"]
anova_significant = anova_p < alpha
anova_significant

# %% 问题6：用A（开始时间）手算平方和和F，怎样核对软件？
# 总均数取9个方案均数的平均。先算每档偏离总均数多少，再逐项平方。
grand_mean = dat["auc"].mean()
start_deviation = start_means - grand_mean
start_squared_deviation = start_deviation ** 2
# 每个开始时间水平有3个方案，故把三个水平偏差平方各乘3后相加。
start_ss = 3 * start_squared_deviation.sum()
# 三个水平的均数偏差受总和约束，A的分子自由度是3-1=2。
start_df = start_means.size - 1
start_ms = start_ss / start_df
# 模型的残差平方和衡量未解释的波动。9个均数扣除截距和三个各占2项的主效应，只余2个自由度。
error_ss = fit.ssr
error_df = int(fit.df_resid)
error_ms = error_ss / error_df
# 两个均方相除得到F。对照第5节的开始时间一行，分母取完整模型的残差均方。
start_f = start_ms / error_ms
# sf是F分布右尾面积；F越大，右尾P越小，用于判断A差异是否超过误差。
start_p = stats.f.sf(start_f, start_df, error_df)
hand_start = pd.DataFrame({"SS": [start_ss], "df": [start_df], "MS": [start_ms],
                           "SSE": [error_ss], "error_df": [error_df],
                           "MSE": [error_ms], "F": [start_f], "P": [start_p]})
hand_start

# %% 问题7：新增第10种方案后，怎样逐行对照设计编码？
# 改动练习：把新方案的速度从6改为4，只重跑本节。观察最后一行两项判断是否仍不同。
new_plan = pd.DataFrame({"run": [10], "start_min": [10], "duration_min": [20],
                         "speed_kmh": [6], "auc": [np.nan]})
# map按实际数值查档号，不把档号硬填进表；AUC等真实测量后再填写。
codes = [1, 2, 3]
start_code_map = pd.Series(codes, index=start_levels)
duration_code_map = pd.Series(codes, index=duration_levels)
new_plan["A_code"] = new_plan["start_min"].map(start_code_map)
new_plan["B_code"] = new_plan["duration_min"].map(duration_code_map)
new_plan["AB_same"] = new_plan["A_code"] == new_plan["B_code"]
new_plan["speed_is_4"] = new_plan["speed_kmh"] == 4
new_plan
# 保留原9行并接上第10行；两列布尔值逐行回答A/B是否同档、速度是否为4。
comparison_with_new = pd.concat([
    dat[["run", "start_min", "duration_min", "speed_kmh"]],
    new_plan[["run", "start_min", "duration_min", "speed_kmh"]]
], ignore_index=True)
comparison_with_new["A_code"] = comparison_with_new["start_min"].map(start_code_map)
comparison_with_new["B_code"] = comparison_with_new["duration_min"].map(duration_code_map)
comparison_with_new["AB_same"] = comparison_with_new["A_code"] == comparison_with_new["B_code"]
comparison_with_new["speed_is_4"] = comparison_with_new["speed_kmh"] == 4
comparison_with_new
# 前9行的两列判断完全相同。最后一行若不同，就给了区分两种解释的新条件。
