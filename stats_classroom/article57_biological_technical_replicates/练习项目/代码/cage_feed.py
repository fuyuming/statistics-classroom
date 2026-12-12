# 统计课堂57｜第14课实验设计 · 生物学重复与技术重复
# 问题：按笼随机分配两种饲料，各4笼，每笼6只。能否把每组24只都当作独立重复？
# 教学数据：逐只记录7天体重增量（g）。假设各笼独立，两组笼均值近似正态、等方差。
# 比较方向：添加剂组减普通组。双侧检验，α=0.05。第6节另设新实验的规划参数。
# Spyder工作目录设为“练习项目”，从第1节顺序运行。依赖见requirements.txt。
# UTF-8。结果显示在控制台，默认不保存文件。

# %% 1. 准备｜读入小鼠增重数据，确认实验单位（表1）
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats

# CSV一行是一只小鼠，表1一行是一笼。按笼随机分配饲料。
if "__file__" in globals():
    project = Path(__file__).resolve().parents[1]
else:
    project = Path.cwd()
if not (project / "数据/cage_feed.csv").is_file():
    project = project.parent  # 也支持当前目录为“代码”
csv_path = project / "数据/cage_feed.csv"
if not csv_path.is_file():
    raise FileNotFoundError("请完整解压，把Spyder工作目录设为“练习项目”，再从第1节开始。")
data = pd.read_csv(csv_path)
if data.isna().any().any():
    raise ValueError("本练习不含缺失值，请先核对CSV；不自动删除记录。")
print(data.head(6).to_string(index=False))
# 按饲料和笼号分组，保留分组列和原表顺序。每笼一个均值，对应表1最后一列。
by_cage = data.groupby(["treatment", "cage"], as_index=False, sort=False)
cage_means = by_cage["weight_gain_g"].mean()
print(cage_means.to_string(index=False))
control = "普通饲料"
treated = "添加剂饲料"
alpha = 0.05
SHOW_FIGURE = True

# %% 2. 手动计算｜按笼求均数差、标准误和置信区间（式1）
# loc按饲料筛选笼均值。a、b各含4个值，式（1）用这两个向量的长度作分母。
a = cage_means.loc[cage_means.treatment == control, "weight_gain_g"]
b = cage_means.loc[cage_means.treatment == treated, "weight_gain_g"]
na = len(a)
nb = len(b)
difference = b.mean() - a.mean()
# ddof=1使样本方差分母为n−1；加权合并用各自的自由度。
var_a = a.var(ddof=1)
var_b = b.var(ddof=1)
df = na + nb - 2
pooled_variance = ((na - 1) * var_a + (nb - 1) * var_b) / df
se = np.sqrt(pooled_variance * (1 / na + 1 / nb))
t_value = difference / se
# sf为t分布右尾概率；对称分布的双侧P再乘2。
p_value = 2 * stats.t.sf(abs(t_value), df)
# ppf返回分位点。双侧alpha=.05，正侧临界值的累计概率=.975。
critical = stats.t.ppf(1 - alpha / 2, df)
ci_low = difference - critical * se
ci_high = difference + critical * se
# 保留结果表，便于与第4节的错误算法逐列对照。
cage_result = {"unit": "按笼", "n_A": na, "n_B": nb, "diff": difference,
               "SE": se, "t": t_value, "df": df, "P": p_value, "low": ci_low, "high": ci_high}
print(f"A均值={a.mean():.6f} g，B均值={b.mean():.6f} g，合并方差={pooled_variance:.8f} g²")
print(pd.DataFrame([cage_result]).to_string(index=False))

# %% 3. 调用函数｜核对两独立样本t检验
# ttest_ind比较独立样本。b放在前面，equal_var=True采用合并方差，two-sided指定双侧。
native = stats.ttest_ind(b, a, equal_var=True, alternative="two-sided")
# statistic、df、pvalue分别为t值、自由度和双侧P值。区间两端为low、high。
native_ci = native.confidence_interval(confidence_level=1 - alpha)
print(f"t={native.statistic:.6f}, df={native.df:g}, P={native.pvalue:.8g}")
print(f"{1-alpha:.0%} CI=({native_ci.low:.6f}, {native_ci.high:.6f}) g")

# %% 4. 错误对照｜把同笼小鼠当作独立重复（表2）
# 以下直接取每只小鼠的记录，分母改成每组的小鼠数，同笼观察的相关性被忽略。
mouse_a = data.loc[data.treatment == control, "weight_gain_g"]
mouse_b = data.loc[data.treatment == treated, "weight_gain_g"]
mouse_na = len(mouse_a)
mouse_nb = len(mouse_b)
mouse_df = mouse_na + mouse_nb - 2
mouse_difference = mouse_b.mean() - mouse_a.mean()
mouse_var_a = mouse_a.var(ddof=1)
mouse_var_b = mouse_b.var(ddof=1)
mouse_pooled = ((mouse_na - 1) * mouse_var_a + (mouse_nb - 1) * mouse_var_b) / mouse_df
mouse_se = np.sqrt(mouse_pooled * (1 / mouse_na + 1 / mouse_nb))
mouse_native = stats.ttest_ind(mouse_b, mouse_a, equal_var=True)
mouse_ci = mouse_native.confidence_interval(confidence_level=1 - alpha)
mouse_result = {"unit": "按鼠误算", "n_A": mouse_na, "n_B": mouse_nb,
                "diff": mouse_difference, "SE": mouse_se, "t": mouse_native.statistic,
                "df": mouse_df, "P": mouse_native.pvalue, "low": mouse_ci.low, "high": mouse_ci.high}
comparison = pd.DataFrame([cage_result, mouse_result])
print(comparison.to_string(index=False))
print(f"误算的SE为按笼分析的{mouse_se / se:.1%}。饲料按笼分配，推断用第一行。")

# %% 5. 改动练习｜改变1号笼的增重记录
# 只改副本。把0.5改成0后重跑本节，与第2节核对。
variant_shift_g = 0.5
variant = data.copy()
in_c1 = variant.cage == "C1"
variant.loc[in_c1, "weight_gain_g"] += variant_shift_g
variant_by_cage = variant.groupby(["treatment", "cage"], as_index=False)
variant_means = variant_by_cage["weight_gain_g"].mean()
variant_a = variant_means.loc[variant_means.treatment == control, "weight_gain_g"]
# 添加剂组b仍用原来的4个笼均值。普通组均数只改变 variant_shift_g / na。
variant_difference = b.mean() - variant_a.mean()
variant_pooled = ((na - 1) * variant_a.var(ddof=1) + (nb - 1) * var_b) / df
variant_se = np.sqrt(variant_pooled * (1 / na + 1 / nb))
variant_test = stats.ttest_ind(b, variant_a, equal_var=True)
variant_result = pd.Series({"change_A": variant_a.mean() - a.mean(), "diff": variant_difference,
                            "SE": variant_se, "t": variant_test.statistic, "df": variant_test.df,
                            "P": variant_test.pvalue})
print(variant_result)

# %% 6. 样本量规划｜每组至少需要几笼（图2）
# 新实验每笼6只；计划识别的差和各笼均值的标准差都用g表示。
delta = 0.30  # 改成0.20重跑，比较两次所需的最小笼数。
sd_cage_mean = 0.25
planning_alpha = 0.05
target_power = 0.80
# 第一步，试算每组2至100笼的功效。先跟着每组3笼的例子看一遍。
candidate_n = np.arange(2, 101)  # 包含2，不含101。每个数是每组独立笼数。
candidate_power = []
for trial_n in candidate_n:
    # 自由度是两组笼数之和减2。每组3笼时，自由度为4。
    df_plan = 2 * trial_n - 2
    # 式（1）换用规划时假设的标准差。真实差异除以标准误得到非中心参数。
    planning_se = sd_cage_mean * np.sqrt(2 / trial_n)
    ncp = delta / planning_se
    # 假设两组无差异，用普通t分布确定界值，左右两端各留alpha/2。
    cutoff = stats.t.ppf(1 - planning_alpha / 2, df_plan)
    # 真实差异为delta时，统计量服从非中心t分布。cdf算左尾，sf算右尾。
    left = stats.nct.cdf(-cutoff, df_plan, ncp)
    right = stats.nct.sf(cutoff, df_plan, ncp)
    candidate_power.append(left + right)  # 按笼数顺序存入两端概率之和。
# 转成数组后，可以一次比较所有功效。两个数组的相同位置对应同一个方案。
candidate_power = np.array(candidate_power)
n = 3
# 条件选出3笼的功效。[0] 取筛选结果中的第一个数，Python从0开始编号。
power_at_3 = candidate_power[candidate_n == n][0]
print(f"希望识别的差异={delta:.2f} g，笼均值标准差={sd_cage_mean:.2f} g。")
print(f"每组{n}笼，功效={power_at_3:.7f}（{power_at_3:.1%}）。")

# 第二步，flatnonzero 找出达标的位置。用第一个位置查回最小笼数。
passed = np.flatnonzero(candidate_power >= target_power)
first_pass = None  # 每次重新查找。没有达标方案时保留空值。
if len(passed) == 0:
    print(f"每组试到{max(candidate_n)}笼，仍未达到{target_power:.0%}的目标功效。")
else:
    first = passed[0]
    first_pass = candidate_n[first]
    # 先看少一笼时的功效，才能说明为什么这是最小笼数。
    if first > 0:
        print(f"少一笼 | 每组{candidate_n[first - 1]}笼，功效={candidate_power[first - 1]:.7f}。")
    print(f"达到{target_power:.0%}目标，每组最少{first_pass}笼，功效={candidate_power[first]:.7f}。")
    print(f"两组合计{2 * first_pass}笼，每笼6只，共{2 * first_pass * 6}只。")

# %% 7. 绘图｜重现正文图1和图2
# 图1来自原CSV。图2固定使用正文两组规划参数，便于和第6节自行修改的结果比较。
if SHOW_FIGURE:
    # 让Python找到配套绘图文件。两个函数都写在本项目的代码文件夹里。
    code_dir = str(project / "代码")
    if code_dir not in sys.path:
        sys.path.insert(0, code_dir)
    from plot_cage_feed import plot_cages
    from plot_power import plot_power
    print("第7节 | 重画原文图1和图2。下列两行是原文的两种假设。")
    plot_cages(data, show=True)
    plot_power(show=True)
