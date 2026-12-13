# 统计课堂59｜从完全随机设计到随机区组设计
# UTF-8。Spyder工作目录选“练习项目”，从第1节依次执行，或按F5运行全部。
# 图1和20个断裂力是教学示例。表4为《医学统计学》第5版例4-3、例4-4的出生体重数据。
# 依赖见requirements.txt。在IPython控制台输入对象名即可查看结果，如 comparison。默认显示图，不写文件。

# %% 1. 分五天做实验，第一天都高一点会怎样？（图1）
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats

# 先自己抽一次签。default_rng固定种子，permutation把手里的签随机打乱。
rng = np.random.default_rng(12)
trt = np.array(["A", "B", "C", "D"])
tickets = np.repeat(trt, 5)             # 每种处理各5张
random_crd = rng.permutation(tickets).reshape(5, 4)
random_crd
# 按天分区组时，每天只把四张不同的签打乱一次。每行都会有A、B、C、D。
random_rcbd = np.array([rng.permutation(trt) for day in range(5)])
random_rcbd

# 各软件抽签结果可以不同。下面换回图1保存的两张随机分配表，方便逐格核对。
# 每行四个字母代表同一天的四个测试位置。
crd = np.array([list("ADCA"), list("DCDB"), list("CDCB"), list("BABC"), list("AADB")])
rcbd = np.array([list("BDAC"), list("DCAB"), list("DACB"), list("ADBC"), list("ABDC")])
# join 把每行四个字母连在一起。左列是完全随机设计，右列是随机区组设计，每行对应一天。
schedule = pd.DataFrame({"完全随机设计": ["".join(row) for row in crd],
                         "随机区组设计": ["".join(row) for row in rcbd]},
                        index=["第1天", "第2天", "第3天", "第4天", "第5天"])
schedule

# 只改这个数，再运行第1至3节。Python从0计数，所以[0]是第一天。
shift_N = 10
# np.sum对条件为真的位置计数。当天有几个A读数变了？全部A有几个？
a_left = shift_N * np.sum(crd[0] == "A") / np.sum(crd == "A")
b_left = shift_N * np.sum(crd[0] == "B") / np.sum(crd == "B")
a_right = shift_N * np.sum(rcbd[0] == "A") / np.sum(rcbd == "A")
b_right = shift_N * np.sum(rcbd[0] == "B") / np.sum(rcbd == "B")
design_sensitivity = pd.DataFrame({
    "首日增加量_N": [shift_N, shift_N],
    "B减A变化_N": [b_left - a_left, b_right - a_right]
}, index=["完全随机设计", "随机区组设计"])
design_sensitivity
# 观察最后一列。同一天的共同变化，在两种实验方案里分别给B减A带来多大变化？

# %% 2. 20个试件的断裂力，怎样按日期和处理分析？（表1、表2）
# 整文件运行按脚本位置找数据。单独分节运行时，从项目工作目录找。
project = Path.cwd()
if "__file__" in globals():
    project = Path(__file__).resolve().parents[1]
elif project.name == "代码":
    project = project.parent
# force.csv沿用图1右边的分配。plots为位置编号，force_N是断裂力，单位为牛顿。
force = pd.read_csv(project / "数据" / "force.csv")
force_head = force.head(4)
force_head
# crosstab按日期和处理计数。每格恰好有一件，才能直接用pivot把处理排成四列。
force_counts = pd.crosstab(force["block"], force["trt"])
force_counts
force_table = force.pivot(index="block", columns="trt", values="force_N")
force_table

# 表1中每一行代表一天，每一列代表一种处理。比较各行均数和各列均数。
days, treatments = force_table.shape
day_means = force_table.mean(axis=1)
force_means = force_table.mean(axis=0)
grand_N = force["force_N"].mean()
day_means
force_means
# 每天有4件，每种处理有5件。各组均数偏离总均数多少，要按对应件数加权。
ss_day = treatments * ((day_means - grand_N) ** 2).sum()
ss_trt = days * ((force_means - grand_N) ** 2).sum()
ss_total = ((force["force_N"] - grand_N) ** 2).sum()
# 完整且均衡时，扣除日期和处理两项，剩下的就是加性模型的误差平方和。
ss_error = ss_total - ss_day - ss_trt
df_day = days - 1
df_trt = treatments - 1
df_error = len(force) - 1 - df_day - df_trt
ms_day = ss_day / df_day
ms_trt = ss_trt / df_trt
ms_error = ss_error / df_error
f_day = ms_day / ms_error
f_trt = ms_trt / ms_error
# sf取F分布右尾的概率。误差作为分母，本身没有F和P，用空值占位。
anova_force = pd.DataFrame({
    "df": [df_day, df_trt, df_error],
    "SS": [ss_day, ss_trt, ss_error],
    "MS": [ms_day, ms_trt, ms_error],
    "F": [f_day, f_trt, np.nan],
    "P": [stats.f.sf(f_day, df_day, df_error),
          stats.f.sf(f_trt, df_trt, df_error), np.nan]
}, index=["日期", "处理", "误差"])
anova_force
# 读“处理”这一行。四种处理的平均断裂力有无差异？每格只有一件，不能单独估计交互作用。

# %% 3. 第一天的共同偏移对处理F有什么影响？（表3）
# 复制原表再修改。loc选出第1天的4个试件，其余16件不变。
changed = force.copy()
day1 = changed["block"] == 1
changed.loc[day1, "force_N"] += shift_N
after = changed.groupby("trt")["force_N"].mean()
mean_change = pd.DataFrame({"原均数_N": force_means, "新均数_N": after,
                            "增量_N": after - force_means})
mean_change
difference_N = pd.Series({"原差值": force_means["B"] - force_means["A"],
                          "新差值": after["B"] - after["A"]})
difference_N

# 还看103号。map按编号把各自的处理均数、日期均数填回每一件。
# 模型给出的拟合值是处理均数加上当天相对于总均数的偏移。
fit_original = force["trt"].map(force_means) + force["block"].map(day_means) - grand_N
new_day_means = changed.groupby("block")["force_N"].mean()
new_grand = changed["force_N"].mean()
fit_changed = changed["trt"].map(after) + changed["block"].map(new_day_means) - new_grand
is103 = force["plots"] == 103
case103 = pd.DataFrame({
    "实测_N": [force.loc[is103, "force_N"].item(), changed.loc[is103, "force_N"].item()],
    "拟合_N": [fit_original[is103].item(), fit_changed[is103].item()]
}, index=["原始", "改后"])
case103["残差_N"] = case103["实测_N"] - case103["拟合_N"]
case103
# 两次各算一遍平方和。处理差和所有残差都没变，看看哪一项吸收了变化。
ss_day_new = treatments * ((new_day_means - new_grand) ** 2).sum()
ss_trt_new = days * ((after - new_grand) ** 2).sum()
ss_error_new = ((changed["force_N"] - fit_changed) ** 2).sum()
ss_change = pd.DataFrame({"原平方和": [ss_day, ss_trt, ss_error],
                          "改后平方和": [ss_day_new, ss_trt_new, ss_error_new]},
                         index=["日期", "处理", "误差"])
ss_change

# 用同一批读数暂时遮住日期，拟合值就只剩处理均数。正式分析仍须保留设计中的日期。
ignore_old = force["force_N"] - force["trt"].map(force_means)
ignore_new = changed["force_N"] - changed["trt"].map(after)
df_ignore = len(force) - treatments  # 只估计4个处理均数，剩16个自由度
mse_old = np.array([(ignore_old ** 2).sum() / df_ignore, ms_error])
mse_new = np.array([(ignore_new ** 2).sum() / df_ignore, ss_error_new / df_error])
f_old = ms_trt / mse_old
f_new = (ss_trt_new / df_trt) / mse_new
force_compare = pd.DataFrame({"原误差均方": mse_old, "改后误差均方": mse_new,
                              "原处理F": f_old, "改后处理F": f_new},
                             index=["忽略日期", "保留日期"])
force_compare
# 看最后两列。处理均方相同，为什么第一行的F从5.24降到2.83？

# %% 4. 怎样确认每个区组各有A、B、C一人？
birth = pd.read_csv(project / "数据" / "birth_weight.csv")
birth_head = birth.head()    # 每行一名孕妇；weight单位为g。
birth_head

# crosstab按区组、补充剂交叉计数。每格应当只有一人。
counts = pd.crosstab(birth["block"], birth["supplement"])
counts

# %% 5. 同一区组内先相减，再平均（表4、图2）
# pivot用区组编号作行名，补充剂作列名，每格放该新生儿的出生体重。
wide = birth.pivot(index="block", columns="supplement", values="weight")
diff_BA = wide["B"] - wide["A"]
table4 = wide.assign(B_minus_A=diff_BA)
table4
block_mean = wide.mean(axis=1)       # 横向平均，每个区组得到一个均数
treat_mean = wide.mean(axis=0)       # 纵向平均，每种补充剂得到一个均数
grand = birth["weight"].mean()
block_means = block_mean.rename("区组均数_g")
treat_means = treat_mean.rename("处理均数_g")
block_means
treat_means
contrast = diff_BA.mean()
contrast_check = pd.Series({"先逐区组相减再平均_g": contrast,
                            "先按处理求平均再相减_g": treat_mean["B"] - treat_mean["A"]})
contrast_check

# %% 6. 均数差没变，标准误为什么变了？（表5、式1）
# map把每位母亲所属处理组的均数填回对应行。保留区组还要加该区组的偏移。
fit0 = birth["supplement"].map(treat_mean)
offset = birth["block"].map(block_mean) - grand
fit1 = fit0 + offset
res0 = birth["weight"] - fit0
res1 = birth["weight"] - fit1
# 两个条件同时成立用 &。loc 按条件选中第9区组的A，to_numpy 取出数值供下表使用。
is_9A = (birth["block"] == 9) & (birth["supplement"] == "A")
case9A = pd.DataFrame({"实测_g": birth.loc[is_9A, "weight"].to_numpy(),
                       "忽略区组拟合_g": fit0[is_9A].to_numpy(),
                       "忽略区组残差_g": res0[is_9A].to_numpy(),
                       "保留区组拟合_g": fit1[is_9A].to_numpy(),
                       "保留区组残差_g": res1[is_9A].to_numpy()})
case9A

# ** 2把每个残差各自平方，sum相加。两个元素依次对应忽略、保留区组。
sse = np.array([(res0 ** 2).sum(), (res1 ** 2).sum()])
n_block, k = wide.shape             # 区组数和处理数
df0 = len(birth) - k                # 估计k个处理均数
df1 = df0 - (n_block - 1)           # 区组的偏移之和为0
df = np.array([df0, df1])
mse = sse / df
se = np.sqrt(2 * mse / n_block)     # 两个均数各贡献一份MSE/10
comparison = pd.DataFrame({"SSE": sse, "df": df, "MSE": mse, "SE": se},
                          index=["忽略区组", "保留区组"])
comparison.round(4)
# 最后一列是B减A的标准误。两行来自同一批数据，正式分析保留区组。

# %% 7. 整体F、事先指定的一对、全部三对各回答什么？
# 完整均衡设计下，每个处理均数来自n_block人。除以k-1得到补充剂均方。
ss_treat = n_block * ((treat_mean - grand) ** 2).sum()
ms_treat = ss_treat / (k - 1)
f_stat = ms_treat / mse[1]          # [1]取保留区组的误差均方
p_value = stats.f.sf(f_stat, k - 1, df1)   # sf给出F分布的右尾概率
overall_F = pd.Series({"F": f_stat, "df1": k - 1, "df2": df1, "P": p_value})
overall_F

# 单个95%区间两侧各留2.5%。ppf输入左侧累计概率，返回临界值。
t_cut = stats.t.ppf(0.975, df1)
margin = t_cut * se[1]
specified_BA = pd.Series({"difference_g": contrast,
                          "lower_g": contrast - margin,
                          "upper_g": contrast + margin})
# 三对一起比较时，取学生化极差分布的95%分位数。均衡设计的半宽为q乘根号下MSE/n。
q_cut = stats.studentized_range.ppf(0.95, k, df1)
half = q_cut * np.sqrt(mse[1] / n_block)
# 各组均数按字母取值。每轮用前一个字母减后一个，保存差值和同时区间两端。
tukey_rows = []
for high, low in [("B", "A"), ("C", "A"), ("C", "B")]:
    difference = treat_mean[high] - treat_mean[low]
    # 用均数差的绝对值求q。sf返回三对同时比较的调整P值。
    q_value = abs(difference) / np.sqrt(mse[1] / n_block)
    adjusted_p = stats.studentized_range.sf(q_value, k, df1)
    tukey_rows.append([f"{high}-{low}", difference,
                       difference - half, difference + half, adjusted_p])
tukey_intervals = pd.DataFrame(tukey_rows,
                               columns=["contrast", "difference_g", "lower_g", "upper_g", "p_adjusted"])
specified_BA
tukey_intervals
# 两张表里B减A的差值相同。请比较单个区间和同时区间的宽度。

# 再看p_adjusted。哪些处理可以标同一个字母？与正文对照时注意A减B和B减A的方向。

# %% 8. 看图（可选）。关闭弹出的绘图窗口后，程序结束。
show_figures = True
if show_figures:
    sys.path.insert(0, str(project / "代码"))
    from plot_blocks import draw_all
    draw_all(crd, rcbd, wide)
