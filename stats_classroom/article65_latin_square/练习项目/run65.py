# 统计课堂 65　拉丁方设计，为什么每头牛都吃遍5种饲料还不够？（UTF-8）
# 李春喜等《生物统计学》第6版例10-5，表10-12。每行是一头牛某月的产奶量（kg）。
# 目标是先检查安排，再比较控制牛号、月份后5种饲料的平均月产奶量。
# 在Spyder中选本文件夹为工作目录，从第0节按顺序运行。结果保留在变量浏览器，脚本不改文件。
# 依赖见requirements.txt。也可运行 python3 -i run65.py，输入如 comparison、shown 查看结果。

# %% 0. 怎样排一张新的5×5拉丁方？
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

feeds = np.array(["A", "B", "C", "D", "E"])
k = len(feeds)
# 0到4分别代表5种饲料。下一行向左轮换一格，除以5取余数让编号回到0。
order = np.arange(k)
# [:, None]把序号放成一列，[None, :]放成一行，相加得到5行5列。
base = (order[:, None] + order[None, :]) % k
# 随机置换行、列和处理标签。各语言的随机算法不同，检查每行每列各有一次A到E。
generator = np.random.default_rng(1405)
row_order = generator.permutation(k)
column_order = generator.permutation(k)
feed_order = generator.permutation(feeds)
# 逗号左边选行，右边选列。冒号表示这个方向全选。最后把0到4换为字母。
by_row = base[row_order, :]
by_cell = by_row[:, column_order]
plan = feed_order[by_cell]
plan

# %% 1. 读入教材的实际安排，两个方向是否都平衡？
# plan只用于新试验。已有数据按CSV记录的饲料分析。
x = pd.read_csv("latin_milk.csv")
# 先看前5行。首行是1号牛第1个月吃E，milk_kg表示当月产奶量。
preview = x.head(5)
preview
# 将牛号、月份与饲料声明为分类变量。下面的分类顺序同时用于按字母作减法。
x["cow"] = x["cow"].astype("category")
x["month"] = x["month"].astype("category")
x["feed"] = pd.Categorical(x["feed"], categories=feeds)
cell_check = pd.crosstab(x["cow"], x["month"])
row_check = pd.crosstab(x["cow"], x["feed"])
column_check = pd.crosstab(x["month"], x["feed"])
# notna标出非空单元格。转为数组后，np.all检查每一格的条件是否都成立。
# 三张计数表每格都应是1，才能继续使用完整拉丁方的公式。
present = x.notna()
present_values = present.to_numpy()
cell_counts = cell_check.to_numpy()
cow_counts = row_check.to_numpy()
month_counts = column_check.to_numpy()
n = len(x)
rows_ok = np.all(present_values)
cells_ok = np.all(cell_counts == 1)
cows_ok = np.all(cow_counts == 1)
months_ok = np.all(month_counts == 1)
if n != 25 or not (rows_ok and cells_ok and cows_ok and months_ok):
    raise ValueError("请按表2核对25条记录、缺失值和三个计数表。")
# 在只显示最后一个表达式的交互窗口里，先看原始字段，再看三个方向的计数。
checks = {"原始前5行": preview, "牛与月份": cell_check, "牛与饲料": row_check, "月份与饲料": column_check}
checks

# %% 2. 假设第1月多产50 kg，两种安排各分到多少？
# 只考察额外增加的量，原始产奶量不变。按牛号和月份从题目给定安排取标签。
month_id = x["month"].astype(int)
cow_id = x["cow"].astype(int)
month_values = month_id.to_numpy()
cow_values = cow_id.to_numpy()
block_plan = np.array([
    ["A", "B", "D", "C", "E"],
    ["A", "C", "B", "E", "D"],
    ["C", "B", "A", "D", "E"],
    ["B", "A", "E", "C", "D"],
    ["A", "C", "E", "D", "B"],
])
# block_plan对应图1左图。Python从0开始编号，牛号和月份都要减1。
# 成对取出同一行记录的牛号、月份所指向的饲料字母。
block_order = block_plan[cow_values - 1, month_values - 1]
bonus = 50 * (month_id == 1)
# groupby先把同一种饲料的增量分在一起，mean再计算每组平均增加了多少kg。
# observed=True只保留数据中实际出现的类别。
block_groups = bonus.groupby(block_order)
latin_groups = bonus.groupby(x["feed"], observed=True)
block_gain = block_groups.mean()
latin_gain = latin_groups.mean()
gain = pd.DataFrame({"区组安排": block_gain, "拉丁方": latin_gain})
gain
# 沿每列用A行减D行。看第1个月的额外产量让两种安排各多出多少kg。
gain_gap = gain.loc["A"] - gain.loc["D"]
gain_result = {"各饲料的增量（kg）": gain, "A减D（kg）": gain_gap}
gain_result

# %% 3. 从牛、月份和饲料三个角度求均数
y = x["milk_kg"]
grand = y.mean()
by_cow = y.groupby(x["cow"], observed=True)
by_month = y.groupby(x["month"], observed=True)
by_feed = y.groupby(x["feed"], observed=True)
cow_means = by_cow.mean()
month_means = by_month.mean()
means = by_feed.mean()
# means对应图3。取D在前，使正号表示D的月平均产奶量更高。
da = means["D"] - means["A"]
dc = means["D"] - means["C"]
gaps = pd.Series({"D-A": da, "D-C": dc})
descriptive = {"总均数": grand, "牛": cow_means, "月": month_means, "饲料": means, "差值": gaps}
descriptive

# %% 4. 手算三个因素的平方和、误差均方与F
# 每个均数各代表k个记录。** 2对每项平方，合计后乘k得到该因素的平方和。
cow_sq = (cow_means - grand) ** 2
month_sq = (month_means - grand) ** 2
feed_sq = (means - grand) ** 2
total_sq = (y - grand) ** 2
ss_cow = k * cow_sq.sum()
ss_month = k * month_sq.sum()
ss_feed = k * feed_sq.sum()
ss_total = total_sq.sum()
# 只有在这里完整平衡的安排下才能这样直接扣掉三个因素的平方和。
ss_error = ss_total - ss_cow - ss_month - ss_feed
df_each = k - 1
df_total = n - 1
df_error = df_total - 3 * df_each
# 每格一条记录，总自由度k²−1扣掉三项，每项k−1，因式分解后得到另一种写法。
df_formula = (k - 1) * (k - 2)
df_check = pd.Series({"by_subtraction": df_error, "by_formula": df_formula})
df_check
ss = np.array([ss_cow, ss_month, ss_feed, ss_error])
df = np.array([df_each, df_each, df_each, df_error])
ms = ss / df
source_names = ["cow", "month", "feed", "error"]
manual = pd.DataFrame({"ss": ss, "df": df, "ms": ms}, index=source_names)
mse = ss_error / df_error
feed_ms = ss_feed / df_each
f_hand = feed_ms / mse
# sf直接求F分布的右尾概率，分子、分母自由度分别为4、12。
p_hand = stats.f.sf(f_hand, df_each, df_error)
hand = pd.Series({"F": f_hand, "P": p_hand})
# 看df_check的两个值是否相同，核对manual的误差行，再看hand的F和P。
calculation = {"两种算法的误差自由度": df_check, "手算表": manual, "检验": hand}
calculation

# %% 5.1 模型的feed行和手算是否吻合？（图4）
# C表示按类别拟合。加性模型假设交互和上期残留可忽略，误差独立、正态、等方差。
spec = ols("milk_kg ~ C(cow) + C(month) + C(feed)", data=x)
fit = spec.fit()
# typ=1按公式次序计算平方和。与R一致，饲料放在两个区组因素之后。
full = anova_lm(fit, typ=1)
full
# loc按行名与列名查数。C(feed)这行对应图4的feed，PR(>F)列给右尾概率。
f_model = full.loc["C(feed)", "F"]
p_model = full.loc["C(feed)", "PR(>F)"]
comparison = pd.DataFrame({"F": [f_hand, f_model], "P": [p_hand, p_model]},
                          index=["手算", "模型"])
# alpha是事先选定的检验水准。True表示有差异，还不知道具体哪一对不同。
alpha = 0.05
reject_equal = p_model < alpha
# 用完整的方差分析表核对图4，comparison的两行应只差计算机舍入误差。
model_check = {"方差分析表": full, "手算和模型": comparison, "拒绝五个均数全相等": reject_equal}
model_check

# %% 5.2 加入月份后，误差均方一定会减小吗？
# 保持同一批记录，另拟合省略月份的模型。后面仍用原设计的完整模型做两两比较。
spec_no_month = ols("milk_kg ~ C(cow) + C(feed)", data=x)
fit_no_month = spec_no_month.fit()
no_month = anova_lm(fit_no_month, typ=1)

# 从Residual行取误差平方和及自由度。第0项不含月份，第1项含月份。
SSE = np.array([no_month.loc["Residual", "sum_sq"], full.loc["Residual", "sum_sq"]])
error_df = np.array([no_month.loc["Residual", "df"], full.loc["Residual", "df"]])
MSE = SSE / error_df
# 从两张表的C(feed)行读取饲料均方。设计正交，加入月份前后它保持不变。
MS_feed = [no_month.loc["C(feed)", "mean_sq"], full.loc["C(feed)", "mean_sq"]]
model = ["不含月份", "含月份"]
month_compare = pd.DataFrame({"SSE": SSE, "error_df": error_df, "MSE": MSE,
                              "MS_feed": MS_feed}, index=model)
# 以不含月份的模型为基准。原表中平方和约少22.6%，自由度少25%。
# 分母降得更多，误差均方从593.50升到约612.67 kg²。可在控制台查看drop_pct。
ss_drop = 100 * (SSE[0] - SSE[1]) / SSE[0]
df_drop = 100 * (error_df[0] - error_df[1]) / error_df[0]
drop_pct = pd.Series({"SSE": ss_drop, "error_df": df_drop})
mse_decreased = MSE[1] < MSE[0]
# mse_decreased为True才表示误差均方下降。正式分析仍按原设计保留牛号和月份。
month_result = {"两模型对照": month_compare, "降幅（%）": drop_pct, "误差均方下降": mse_decreased}
month_result

# %% 6. 全部10对的Tukey区间和调整后P值（图5）
confidence = 1 - alpha
# 取5个均数的学生化极差分布95%分位数，沿用上面的区组模型误差。
q_critical = stats.studentized_range.ppf(confidence, k, df_error)
scale_mean = np.sqrt(mse / k)
half_width = q_critical * scale_mean
records = []
# 每对只取一次，后一个字母减前一个字母。记录所有比较后才选取图5的两对。
# i取0到3。对每个i，j从i+1取到4，先算B减A，再算C减A，直到E减D。
for i in range(k - 1):
    for j in range(i + 1, k):
        first = feeds[j]
        second = feeds[i]
        diff = means[first] - means[second]
        lower = diff - half_width
        upper = diff + half_width
        # 双向比较先取差的绝对值。学生化极差的右尾已经考虑了5种饲料。
        q_observed = abs(diff) / scale_mean
        adjusted = stats.studentized_range.sf(q_observed, k, df_error)
        records.append([first + "-" + second, diff, lower, upper, adjusted])

columns = ["pair", "diff", "lwr", "upr", "p adj"]
pair_table = pd.DataFrame(records, columns=columns)
all10 = pair_table.set_index("pair")
# 先把pair设为行名。loc中先列出要看的两行，冒号保留全部结果列。
shown = all10.loc[["D-A", "D-C"], :]
covers_zero = (shown["lwr"] <= 0) & (shown["upr"] >= 0)
reject_pair = shown["p adj"] < alpha
decision = pd.DataFrame({"covers_zero": covers_zero, "reject_pair": reject_pair})
# shown看差值、上下限和调整后P值。decision核对区间跨零与拒绝原假设的判断。
# covers_zero为True表示区间含0，差异证据不足。reject_pair为True才拒绝该对均数相等。
# 两道练习分别在文件夹副本中改2号牛或D的5行，重跑第1到6节，查看gaps等对象。
pair_result = {"图5的两对": shown, "区间与检验": decision, "区间半宽（kg）": half_width}
pair_result
