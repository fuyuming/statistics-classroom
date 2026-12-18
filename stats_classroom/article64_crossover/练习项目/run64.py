# 统计课堂 64　交叉设计中，为什么一半先用A，另一半先用B？（UTF-8）
# 颜艳、王彤《医学统计学》第5版例4-6，表4-14。10份样本，原表未标单位。
# 在 Spyder 或 VS Code 选本文件夹为工作目录，第0节演示设计，第1到9节分析原表。
# 依赖 numpy、pandas、scipy、statsmodels。整份运行不写文件，交互窗口查看 tests 等对象。
# 先用每份的A−B作检验，再用20个读数拟合模型，核对两种方法的F和P。

# %% 0. 试验前怎样把10份血浆随机分配到AB和BA两种顺序？
# 给10份血浆预先编号，准备5个AB和5个BA标签。固定种子64便于复算。
# 仅用于一次新试验。分析教材数据时，按CSV中实际记录的顺序计算。
import numpy as np
import pandas as pd

generator = np.random.default_rng(64)
sample_id = np.arange(1, 11)
labels = np.repeat(["AB", "BA"], 5)
# permutation将0到9打乱，每张签只会被抽中一次。
draw = generator.permutation(10)
labels = labels[draw]
# AB先测A后测B，BA先测B后测A；第二期正好互换。
first_liquid = np.where(labels == "AB", "A", "B")
second_liquid = np.where(labels == "AB", "B", "A")
allocation = pd.DataFrame({
    "pre_number": sample_id,
    "sequence": labels,
    "period1": first_liquid,
    "period2": second_liquid,
})
allocation

# %% 1. 2号的A读数在哪一期？
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

x = pd.read_csv("crossover.csv")
# head(2)只显示前两份。sequence是顺序，period1和period2分别是两次读数。
preview = x.head(2)
preview

# %% 2. 两个顺序组分别算出的A−B是多少？
# np.where 根据每行的ab选数。ab为真的行选第1期减第2期，其他行要反过来。原表2号应为855−860。
ab = x["sequence"] == "AB"
forward = x["period1"] - x["period2"]
d = np.where(ab, forward, -forward)
x["d"] = d
# 分组的对象是10个方向一致的个体差值，分别取AB、BA的平均值。
groups = x["d"].groupby(x["sequence"])
by_seq = groups.mean()
by_seq

# %% 3. 怎样分别估计液体差和阶段差？
# 用组名取均数。by_seq的两行是AB、BA，原表分别为−16.2、3.6。
m_ab = by_seq["AB"]
m_ba = by_seq["BA"]
# 第2期的共同变化在一组中要减去，另一组中要加上。
# 所以和的一半估计A减B，BA组均数减AB组均数再除以2估计第2期减第1期。
liquid_diff = (m_ab + m_ba) / 2
period_diff = (m_ba - m_ab) / 2
# 按A减B、第2期减第1期的次序排成两项，后面的检验也沿用这个次序。
estimate = np.array([liquid_diff, period_diff])
estimate

# %% 4. 计算标准误时，每个差值应该减去哪个均数？
# transform 把AB或BA组的平均差填回原来的每一行，保留受试者的顺序。
center = groups.transform("mean")
deviation = x["d"] - center
x["sq"] = deviation ** 2
sq_groups = x["sq"].groupby(x["sequence"])
ss = sq_groups.sum()
# 每组估计一个均数，两个顺序组共用一个组内方差。
N = len(x)
df_error = N - 2
within_ss = ss.sum()
s2 = within_ss / df_error
# 两组均数独立，求和与求差的方差相同。结果除以2，方差就除以4。
# True计1，False计0。按列求和得到AB组人数。
n_ab = ab.sum()
n_ba = N - n_ab
var_est = s2 * (1 / n_ab + 1 / n_ba) / 4
se = np.sqrt(var_est)
se

# 若同样的10份改成8份AB、2份BA，沿用相同的方差估计比较精度。
# 这里只算两种分配下的标准误，不给已经测过的样本重新贴标签。
var82 = s2 * (1 / 8 + 1 / 2) / 4
se82 = np.sqrt(var82)
allocation_se = pd.Series({"equal": se, "eight_two": se82})
allocation_se
# equal和eight_two的数越小，表示相应分配方案估计越精确。

# %% 5. 两项双侧检验与各自的95%置信区间怎样读？
# 各人差值相互独立，各顺序组内近似正态、方差相同。分别检验总体差为0。
t_value = estimate / se
distance = np.abs(t_value)
# sf 求右尾，乘2再计入左尾。分子自由度为1，t的平方给出对应的F。
one_tail = stats.t.sf(distance, df_error)
p = 2 * one_tail
F_value = t_value ** 2
# 双侧95%取两端各0.025，ppf 用左侧累计概率0.975查正临界值。
alpha = 0.05
confidence = 1 - alpha
left_prob = 1 - alpha / 2
critical = stats.t.ppf(left_prob, df_error)
lower = estimate - critical * se
upper = estimate + critical * se
values = {"estimate": estimate, "lower": lower, "upper": upper,
          "t_value": t_value, "F_value": F_value, "p": p}
# 第一行看A减B，第二行看第2期减第1期。核对哪一行的区间包含0。
names = ["A_B", "P2_P1"]
tests = pd.DataFrame(values, index=names)
tests

# %% 6. 置信区间和P值给出的判断一致吗？
# 每行的lower与upper分别是区间下限、上限。& 表示两个条件同时满足。
# covers_zero为True表示区间包含0。reject为True表示双侧P小于当前检验水准。
# positive只记录估计的方向。原表液体差为负，未拒绝差为0，不能断定等效。
positive = estimate > 0
covers_zero = (lower <= 0) & (upper >= 0)
reject = p < alpha
flags = {"estimate": estimate, "positive": positive, "confidence": confidence,
         "covers_zero": covers_zero, "p": p, "reject": reject}
decision = pd.DataFrame(flags, index=names)
decision

# %% 7. 一行一份血浆，怎样改成一行一次测定？
# repeat把每个编号连写两次，tile把[1,2]这整段重复N次，保留同一人的两期。
raw_ids = x["id"].to_numpy()
ids = np.repeat(raw_ids, 2)
stages = np.tile([1, 2], N)
# 根据原顺序分别找两期的液体。column_stack让每人一行，每期一列。
first = np.where(ab, "A", "B")
second = np.where(ab, "B", "A")
pair = np.column_stack([first, second])
# ravel默认逐行取数。液体和读数都取完1号的两期，再取2号的两期。
labels = pair.ravel()
obs = x[["period1", "period2"]].to_numpy()
value = obs.ravel()
# Categorical表示分类标签，避免把样本编号当成连续数值来拟合。
id_factor = pd.Categorical(ids)
period_factor = pd.Categorical(stages)
liquid_factor = pd.Categorical(labels)
fields = {"id": id_factor, "period": period_factor, "liquid": liquid_factor,
          "value": value}
long = pd.DataFrame(fields)
# 图5对照前4行，2号第1期用B、第2期用A。
long_preview = long.head(4)
long_preview

# %% 8. 用20个原始读数得到的方差分析表是什么样的？
# ols先写明模型，fit再拟合。id保留配对，period与liquid分别表示阶段和液体。
model = ols("value ~ id + period + liquid", data=long)
fit = model.fit()
# typ=1按公式顺序计算平方和，与正文的R模型一致。
# 原表AB和BA各5份，控制id后，阶段和液体的比较彼此平衡。
full = anova_lm(fit, typ=1)
# loc先按行名再按列名取出图6。mean_sq是均方，PR(>F)是F检验的右尾概率。
rows = ["period", "liquid", "Residual"]
cols = ["df", "mean_sq", "F", "PR(>F)"]
part = full.loc[rows, cols]
# 原表误差行有8个自由度，均方49.375。两项的均方各除以它就得到相应F值。
anova_view = part.round(4)
anova_view

# %% 9. 哪一行应当和A_B对照？两种算法给出相同的F和P吗？
# 原始方差分析表先列阶段，差值法先列液体。按名称排成同一个顺序。
# to_numpy取出数值，避免pandas用不同的行名自动对齐。使用完整精度。
order_in_tab = ["liquid", "period"]
from_table = full.loc[order_in_tab, "F"].to_numpy()
p_from_table = full.loc[order_in_tab, "PR(>F)"].to_numpy()
checks = {"F_value": F_value, "from_table": from_table,
          "p": p, "p_from_table": p_from_table}
# 前两列比较F，后两列比较P，分别应当相等（容许浮点舍入误差）。
comparison = pd.DataFrame(checks, index=names)
comparison
