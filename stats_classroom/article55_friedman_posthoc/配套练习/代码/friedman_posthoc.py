"""统计课堂55：八人四声音反应率的Friedman与事后比较。Spyder按节运行。"""

# %% 1. 读取全表、n/g与输入检查
from itertools import combinations, product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, friedmanchisquare, rankdata, studentized_range

try:
    project_dir = Path(__file__).resolve().parents[1]
except NameError:
    project_dir = Path.cwd()
csv_path = project_dir / "数据" / "颜书例8-9.csv"
if not csv_path.exists():
    csv_path = project_dir.parent / "数据" / "颜书例8-9.csv"
raw = pd.read_csv(csv_path)
# shape检查列数；iloc[:, 1:]取掉受试者编号，只留下A-D数值列。
if raw.shape[1] != 5 or raw.columns[0] != "subject" or raw.isna().any().any():
    raise ValueError("CSV需含subject及A、B、C、D四列，且不能有缺失值。")
names = list(raw.columns[1:])
raw_values = raw.iloc[:, 1:].to_numpy(dtype=float)
if not np.isfinite(raw_values).all():
    raise ValueError("反应率必须全部是有限数，不能含inf或NaN。")
x = np.rint(raw_values * 10).astype(int)
n, g = x.shape
if n != 8 or g != 4:
    raise ValueError("本例需要8名受试者、4种声音和有限反应率。")
print("原始反应率（%）：")
print(raw.to_string(index=False))
print(f"输入检查通过：n={n}，g={g}；0.1个百分点转整数后计算。")

# %% 2. 行内秩、秩和与均秩
# axis=1表示每一行（每位受试者）内部比较四个声音；并列取平均秩。
ranks = rankdata(x, axis=1, method="average")
# axis=0表示按声音列相加，得到四个声音的秩和R。
rank_sums = ranks.sum(axis=0)
mean_ranks = rank_sums / n
print("行内秩（并列取平均秩）：")
print(pd.DataFrame(ranks, columns=names, index=raw["subject"]).to_string())
print("秩和 R：", dict(zip(names, rank_sums)))
print("均秩 R/n：", dict(zip(names, mean_ranks)))

# %% 3. Friedman整体统计量：无并列推导、实际并列修正与原生函数
R0 = n * (g + 1) / 2
M = np.sum((rank_sums - R0) ** 2)
ss0_row = g * (g**2 - 1) / 12
ss0_total = n * ss0_row
Q0 = M / (ss0_total / (g - 1))
actual_total_ss = np.sum((ranks - (g + 1) / 2) ** 2)
C = actual_total_ss / ss0_total
Q = M / (actual_total_ss / (g - 1))
# chi2.sf(Q, df)是卡方分布右尾概率，即整体检验P值。
P = chi2.sf(Q, g - 1)
print(f"秩中心R0={R0:.1f}；M=sum((R-R0)^2)={M:.4f}")
print(f"无并列行SS0={ss0_row:.1f}；行内总SS无并列={ss0_total:.1f}；Q0={Q0:.7f}")
print(f"实际行内总SS={actual_total_ss:.1f}；C={C:.7f}；Q={Q:.7f}；df={g-1}；P={P:.10g}")
# x.T把每一列变成一个声音样本；*逐列解包给函数。
# 返回对象的statistic和pvalue字段分别是Q和整体P。
native = friedmanchisquare(*x.T)
print(f"SciPy原生Friedman：Q={native.statistic:.7f}；P={native.pvalue:.10g}")
if P <= 0.05:
    print("按alpha=0.05，拒绝声音无系统差异的整体原假设，尚未定位具体组对。")
else:
    print("按alpha=0.05，尚无充分证据拒绝声音无系统差异的整体原假设。")

# %% 4. 平方和分解：SSbetween、SSE、df与MS
ss_between = M / n
sse = actual_total_ss - ss_between
df_error = (n - 1) * (g - 1)
ms = sse / df_error
print(f"SSbetween=M/n={ss_between:.7f}；SSE={sse:.7f}；df={df_error}；MS={ms:.8f}")
print("MS是教材秩距q分母中的误差均方。")

# %% 5. 六对教材q、跨度s与5%临界值
rank_order = rankdata(rank_sums, method="ordinal")
q_rows = []
# combinations产生六个不重复列索引对；Python索引从0开始，0=A、1=B、2=C、3=D。
for i, j in combinations(range(g), 2):
    span = int(abs(rank_order[i] - rank_order[j]) + 1)
    q_value = abs(rank_sums[i] - rank_sums[j]) / np.sqrt(n * ms)
    # ppf(.95,s,df)给学生化极差分布95%分位临界值。
    q_crit = studentized_range.ppf(0.95, span, df_error)
    q_rows.append([f"{names[i]}-{names[j]}", span, q_value, q_crit])
q_table = pd.DataFrame(q_rows, columns=["比较", "跨度s", "教材q", "5%临界值"])
print("教材SNK式秩距比较（不是强整族校正）：")
print(q_table.to_string(index=False, float_format=lambda z: f"{z:.6f}"))

# %% 6. 单独展示A-D：差值、绝对差秩、正负秩和与极端符号数
def signed_rank_detail(values, i, j):
    """输入values二维数据、i/j两列索引；返回7项：
    (difference, abs_ranks, positive_sum, negative_sum, extreme, total, raw_p)。
    difference是j列减i列；abs_ranks是去掉零差后的绝对差平均秩。
    """
    difference = values[:, j] - values[:, i]
    # 布尔选择difference!=0删除零差；零差不进入Wilcoxon秩和。
    nonzero = difference[difference != 0]
    if len(nonzero) == 0:
        return difference, np.array([]), 0.0, 0.0, 1, 1, 1.0
    abs_ranks = rankdata(np.abs(nonzero), method="average")
    # 用正负布尔条件分别取秩，得到正秩和与负秩和。
    positive_sum = abs_ranks[nonzero > 0].sum()
    negative_sum = abs_ranks[nonzero < 0].sum()
    observed = abs(positive_sum - negative_sum)
    total = 2 ** len(nonzero)
    # product生成每一种正负符号组合，共2^m行；@表示逐行符号乘秩再相加。
    signs = np.array(list(product([-1, 1], repeat=len(nonzero))))
    extreme = np.sum(np.abs(signs @ abs_ranks) >= observed)
    return difference, abs_ranks, positive_sum, negative_sum, extreme, total, extreme / total

# 0和3是A、D的列索引。ad[0]是差值，ad[2]/ad[3]是正/负秩和，
# ad[4]/ad[5]是极端符号数/总符号数，ad[6]是原始P。
ad = signed_rank_detail(x, 0, 3)
print("A-D（差值定义为D-A）的逐人结果：")
ad_ranks = np.full(n, np.nan)
ad_ranks[ad[0] != 0] = rankdata(np.abs(ad[0][ad[0] != 0]), method="average")
print(pd.DataFrame({"受试者": raw["subject"], "D-A": ad[0] / 10, "|D-A|的秩": ad_ranks}).to_string(index=False))
print(f"正秩和={ad[2]:.1f}；负秩和={ad[3]:.1f}；极端/总符号数={ad[4]}/{ad[5]}；双侧原始P={ad[6]:.6f}")

# %% 7. 通用六对双侧符号枚举：零差、m与2^m
def all_pair_raw_p(values, labels):
    rows = []
    for i, j in combinations(range(values.shape[1]), 2):
        detail = signed_rank_detail(values, i, j)
        row = {"比较": f"{labels[i]}-{labels[j]}",
               "原始P": detail[6],
               "m": int(np.count_nonzero(detail[0]))}
        rows.append(row)
    return pd.DataFrame(rows)

pair_table = all_pair_raw_p(x, names)
print("通用算法：每对删去零差、对m个非零差编平均秩，枚举2^m个正负号；")
print("双侧原始P是符号秩绝对值不小于观测值的枚举比例。")
print(pair_table.to_string(index=False))

# %% 8. Bonferroni调整与动态判定
pair_table["乘数"] = 6
pair_table["Bonferroni P"] = np.minimum(1, pair_table["原始P"] * pair_table["乘数"])
pair_table["Bonferroni通过"] = pair_table["Bonferroni P"] <= 0.05
print("Bonferroni：六个原始P分别乘6并截断到1，保持原组对顺序。")
print(pair_table.to_string(index=False, float_format=lambda z: f"{z:.6f}"))
passed = pair_table.loc[pair_table["Bonferroni通过"], "比较"].tolist()
print("Bonferroni≤0.05通过的比较（基于本次计算）：", passed if passed else "无")

# %% 9. 数值统一乘10的不变性练习
scaled = x * 10
scaled_ranks = rankdata(scaled, axis=1, method="average")
scaled_pairs = all_pair_raw_p(scaled, names)
scaled_sums = scaled_ranks.sum(axis=0)
scaled_m = np.sum((scaled_sums - R0) ** 2)
scaled_total_ss = np.sum((scaled_ranks - (g + 1) / 2) ** 2)
scaled_q = scaled_m / (scaled_total_ss / (g - 1))
scaled_ms = (scaled_total_ss - scaled_m / n) / df_error
scaled_q_values = []
# 使用与第5节同样的六对顺序，便于逐项核对。
for i, j in combinations(range(g), 2):
    scaled_difference = abs(scaled_sums[i] - scaled_sums[j])
    scaled_q_values.append(scaled_difference / np.sqrt(n * scaled_ms))
print("练习：全部数值统一乘10，保持排序与相等关系不变：")
checks = {
    "行内秩不变": np.array_equal(ranks, scaled_ranks),
    "Q不变": np.isclose(Q, scaled_q),
    "MS不变": np.isclose(ms, scaled_ms),
    "q不变": np.allclose(q_table["教材q"], scaled_q_values),
    "六对原始P不变": np.allclose(pair_table["原始P"], scaled_pairs["原始P"]),
    "Bonferroni不变": np.allclose(
        pair_table["Bonferroni P"], np.minimum(1, scaled_pairs["原始P"] * 6)
    ),
}
print("练习核对：", checks, "；不改写CSV。")
