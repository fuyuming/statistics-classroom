"""统计课堂52：从四级疗效频数表到KW整体检验。
来源：颜艳、王彤《医学统计学》第5版，例8-7表8-11，p.133。
在Spyder把工作目录设为本项目目录，按 # %% 从第1节依次运行。
第1—5节核对KW；第6节分析完整四级列联表；第7节改编码。
依赖：NumPy、pandas、SciPy；统计分析直接使用SciPy函数。仅显示结果，不写文件。
"""
# %% 1. 读入数据：每一行是某组某等级的人数
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, chi2_contingency, kruskal, rankdata

# 整文件运行时定位脚本所在目录；Spyder分节没有__file__时使用工作目录。
try:
    project_dir = Path(__file__).resolve().parent
except NameError:
    project_dir = Path.cwd()
csv_path = project_dir / "数据.csv"
# d是表格，d["group"]/d["level"]/d["count"]分别取组别、等级、人数三列。
d = pd.read_csv(csv_path)
print("频数表（level 1/2/3/4 = 无效/好转/显效/痊愈）：")
print(d.to_string(index=False))
if d[["group", "level", "count"]].isna().any().any():
    raise ValueError("组名、等级和频数均不能缺失。")
counts = d["count"].to_numpy()
if not np.isfinite(counts).all() or (counts < 0).any() or (counts % 1 != 0).any():
    raise ValueError("频数必须是有限、非负整数。")
if not d["level"].isin([1, 2, 3, 4]).all():
    raise ValueError("level必须使用1、2、3、4四级编码。")
groups = d["group"].drop_duplicates().tolist()
if len(groups) != 3:
    raise ValueError("本题需要三个独立方案组。")
if (d.groupby("group")["count"].sum() <= 0).any():
    raise ValueError("每组至少需要一人。")
alpha = 0.05

# %% 2. 展开：repeat按照count重复该行的等级和组名
# to_numpy取出列中的数组；astype(int)将人数写成repeat需要的整数次数。
# level已验证只含1/2/3/4，转为整数后也可用作第7节的下标。
x = np.repeat(d["level"].to_numpy(dtype=int), counts.astype(int))
g = np.repeat(d["group"].to_numpy(), counts.astype(int))
if np.unique(x).size < 2:
    raise ValueError("全体只有同一个等级时，KW的并列校正分母为0。")
N = len(x)
print(f"展开后共{N}行；前5行：")
print(pd.DataFrame({"group": g, "level": x}).head().to_string(index=False))

# %% 3. 全部合并编秩：average给每个并列块分配中秩
ranks = rankdata(x, method="average")
# unique返回出现过的等级；return_counts=True同时返回每级合计人数。
levels, tie_counts = np.unique(x, return_counts=True)
midranks = []
for level in levels:
    # x == level选出同一等级的所有人，其秩相同。
    midranks.append(ranks[x == level].mean())
print("各等级人数与中秩：")
print(pd.DataFrame({"level": levels, "人数": tie_counts, "中秩": midranks}).to_string(index=False))

# %% 4. 按组求秩和，再计算H和并列校正
sample_sizes = []
rank_sums = []
for name in groups:
    # 布尔数组in_group中，属于当前组的位置为True。
    in_group = g == name
    sample_sizes.append(in_group.sum())
    rank_sums.append(ranks[in_group].sum())
sample_sizes = np.array(sample_sizes)
rank_sums = np.array(rank_sums)
mean_ranks = rank_sums / sample_sizes
print(pd.DataFrame({"group": groups, "n": sample_sizes, "R": rank_sums, "mean_rank": mean_ranks}).to_string(index=False))
rank_center = (N + 1) / 2
# 对照正文的秩和公式：先逐组算R²/n，再把三项相加。
rank_terms = rank_sums**2 / sample_sizes
H = 12 / (N * (N + 1)) * np.sum(rank_terms) - 3 * (N + 1)
# tie_counts是三组合并后的各等级人数，对照正文的方差推导计算T、C、Hc。
Ttie = np.sum(tie_counts.astype(float)**3 - tie_counts)
# 另一条路径用各组平均秩的离差平方和B；无并列秩方差为s0_squared。
B = np.sum(sample_sizes * (mean_ranks - rank_center)**2)
s0_squared = N * (N + 1) / 12
# np.var(..., ddof=1)与样本方差一致，分母为N-1（不是N）。
sc_squared = np.var(ranks, ddof=1)
# delta_ss是并列减少的平方离差和；除以N-1才是减少的样本方差。
delta_ss = Ttie / 12
C = 1 - Ttie / (N**3 - N)
Hc = H / C
H_from_B = B / s0_squared
Hc_from_B = B / sc_squared
C_from_variance = sc_squared / s0_squared
# tol仅用于浮点数值核对，不是显著性水平alpha。
tol = 1e-10
print(f"实际秩方差/基准方差={C_from_variance:.10f}；与C一致：{abs(C_from_variance-C)<tol}")
# 三组对应自由度2；sf取卡方分布的右尾概率。
df = len(groups) - 1
P = chi2.sf(Hc, df)
print(f"N={N}; 秩中心={rank_center:.4f}; 总秩和={rank_sums.sum():.1f}")
print(f"H={H:.8f}; T={Ttie:.0f}; C={C:.10f}; Hc={Hc:.8f}; df={df}; P={P:.10g}")
print(f"B={B:.11f}; s0_squared={s0_squared:.11f}; sc_squared={sc_squared:.11f}; delta_ss=T/12={delta_ss:.1f}")
print(f"B/s0_squared={H_from_B:.11f}; B/sc_squared={Hc_from_B:.11f}; 方差路径与秩和路径一致：H={abs(H_from_B-H)<tol}，Hc={abs(Hc_from_B-Hc)<tol}")

# %% 5. 由原生KW函数核对：它的statistic已经做了并列校正
# 按组拆成三个数组，作为SciPy kruskal的三个位置参数。
samples = []
for name in groups:
    samples.append(x[g == name])
# *samples将列表中的三个数组分别传入，等同于
# kruskal(samples[0], samples[1], samples[2])。
# 返回对象的statistic是已校正H，pvalue是卡方近似P。
native = kruskal(*samples)
print(f"SciPy原生：Hc={native.statistic:.8f}; P={native.pvalue:.10g}")
if P < alpha:
    print(f"按alpha={alpha}，拒绝三组总体分布相同的原假设。")
else:
    print(f"按alpha={alpha}，尚无充分证据拒绝三组总体分布相同。")
print("平均秩用于描述方向；整体P尚未定位到哪一对方案。")

# %% 6. 完整四级构成：Pearson χ²与期望频数
# crosstab按组别（行）和等级（列），把count加总为完整3×4频数表。
counts34 = pd.crosstab(
    index=d["group"],
    columns=d["level"],
    values=d["count"],
    aggfunc="sum",
)
# reindex明确行列顺序；列标签1、2、3、4依次为无效、好转、显效、痊愈。
counts34 = counts34.reindex(index=groups, columns=[1, 2, 3, 4], fill_value=0)
print(counts34)
# 返回值依次为Pearson X2、P、自由度、期望频数；correction=False关闭连续性校正。
stat, pvalue, df_tab, expected = chi2_contingency(counts34.to_numpy(), correction=False)
print(f"完整构成3x4 X2={stat:.12f}; df={df_tab}; P={pvalue:.12g}; min_expected={expected.min():.12f}")
# E=(行合计×列合计)/N；Q=(O-E)^2/E是每格对Pearson X²的贡献。
expected_df = pd.DataFrame(expected, index=counts34.index, columns=["无效", "好转", "显效", "痊愈"])
q_df = (counts34.to_numpy() - expected) ** 2 / expected
q_df = pd.DataFrame(q_df, index=counts34.index, columns=expected_df.columns)
print("完整构成3x4期望频数E（行=方案，列=疗效等级）：")
print(expected_df.to_string(float_format=lambda z: f"{z:.12f}"))
print("完整构成3x4各格贡献Q=(O-E)^2/E：")
print(q_df.to_string(float_format=lambda z: f"{z:.12f}"))
q_matches = np.isclose(q_df.to_numpy().sum(), stat, rtol=0, atol=tol)
print(f"完整构成3x4 sum(Q)={q_df.to_numpy().sum():.12f}；与原生X²差={abs(q_df.to_numpy().sum()-stat):.3g}；一致：{str(q_matches).lower()}")
print(f"正文示范格（完整西药组-显效）：O={counts34.loc['西药组',3]:g}; E={expected_df.loc['西药组','显效']:.12f}; Q={q_df.loc['西药组','显效']:.12f}")
if pvalue < alpha:
    print(f"按alpha={alpha}，拒绝三组总体的四类疗效构成相同的原假设（Pearson整体P={pvalue:.10g}）。")
else:
    print(f"按alpha={alpha}，尚无充分证据拒绝三组总体的四类疗效构成相同（Pearson整体P={pvalue:.10g}）。")

# %% 7. 改编码练习：只改变间隔，保留次序和所有频数
# 数组索引从0开始，所以原编码1/2/3/4先减1。
new_codes = np.array([1, 2, 5, 10])
x_recoded = new_codes[x - 1]
recoded_samples = []
for name in groups:
    recoded_samples.append(x_recoded[g == name])
recoded = kruskal(*recoded_samples)
print(f"改为1,2,5,10：Hc={recoded.statistic:.8f}; P={recoded.pvalue:.10g}")
h_diff = recoded.statistic - native.statistic
p_diff = recoded.pvalue - native.pvalue
print(f"与原编码的H差={h_diff:.3g}; P差={p_diff:.3g}；数值核对一致（tol={tol}）：{bool(abs(h_diff) < tol and abs(p_diff) < tol)}")
print("严格递增改编码保留所有秩次和并列关系，因此KW统计量与P应保持不变。")
