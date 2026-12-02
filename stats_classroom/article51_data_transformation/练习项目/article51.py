"""统计课堂51：数据变换、log ANOVA与秩检验（Python/Spyder，按 # %% 运行）。"""

# 在Spyder先将工作目录设为解压后的“第51篇练习”。
# 从第1节依次运行，后节会使用前节变量；第6节为换单位练习。
# #开头是注释，print(...)把结果显示在控制台。

# %% 1. 读取数据与原值描述
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

try:
    project_dir = Path(__file__).resolve().parent
except NameError:
    # Spyder 新 namespace 没有 __file__；请把当前工作目录设为本项目目录。
    project_dir = Path.cwd()
csv_path = project_dir / "数据.csv"
if not csv_path.exists():
    csv_path = Path("数据.csv")
# d是表格；d["group"]取组别列，d["value"]取浓度列。
d = pd.read_csv(csv_path)
print("字段和前五行：")
print(d.columns.tolist())
print(d.head())
assert set(d["group"].dropna()) == {"A", "B", "C"}, "组别应为A、B、C"
assert d["value"].notna().all()
assert np.isfinite(d["value"]).all()
assert (d["value"] > 0).all(), "取log要求所有浓度大于0"
assert d.groupby("group").size().between(3, 5000).all()
# groupby按组别分组；agg为每组汇总n、均数和样本方差。
raw_summary = d.groupby("group")["value"].agg(n="size", mean="mean", variance="var")
print("原值均数和样本方差（variance使用 n-1 分母）：")
print(raw_summary)
print(f"原值最大/最小样本方差比={raw_summary['variance'].max()/raw_summary['variance'].min():.6f}")
# loc[行标签, 列标签]从汇总表取出某一项。
raw_diff = raw_summary.loc["A", "mean"] - raw_summary.loc["B", "mean"]
print(f"原尺度 A-B 均数差={raw_diff:.6f} ng/mL")

# %% 2. 原值/ln值 Shapiro-Wilk 与 log 方差
# np.log取自然对数，新建一列；后续模型使用这一列。
d["ln_value"] = np.log(d["value"])
log_summary = d.groupby("group")["ln_value"].agg(n="size", mean="mean", variance="var")
print("ln值逐组均值和样本方差：")
print(log_summary)
print(f"ln值最大/最小样本方差比={log_summary['variance'].max()/log_summary['variance'].min():.6f}")
# 对照方差比并结合正文Q–Q图；不要只凭Shapiro的P值选变换。
print("Shapiro-Wilk：W和P均由当前输入计算；n=5时检出力有限，P>.05只表示未拒绝正态性零假设。")
# for让g依次等于A、B、C；loc中的条件筛出当前组，to_numpy转为数值数组。
# shapiro返回对象的statistic是W，pvalue是P；ddof=1表示样本方差分母n−1。
for g in ["A", "B", "C"]:
    raw_x = d.loc[d["group"] == g, "value"].to_numpy()
    log_x = d.loc[d["group"] == g, "ln_value"].to_numpy()
    raw_sw = stats.shapiro(raw_x)
    log_sw = stats.shapiro(log_x)
    print(f"{g} 原值: W={raw_sw.statistic:.11f}, P={raw_sw.pvalue:.11f}")
    print(f"{g} ln值: W={log_sw.statistic:.11f}, P={log_sw.pvalue:.11f}")
    print(f"{g} ln方差={log_x.var(ddof=1):.12f}")

# %% 3. 三组 log ANOVA：手算分解与 scipy 原生核对
# 这是按 log 尺度独立、组内近似正态、同方差的教学模型；n=5不证实总体正态。
# SS是平方和，df是自由度，MS是均方；MSE3为三组共同的组内误差均方。
# map将每行组别对应到该组log均值，便于计算每个样本的组内残差。
grand_log_mean = d["ln_value"].mean()
group_log_means = d.groupby("group")["ln_value"].mean()
group_counts = d.groupby("group").size()
SS_between = (group_counts * (group_log_means - grand_log_mean) ** 2).sum()
SS_within = ((d["ln_value"] - d["group"].map(group_log_means)) ** 2).sum()
df_between = len(group_log_means) - 1
df_within = len(d) - len(group_log_means)
MS_between = SS_between / df_between
MSE3 = SS_within / df_within
F_value = MS_between / MSE3
# sf是右尾概率P(F >= 当前F)，即ANOVA的P值。
F_p = stats.f.sf(F_value, df_between, df_within)
print(f"log总均值={grand_log_mean:.12f}")
print(f"SS_between={SS_between:.12f}, df_between={df_between}, MS_between={MS_between:.12f}")
print(f"SS_within={SS_within:.12f}, df_within={df_within}, MSE={MSE3:.12f}")
print(f"F={F_value:.12f}, 右尾P={F_p:.12f}")
log_groups = []
for g in ["A", "B", "C"]:
    log_groups.append(d.loc[d["group"] == g, "ln_value"].to_numpy())
# *log_groups把列表中的A、B、C数组依次传给f_oneway。
native_anova = stats.f_oneway(*log_groups)
print("scipy.stats.f_oneway（classical同方差ANOVA）：", native_anova)
# assert核对两种算法是否一致；无报错即通过，不是显著性判断。
assert np.allclose([native_anova.statistic, native_anova.pvalue], [F_value, F_p])

# %% 4. 反变换几何均数与预先指定A/B的等方差t区间
# exp是log的反函数：组log均值取exp，得到以ng/mL表示的几何均数。
geo = np.exp(log_summary["mean"])
print("几何均数（exp(log均值)）：")
print(geo)
# ttest_ind比较两个独立组；equal_var=True只用A、B估计共同方差。
# 输入顺序固定A在前、B在后，故差为A−B，反变换后比值为A/B。
ab_test = stats.ttest_ind(
    d.loc[d["group"] == "A", "ln_value"],
    d.loc[d["group"] == "B", "ln_value"],
    equal_var=True,
)
ab_df = ab_test.df
ab_log_difference = log_summary.loc["A", "mean"] - log_summary.loc["B", "mean"]
# confidence_interval返回log均值差的区间；low/high分别是下限/上限。
# 两个端点取exp得到比值区间，判断相等时看是否包含1。
native_ci = ab_test.confidence_interval(confidence_level=0.95)
ab_ci = np.array([native_ci.low, native_ci.high])
gmr = np.exp(ab_log_difference)
gmr_ci = np.exp(ab_ci)
print(f"A/B log差={ab_log_difference:.7f}, df={ab_df}, t={ab_test.statistic:.7f}, 双侧P={ab_test.pvalue:.7f}")
print(f"log差95% CI=({ab_ci[0]:.6f}, {ab_ci[1]:.6f})")
print(f"A/B 几何均数比={gmr:.6f}, 95% CI=({gmr_ci[0]:.6f}, {gmr_ci[1]:.6f})")

# %% 5. Kruskal-Wallis：原值与ln值的原生核对
# kruskal接收各组的数值数组，给出三组整体秩检验；取ln后排序不变。
raw_arrays = []
log_arrays = []
for g in ["A", "B", "C"]:
    raw_arrays.append(d.loc[d["group"] == g, "value"].to_numpy())
    log_arrays.append(d.loc[d["group"] == g, "ln_value"].to_numpy())
raw_kw = stats.kruskal(*raw_arrays)
log_kw = stats.kruskal(*log_arrays)
print(f"原值KW：H={raw_kw.statistic:.10f}, 卡方渐近P={raw_kw.pvalue:.10f}")
print(f"ln值KW：H={log_kw.statistic:.10f}, 卡方渐近P={log_kw.pvalue:.10f}")
print("Kruskal-Wallis零假设是各组同分布；只有形状与离散程度相同时才解释为位置/中位数差异。")

# %% 6. 单位变式：×1000后重算log ANOVA、GMR、CI和Shapiro
# copy保留原表。先猜测哪些结果随单位改变，再看后面的重新计算。
scaled = d.copy()
scaled["value"] = scaled["value"] * 1000
scaled["ln_value"] = np.log(scaled["value"])
scaled_log_means = scaled.groupby("group")["ln_value"].mean()
scaled_group_counts = scaled.groupby("group").size()
scaled_grand_mean = scaled["ln_value"].mean()
scaled_ss_between = (scaled_group_counts * (scaled_log_means-scaled_grand_mean)**2).sum()
scaled_ss_within = ((scaled["ln_value"]-scaled["group"].map(scaled_log_means))**2).sum()
scaled_f = (scaled_ss_between / df_between) / (scaled_ss_within / df_within)
scaled_f_p = stats.f.sf(scaled_f, df_between, df_within)
scaled_ab_difference = scaled_log_means["A"] - scaled_log_means["B"]
scaled_ab_test = stats.ttest_ind(
    scaled.loc[scaled.group == "A", "ln_value"],
    scaled.loc[scaled.group == "B", "ln_value"], equal_var=True,
)
scaled_native_ci = scaled_ab_test.confidence_interval(confidence_level=0.95)
scaled_ci = np.array([scaled_native_ci.low, scaled_native_ci.high])
scaled_raw_diff = scaled.loc[scaled.group == "A", "value"].mean() - scaled.loc[scaled.group == "B", "value"].mean()
print(f"换单位后A-B均数差={scaled_raw_diff:.6f} pg/mL")
scaled_gmr = np.exp(scaled_ab_difference)
scaled_gmr_ci = np.exp(scaled_ci)
scaled_raw_kw = stats.kruskal(*[scaled.loc[scaled.group == g, "value"] for g in ["A", "B", "C"]])
scaled_log_kw = stats.kruskal(*[scaled.loc[scaled.group == g, "ln_value"] for g in ["A", "B", "C"]])
print(f"×1000后log ANOVA F={scaled_f:.12f}, P={scaled_f_p:.12f}")
print(f"×1000后GMR={scaled_gmr:.6f}, CI=({scaled_gmr_ci[0]:.6f}, {scaled_gmr_ci[1]:.6f})")
print(f"×1000后KW原值H={scaled_raw_kw.statistic:.10f}, P={scaled_raw_kw.pvalue:.10f}")
for g in ["A", "B", "C"]:
    scaled_raw_sw = stats.shapiro(scaled.loc[scaled.group == g, "value"])
    scaled_log_sw = stats.shapiro(scaled.loc[scaled.group == g, "ln_value"])
    original_raw_sw = stats.shapiro(d.loc[d.group == g, "value"])
    original_log_sw = stats.shapiro(d.loc[d.group == g, "ln_value"])
    assert np.allclose(scaled_raw_sw, original_raw_sw)
    assert np.allclose(scaled_log_sw, original_log_sw)
    print(f"×1000后{g}原值SW P={scaled_raw_sw.pvalue:.11f}, ln值SW P={scaled_log_sw.pvalue:.11f}")
# isclose/allclose允许极小的浮点舍入差；后面的assert只核对换单位关系。
assert np.isclose(scaled_raw_diff, 1000 * raw_diff)
assert np.allclose(scaled_raw_kw, raw_kw)
assert np.allclose(scaled_log_kw, log_kw)
assert np.isclose(scaled_f, F_value)
assert np.isclose(scaled_f_p, F_p)
assert np.allclose(scaled_ci, ab_ci)
assert np.isclose(scaled_gmr, gmr)
assert np.allclose(scaled_gmr_ci, gmr_ci)
print("单位练习通过：原尺度差换单位；log ANOVA、GMR/CI与SW结论不变。")
