"""统计课堂49 · Tukey–Kramer比较不等组量，Tukey HSD与SNK比较整族误报。Spyder可按# %%分节执行；默认不写结果。"""

# %% 0. 参数与工具
import os
import numpy as np
import pandas as pd
from scipy.stats import t, studentized_range

# Spyder逐节执行时可能没有__file__，先把工作目录设为本项目根目录。
from pathlib import Path

if "__file__" in globals():
    ROOT = str(Path(__file__).resolve().parent.parent)
else:
    ROOT = str(Path.cwd().parent if Path.cwd().name == "code" else Path.cwd())
UNIT_SCALE = float(os.getenv("UNIT_SCALE", "1"))
SAVE_RESULTS = os.getenv("SAVE_RESULTS", "FALSE").upper() == "TRUE"
OUT = os.path.join(ROOT, "results", "Python")
if SAVE_RESULTS:
    os.makedirs(OUT, exist_ok=True)


def save(df, name):
    if SAVE_RESULTS:
        df.to_csv(os.path.join(OUT, name), index=False)


# %% 1. 从原始20个观测计算等n汇总
raw = pd.read_csv(os.path.join(ROOT, "data", "scaffold.csv"))
raw["modulus"] *= UNIT_SCALE
groups = raw["group"].drop_duplicates().tolist()
means = raw.groupby("group", sort=False)["modulus"].mean()
ns_equal = raw.groupby("group", sort=False).size().to_numpy()
N, k = len(raw), len(groups)
df = N - k
SSE = sum(
    ((g["modulus"] - g["modulus"].mean()) ** 2).sum()
    for _, g in raw.groupby("group", sort=False)
)
MSE = SSE / df
qscale = np.sqrt(MSE / ns_equal[0])
q13_obs = abs(means["A1"] - means["A3"]) / qscale
qcrit = studentized_range.ppf(0.95, k, df)
HSD = qcrit * qscale
print("Section 1", means.to_dict(), "MSE", MSE, "df", df)
save(
    pd.DataFrame({"group": groups, "mean": means.to_numpy(), "n": ns_equal}),
    "section1_equal_summary.csv",
)

# %% 2. Q2与Q4右尾
q2_tail = 2 * t.sf(q13_obs / np.sqrt(2), df)
q4_tail = studentized_range.sf(q13_obs, k, df)
section2 = pd.DataFrame(
    {"nmeans": [2, k], "q": [q13_obs, q13_obs], "right_tail": [q2_tail, q4_tail]}
)
print("同一观测q：固定一对与全部组对校准得到不同右尾概率。")
print(section2)
save(section2, "section2_q2_q4.csv")

# %% 3. 全局零假设模拟
B = 100000
rng = np.random.default_rng(20261130)
Z = rng.standard_normal((B, 4))
den = np.sqrt(rng.chisquare(df, B) / df)
q13_sim = np.abs(Z[:, 0] - Z[:, 2]) / den
qmax_sim = (Z.max(axis=1) - Z.min(axis=1)) / den
single_t_cut = np.sqrt(2) * t.ppf(0.975, df)
events = [
    q13_sim >= q13_obs,
    qmax_sim >= q13_obs,
    qmax_sim > qcrit,
    qmax_sim >= single_t_cut,
]
est = np.array([x.mean() for x in events])
section3 = pd.DataFrame(
    {
        "event": ["q13>=observed", "maxq>=observed", "maxq>qcrit", "all_single_t"],
        "estimate": est,
        "theory": [q2_tail, q4_tail, 0.05, studentized_range.sf(single_t_cut, k, df)],
        "mc_se": np.sqrt(est * (1 - est) / B),
    }
)
print(section3)
save(section3, "section3_simulation.csv")

# %% 4. 正文一、二节：从表1的试件值算Tukey–Kramer的q、区间和调整P（表2）
raw_unequal = pd.read_csv(os.path.join(ROOT, "data", "scaffold_unequal.csv"))
raw_unequal["modulus"] *= UNIT_SCALE
groups_unequal = raw_unequal["group"].drop_duplicates().tolist()
k_unequal = len(groups_unequal)
summary_unequal = raw_unequal.groupby("group", sort=False).agg(
    n=("modulus", "size"), mean=("modulus", "mean"),
    SSE_group=("modulus", lambda x: ((x - x.mean()) ** 2).sum())
).reindex(groups_unequal)
ns = summary_unequal["n"].to_numpy()
df_unequal = len(raw_unequal) - k_unequal
SSE_unequal = summary_unequal["SSE_group"].sum()
MSE_unequal = SSE_unequal / df_unequal
grand_unequal = raw_unequal["modulus"].mean()
ss_between_unequal = (summary_unequal["n"] * (summary_unequal["mean"] - grand_unequal) ** 2).sum()
F_unequal = (ss_between_unequal / (k_unequal - 1)) / MSE_unequal
print("表1：总均数", grand_unequal, "组间平方和", ss_between_unequal, "F", F_unequal)
qcrit_unequal = studentized_range.ppf(0.95, k_unequal, df_unequal)
print("不等n原始表汇总", "N", len(raw_unequal), "SSE", SSE_unequal, "df(MSE)", df_unequal, "MSE", MSE_unequal)
print(summary_unequal.reset_index())
save(summary_unequal.reset_index(), "section4_unequal_summary.csv")
rows = []
for i in range(k_unequal - 1):
    for j in range(i + 1, k_unequal):
        diff = summary_unequal.iloc[i]["mean"] - summary_unequal.iloc[j]["mean"]
        se = np.sqrt(MSE_unequal * (1 / ns[i] + 1 / ns[j]))
        q_scale = se / np.sqrt(2)
        q = abs(diff) / q_scale  # Tukey studentized-range statistic for this pair
        crit_diff = qcrit_unequal * q_scale
        rows.append(
            {
                "pair": f"{groups_unequal[i]}-{groups_unequal[j]}",
                "n_i": ns[i], "n_j": ns[j],
                "diff": diff,
                "se": se,
                "q_scale": q_scale,
                "q": q,
                "p_tukey": studentized_range.sf(q, k_unequal, df_unequal),
                "q_critical": qcrit_unequal,
                "crit_diff": crit_diff,
                "lower": diff - crit_diff,
                "upper": diff + crit_diff,
            }
        )
section4 = pd.DataFrame(rows)
print("表2：q是本对的Tukey学生化极差统计量。q_scale是本对的分母；q_critical是各对共用的临界值。")
print(section4.to_string(index=False))
save(section4, "section4_tukey_kramer.csv")

# %% 5. 单位变换结果
diff13 = means["A1"] - means["A3"]
se13 = np.sqrt(MSE * (1 / ns_equal[0] + 1 / ns_equal[2]))
section5 = pd.DataFrame(
    {
        "quantity": ["diff_A1_A3", "SE_A1_A3", "MSE", "HSD", "q13", "p_tukey"],
        "value": [diff13, se13, MSE, HSD, q13_obs, q4_tail],
        "unit": ["kPa" if UNIT_SCALE == 1000 else "MPa"] * 2
        + [
            ("kPa²" if UNIT_SCALE == 1000 else "MPa²"),
            ("kPa" if UNIT_SCALE == 1000 else "MPa"),
            "无量纲",
            "无量纲",
        ],
    }
)
print(section5)
save(section5, "section5_units.csv")

# %% 6. 观察题SNK：逐步门控，不称强FWER调整P
# order保存排序前的组标签位置；端点相等性仍按原标签判断。
order = np.argsort(-means.to_numpy())
crit_snk = {r: studentized_range.ppf(0.95, r, df) for r in (2, 3, 4)}
rej = {}
snk_rows = []
for r in (4, 3, 2):
    for i in range(k - r + 1):
        j = i + r - 1
        q = (means.iloc[order[i]] - means.iloc[order[j]]) / qscale
        lp = studentized_range.sf(q, r, df)
        # 两个直接父区间已带有更外层的限制，所以检查它们即可。
        gate = (i == 0 or rej[(i - 1, j)]) and (j == k - 1 or rej[(i, j + 1)])
        rr = gate and q > crit_snk[r]
        rej[(i, j)] = rr
        snk_rows.append(
            {
                "i": i,
                "j": j,
                "pair": f"{groups[order[i]]}-{groups[order[j]]}",
                "r": r,
                "q": q,
                "local_p": lp,
                "reject": rr,
            }
        )
# 取包含当前两端点的所有连续区间局部P的最大值。
snk_obs = pd.DataFrame(snk_rows)
snk_obs["step_p"] = [
    snk_obs.loc[(snk_obs.i <= row.i) & (snk_obs.j >= row.j), "local_p"].max()
    for _, row in snk_obs.iterrows()
]
save(snk_obs, "SNK_observed.csv")
print("local_p是当前跨度的局部尾概率；step_p保留包含区间的限制。")
print(snk_obs)

# %% 7. 正文三、四节：Tukey HSD与SNK怎样逐轮计误报（表3）
B = 100000
model_n = 5
model_df = 4 * (model_n - 1)
model_crit = {r: studentized_range.ppf(0.95, r, model_df) for r in (2, 3, 4)}
rng = np.random.default_rng(20261130)
Z = rng.standard_normal((B, 4))
U = rng.chisquare(model_df, B)
model_sigma = 1.0 * UNIT_SCALE
cluster_gap = 4.0 * UNIT_SCALE
scale_q = model_sigma * np.sqrt(U / model_df / model_n)


def snk_case(mu):
    # 按各组真实均数平移；标准差和均数均随单位一起缩放。
    X = mu + Z * model_sigma / np.sqrt(model_n)
    O = np.argsort(-X, axis=1)
    rejected = np.zeros((B, 4, 4), dtype=bool)
    snk_false = np.zeros(B, dtype=bool)
    tukey_false = np.zeros(B, dtype=bool)
    for r in (4, 3, 2):
        for i in range(5 - r):
            j = i + r - 1
            q = (X[np.arange(B), O[:, i]] - X[np.arange(B), O[:, j]]) / scale_q
            gate = np.ones(B, dtype=bool)
            if i > 0:
                gate &= rejected[:, i - 1, j]
            if j < 3:
                gate &= rejected[:, i, j + 1]
            rr = gate & (q > model_crit[r])
            rejected[:, i, j] = rr
            # 只把真实均数相等的组对被拒绝记为误报。
            null = mu[O[:, i]] == mu[O[:, j]]
            snk_false |= rr & null
            tukey_false |= (q > model_crit[4]) & null
    return tukey_false.sum(), snk_false.sum()


caseA = snk_case(np.array([0, 0, 0, 0]))
caseB = snk_case(np.array([0, 0, cluster_gap, cluster_gap]))
fwer = pd.DataFrame(
    {
        "scenario": ["全相等", "两簇分别相等"],
        "rounds": B,
        "Tukey_false_rounds": [caseA[0], caseB[0]],
        "SNK_false_rounds": [caseA[1], caseB[1]],
    }
)
fwer["Tukey"] = fwer["Tukey_false_rounds"] / B
fwer["SNK"] = fwer["SNK_false_rounds"] / B
fwer["Tukey_mc_se"] = np.sqrt(fwer.Tukey * (1 - fwer.Tukey) / B)
fwer["SNK_mc_se"] = np.sqrt(fwer.SNK * (1 - fwer.SNK) / B)
print("表3：每种方法每轮只记0或1。误报轮数除以总轮数，就是该方法的整族误报率估计。")
print(fwer.to_string(index=False))
save(fwer, "FWER_scenarios.csv")

# 完整四组门槛下，一对真零假设的尾概率及两对联合误报上界。
null_pair_tail = studentized_range.sf(model_crit[4], 2, model_df)
partial_bound = pd.DataFrame(
    {"single_true_pair": [null_pair_tail], "two_pair_union_bound": [2 * null_pair_tail]}
)
print(partial_bound)
save(partial_bound, "partial_null_bound.csv")

# %% 8. 正文第五节：用三篇论文的源表复算四个比较
study_raw = pd.read_csv(os.path.join(ROOT, "data", "study_figures.csv"))


def study_comparison(study, first, second, method):
    values = study_raw.loc[study_raw["study"] == study]
    groups = values.groupby("group")["value"]
    sizes, means = groups.size(), groups.mean()
    k = len(means)
    df = len(values) - k
    sse = ((values["value"] - groups.transform("mean")) ** 2).sum()
    mse = sse / df
    diff = means[first] - means[second]
    q_scale = np.sqrt(mse * (1 / sizes[first] + 1 / sizes[second]) / 2)
    q = abs(diff) / q_scale

    span = k
    outer_pass = True
    if method == "SNK":
        # 图5J有三个等组量组。先检查包含当前组对的较大区间。
        if k != 3 or sizes.nunique() != 1:
            raise ValueError("图5J的这个SNK演算适用于三个等组量组。")
        ordered = means.sort_values().index
        span = abs(ordered.get_loc(first) - ordered.get_loc(second)) + 1
        outer_q = (means.max() - means.min()) / q_scale
        outer_pass = span == k or outer_q > studentized_range.ppf(0.95, k, df)
    q_critical = studentized_range.ppf(0.95, span, df)
    tail_p = studentized_range.sf(q, span, df)
    p_tukey_report = None
    if method != "SNK":
        p_tukey_report = "<0.0001" if tail_p < 0.0001 else f"{tail_p:.7g}"
    return {
        "study": study, "method": method, "pair": f"{first} - {second}",
        "n_i": sizes[first], "n_j": sizes[second], "df": df, "mse": mse, "diff": diff,
        "q_scale": q_scale, "q": q, "span": span, "q_critical": q_critical,
        "crit_diff": q_critical * q_scale, "reject": outer_pass and q > q_critical,
        "p_tukey_report": p_tukey_report,
        "p_local_snk": tail_p if method == "SNK" and outer_pass else np.nan,
    }


study_results = pd.DataFrame([
    study_comparison("Zhang", "D1", "Control", "Tukey–Kramer"),
    study_comparison("Mohanty", "HADF EFF + scramble", "HADF", "Tukey HSD"),
    study_comparison("Murao", "IEL-pretreated PMNs", "Sham", "SNK"),
    study_comparison("Murao", "IEL-pretreated PMNs", "IEL-untreated PMNs", "SNK"),
])
print(study_results.to_string(index=False))
save(study_results, "section8_study_comparisons.csv")
