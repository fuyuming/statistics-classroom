# 统计课堂53：Scheffé两两比较（UTF-8，Spyder可分节运行）
# 目标：从原始读数得到B-A、C-A、B-C的普通t与Scheffé区间。
# 第6节对照Tukey–Kramer；第7节计算B、C均数平均相对A的Scheffé线性对比。
# 数据是本篇假设教学数据（单位N）；依赖numpy、pandas、scipy；结果只打印。
# Spyder在项目根目录运行时可Ctrl+Enter/F5；不依赖__file__。

# %% 1. 读取数据与组均数
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

# 从当前目录找共享CSV；若当前在代码目录，就到上一级找。
candidate_paths = [Path.cwd() / "data.csv", Path.cwd().parent / "data.csv"]
csv_path = None
for candidate in candidate_paths:
    if candidate.exists():
        csv_path = candidate
        break
if csv_path is None:
    raise FileNotFoundError("找不到data.csv，请从项目根目录或代码目录运行。")
# read_csv返回一张带字段名的数据表；每行是一个试件。
data = pd.read_csv(csv_path)
required = {"id", "group", "force_N"}
if not required.issubset(data.columns):
    raise ValueError("缺少id、group或force_N字段。")
if data.isna().any().any():
    raise ValueError("数据含缺失值。")
groups = ["A", "B", "C"]
# Categorical把group设为类别，并指定A、B、C的顺序。
data["group"] = pd.Categorical(data["group"], categories=groups, ordered=True)
if data["group"].isna().any():
    raise ValueError("group必须只包含A、B、C。")
print(data.head())
# groupby按工艺分组，observed=False保留定义的三组；["force_N"]取力值列。
# mean返回组均数，size返回每组行数，再用reindex排成A、B、C顺序。
means = data.groupby("group", observed=False)["force_N"].mean()
means = means.reindex(groups)  # reindex按A、B、C排列
ns = data.groupby("group", observed=False).size()
ns = ns.reindex(groups)
if (ns == 0).any():
    raise ValueError("A、B、C三组都必须有数据。")
summary = pd.DataFrame({"mean_N": means, "n": ns})
print(summary)

# %% 2. 用组内偏差得到SSE、自由度和MSE
# SSE是误差平方和（组内平方和），MSE是均方误差（误差均方）；MSE=SSE/nu。
N = len(data)
k = len(groups)
nu = N - k  # 估计了k个组均数，剩下N-k个误差自由度
SSE = 0.0
# 每次循环返回一个组名及该组全部记录，计算组内偏差平方和。
for group_name, part in data.groupby("group", observed=False):
    group_mean = part["force_N"].mean()
    deviations = part["force_N"] - group_mean
    squared_deviations = deviations ** 2
    SSE = SSE + float(squared_deviations.sum())
MSE = SSE / nu
print(f"SSE={SSE:.8f} nu={nu} MSE={MSE:.8f}")

# %% 3. 三个两两比较：直接相减并计算普通t
alpha = 0.05  # 改为0.01只改变阈值和区间，不改变调整P的数值
if not 0 < alpha < 1:
    raise ValueError("alpha必须在0和1之间。")
# 每个字典描述一项比较：first减second，contrast是输出名称。
comparisons = [
    {"contrast": "B-A", "first": "B", "second": "A"},
    {"contrast": "C-A", "first": "C", "second": "A"},
    {"contrast": "B-C", "first": "B", "second": "C"},
]
# ppf输入左侧累计概率并返回临界值；双侧alpha=.05左右各留.025，故输入.975。
t_crit = stats.t.ppf(1 - alpha / 2, df=nu)
rows = []
# 循环每次取一份字典；means[first]、ns[first]按组名取均数和件数。
for comparison in comparisons:
    first = comparison["first"]
    second = comparison["second"]
    estimate = float(means[first] - means[second])
    se = float(np.sqrt(MSE * (1 / ns[first] + 1 / ns[second])))
    t_value = estimate / se
    p_t = 2 * stats.t.sf(abs(t_value), df=nu)  # sf右尾，乘2得双侧P
    row = {
        "contrast": comparison["contrast"],
        "estimate_N": estimate,
        "SE_N": se,
        "t": t_value,
        "p_t": p_t,
        "t_low": estimate - t_crit * se,
        "t_high": estimate + t_crit * se,
    }
    rows.append(row)  # 把当前比较的一行结果加入列表
# DataFrame把列表中的每个字典变成表格一行，set_index把比较名称设为行名。
results = pd.DataFrame(rows)
results = results.set_index("contrast")

# %% 4. Scheffé：k是模型组数；F右尾给整族调整P
# F的ppf同样返回分位点；alpha=.05时输入.95。
# dfn=k-1是分子自由度，dfd=nu是误差自由度。
f_crit = stats.f.ppf(1 - alpha, dfn=k - 1, dfd=nu)
S = float(np.sqrt((k - 1) * f_crit))
results["F_scheffe"] = results["t"] ** 2 / (k - 1)
# sf直接返回右尾概率，按Scheffé共同F界限换算调整P。
results["p_scheffe"] = stats.f.sf(results["F_scheffe"], dfn=k - 1, dfd=nu)
results["scheffe_low"] = results["estimate_N"] - S * results["SE_N"]
results["scheffe_high"] = results["estimate_N"] + S * results["SE_N"]
# where依次判断每行P<alpha，返回对应的拒绝/不拒绝文字。
results["ordinary_decision"] = np.where(results["p_t"] < alpha, "拒绝", "不拒绝")
results["scheffe_decision"] = np.where(
    results["p_scheffe"] < alpha, "拒绝", "不拒绝"
)
results["decision"] = (
    "普通t:" + results["ordinary_decision"]
    + "; Scheffé:" + results["scheffe_decision"]
)
columns = [
    "estimate_N", "SE_N", "t", "F_scheffe", "p_t", "t_low", "t_high",
    "p_scheffe", "scheffe_low", "scheffe_high", "ordinary_decision",
    "scheffe_decision", "decision",
]
confidence = 100 * (1 - alpha)
print(f"alpha={alpha:.2f} S={S:.8f}（Scheffé置信水平={confidence:.1f}%）")
print(results[columns].to_string(float_format=lambda value: f"{value:.8f}"))

# %% 5. 动态结论：H0是该两组总体均数相等
# iterrows每次返回一行的名称和该行结果；用字段名读取已计算的判断。
for contrast, row in results.iterrows():
    print(f"{contrast}：H0为两组总体均数相等；{row['decision']}。")
print("在模型前提且对应两组总体均数相等的H0下，单项t^2精确对应F(1,nu)。")
print("F_scheffe=t^2/(k-1)用于调整P，不把它声称为F(k-1,nu)。")

# %% 6. Tukey–Kramer：将同一对均数差换到q尺度
# p_scheffe与p_tukey已各自包含多重比较调整，直接与alpha比较，无需再次调整。
# q的分母为SE/sqrt(2)，所以q=sqrt(2)*abs(t)。这里保留整组k和nu。
q_value = np.sqrt(2) * results["t"].abs()
qden = results["SE_N"] / np.sqrt(2)
# studentized_range的ppf返回分位点；依次输入左侧概率、组数k、误差自由度nu。
qcrit = stats.studentized_range.ppf(1 - alpha, k, nu)
# sf返回相应参考分布的右尾概率，给出Tukey–Kramer整族调整P。
p_tukey = stats.studentized_range.sf(q_value, k, nu)
tukey_low = results["estimate_N"] - qcrit * qden
tukey_high = results["estimate_N"] + qcrit * qden
qcrit_scheffe = np.sqrt(2) * S
results["q"] = q_value
results["qcrit"] = qcrit
results["p_tukey"] = p_tukey
results["tukey_low"] = tukey_low
results["tukey_high"] = tukey_high
results["qcrit_scheffe"] = qcrit_scheffe
results["tukey_decision"] = np.where(results["p_tukey"] < alpha, "拒绝", "不拒绝")
# 同一q再与Scheffé门槛比较，应该给出与前面F校准相同的判断。
results["scheffe_q_decision"] = np.where(
    results["q"] > results["qcrit_scheffe"], "拒绝", "不拒绝"
)
print(f"qcrit={qcrit:.8f} qcrit_scheffe={qcrit_scheffe:.8f}")
print("同一q对应的两套门槛和判断（H0为对应两组总体均数相等）：")
print(results[["q", "qcrit", "qcrit_scheffe", "tukey_decision",
               "scheffe_q_decision"]].to_string(
                   float_format=lambda value: f"{value:.8f}"))
print("两种方法各自的调整P和同时区间：")
print(results[["p_tukey", "tukey_low", "tukey_high", "p_scheffe",
               "scheffe_low", "scheffe_high"]].to_string(
                   float_format=lambda value: f"{value:.8f}"))
print("Tukey–Kramer按q参考分布校准P；Scheffé改写到q尺度后仍按F界限校准P。")

# %% 7. 多组线性对比：B、C两个均数的平均减A
# 仍用同一模型的MSE、k、nu和S；不按样本件数改变两个工艺的目标权重。
avg_estimate = float((means["B"] + means["C"]) / 2 - means["A"])
# 三组独立：均数方差MSE/n乘权重平方后相加；A的(-1)^2=1。
avg_variance = MSE * (1 / ns["A"] + 0.5**2 / ns["B"] + 0.5**2 / ns["C"])
avg_se = float(np.sqrt(avg_variance))
avg_t = avg_estimate / avg_se
avg_F = avg_t**2 / (k - 1)
avg_p = float(stats.f.sf(avg_F, dfn=k - 1, dfd=nu))
# 独立的avg_result保留这一行，前面三对比较的results不改变。
avg_result = pd.DataFrame([{
    "estimate_N": avg_estimate,
    "SE_N": avg_se,
    "t": avg_t,
    "F_scheffe": avg_F,
    "p_scheffe": avg_p,
    "scheffe_low": avg_estimate - S * avg_se,
    "scheffe_high": avg_estimate + S * avg_se,
}])
print("B、C均数平均-A：H0为这个加权总体均数差等于0。")
print(avg_result.to_string(index=False, float_format=lambda value: f"{value:.8f}"))
avg_decision = "拒绝" if avg_p < alpha else "不拒绝"
print(f"按当前alpha的Scheffé判断：{avg_decision}。")
