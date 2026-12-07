"""统计课堂53：Scheffé 线性对比（Spyder 可分节运行）。

目标是从本篇构造的假设教学数据（单位 N）计算普通 t 与 Scheffé 区间。
文件使用 UTF-8；依赖 numpy、pandas、scipy；输出只显示在控制台。
Spyder打开项目文件夹后，Ctrl+Enter依次运行小节，或按F5运行全文。
"""

# %% 1. 读取数据：先确认字段和示例行
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def find_data():
    """兼容 Spyder 无 __file__：依次检查当前目录和上一级目录。"""
    candidates = [Path.cwd() / "data.csv", Path.cwd().parent / "data.csv"]
    if "__file__" in globals():
        code_dir = Path(__file__).resolve().parent
        candidates.append(code_dir / "data.csv")
        candidates.append(code_dir.parent / "data.csv")
    for candidate in candidates:
        if candidate.exists():
            return candidate
    raise FileNotFoundError("找不到 data.csv：请从项目根目录或代码目录运行。")


csv_path = find_data()
data = pd.read_csv(csv_path)  # read_csv 读取共享 CSV，并保留原始字段
if data.isna().any().any():
    raise ValueError("数据含缺失值，请先处理后再分析。")
required_columns = {"id", "group", "force_N"}
if not required_columns.issubset(data.columns):
    raise ValueError("缺少必要字段 id、group 或 force_N。")
print("数据列：", list(data.columns))
print(data.head())
groups = ["A", "B", "C"]
data["group"] = pd.Categorical(data["group"], categories=groups, ordered=True)
# Categorical 固定组顺序；groupby 按组汇总，observed=False 保留三组；reindex 排序。
if data["group"].isna().any():
    raise ValueError("group 必须只包含 A、B、C 三组。")

# ["force_N"]取力值这一列；mean求均数，size数行数；结果按A、B、C重排。
means = data.groupby("group", observed=False)["force_N"].mean().reindex(groups)
ns = data.groupby("group", observed=False).size().reindex(groups)
if (ns == 0).any():
    raise ValueError("A、B、C 三组都必须有数据。")
print("组均值：", means.to_dict())
print("样本量：", ns.to_dict())

# %% 2. 用组内偏差计算 SSE、自由度和 MSE
N = len(data)
k = len(groups)
nu = N - k  # 估计了k个组均数后，留下N-k个误差自由度
SSE = 0.0
# 每次循环取一个组：group_name是组名，part是该组的全部记录。
for group_name, part in data.groupby("group", observed=False):
    group_mean = part["force_N"].mean()
    deviations = part["force_N"] - group_mean
    SSE = SSE + (deviations ** 2).sum()
MSE = SSE / nu
print(f"SSE={SSE:.8f}  nu={nu}  MSE={MSE:.8f}")

# %% 3. 每行一个对比，计算普通 t 结果
alpha = 0.05  # 改成 0.01 可练习 99% 校准
if not 0 < alpha < 1:
    raise ValueError("alpha 必须在 0 和 1 之间。")
contrast_names = ["对比1", "对比2", "对比3"]
# 每行依次是 A、B、C 系数；第三行是等权平均减 A。
contrast_matrix = np.array([
    [-1, 1, 0],
    [-1, 0, 1],
    [-1, 0.5, 0.5],
], dtype=float)
print("\n当前系数（列顺序 A、B、C）：")
print(pd.DataFrame(contrast_matrix, index=contrast_names, columns=groups))
# axis=1表示按行求和；allclose允许浮点运算的微小舍入误差。
if not np.allclose(contrast_matrix.sum(axis=1), 0):
    raise ValueError("每行对比系数必须加总为 0。")
t_crit = stats.t.ppf(1 - alpha / 2, df=nu)  # ppf 的 .975 是双侧5%分位点
rows = []
for name, coefficients in zip(contrast_names, contrast_matrix):  # zip 配对名称与系数行
    # dot 是对应元素相乘后求和；**2 是逐元素平方。
    mean_values = means.to_numpy()  # to_numpy 取出可逐元素运算的数值向量
    sample_sizes = ns.to_numpy()
    estimate = float(np.dot(coefficients, mean_values))
    se = float(np.sqrt(MSE * np.sum(coefficients ** 2 / sample_sizes)))
    t_value = estimate / se
    p_t = 2 * stats.t.sf(abs(t_value), df=nu)  # sf 给右尾；乘2得到双侧 P
    t_low = estimate - t_crit * se
    t_high = estimate + t_crit * se
    rows.append({"contrast": name, "estimate": estimate, "SE": se,
                 "t": t_value, "p_t": p_t,
                 "t_low": t_low, "t_high": t_high})
# 每个字典是一行结果，DataFrame合成表；set_index将对比名设为行名。
results = pd.DataFrame(rows).set_index("contrast")

# %% 4. Scheffé 校准：保护所有零和线性对比
# F的ppf输入左侧累计概率并返回临界点；alpha=.05时输入.95。
# dfn是分子自由度k-1，dfd是分母自由度nu。
f_crit = stats.f.ppf(1 - alpha, dfn=k - 1, dfd=nu)
S = float(np.sqrt((k - 1) * f_crit))
results["scheffe_low"] = results["estimate"] - S * results["SE"]
results["scheffe_high"] = results["estimate"] + S * results["SE"]
f_value = (results["t"] / np.sqrt(k - 1)) ** 2
results["p_scheffe"] = stats.f.sf(f_value, dfn=k - 1, dfd=nu)
print(f"\nalpha={alpha:.2f}  t_crit={t_crit:.10f}  Scheffe_S={S:.10f}")
print(results.to_string(float_format=lambda value: f"{value:.8f}"))
print(f"普通区间的单项置信水平为{100 * (1 - alpha):.1f}%；")
print(f"Scheffé区间的同时置信水平为{100 * (1 - alpha):.1f}%，覆盖整族零和对比。")

# %% 5. 让结论随输入改变，并回顾整体 ANOVA
for name, row in results.iterrows():  # iterrows 每次返回一行及其名称
    if row["p_t"] < alpha:
        ordinary = "普通 t：拒绝H0"
    else:
        ordinary = "普通 t：不拒绝H0"
    if row["p_scheffe"] < alpha:
        scheffe = "Scheffé：拒绝H0"
    else:
        scheffe = "Scheffé：不拒绝H0"
    print(f"{name}（对比为0）：{ordinary}；{scheffe}。")
grand_mean = data["force_N"].mean()
SSB = 0.0
for n, mean in zip(ns, means):
    SSB = SSB + n * (mean - grand_mean) ** 2
F_overall = (SSB / (k - 1)) / MSE
p_overall = stats.f.sf(F_overall, dfn=k - 1, dfd=nu)
print(f"整体 ANOVA F={F_overall:.8f}，P={p_overall:.8f}（整体检验，不是某一对比。）")
print("每个对比的 H0 是该加权均值差等于0；Scheffé 调整 P 用于整族校准，")
print("不表示单项统计量本身服从一个新的 F 分布。")
