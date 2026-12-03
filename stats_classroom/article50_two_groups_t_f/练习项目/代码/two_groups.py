"""统计课堂50：只有两个组，单因素方差分析为什么会得到F＝t²？
教学数据单位秒，独立传感器；默认B-A，双侧alpha=.05，95%CI。
在RStudio/Spyder/MATLAB选择熟悉的一套。本文件按 # %% 顺序运行；不写文件。
"""
# #开头是说明文字；print把结果显示在控制台。按0—7节顺序运行。
# 前0—4节复现主例；第5节定义辅助函数，第6—7节再做改读数与换方向练习。
# %% 0. 导入与读取：支持项目目录、代码目录和无 __file__ 的交互会话
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

def find_data():
    """按常见启动位置寻找数据文件。"""
    project = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path.cwd()
    candidates = [project / "data.csv", Path.cwd() / "data.csv", Path.cwd().parent / "data.csv"]
    for path in candidates:
        if path.exists():
            return path
    raise FileNotFoundError("找不到 data.csv；请在练习项目目录或代码目录运行。")

data_path = find_data()
data = pd.read_csv(data_path)
# CSV一行一只传感器；group为型号，seconds为稳定时间（秒）。
assert {"group", "seconds"}.issubset(data.columns), "CSV须有group和seconds列。"
assert set(data["group"]) == {"A", "B"}, "本篇比较A、B两组。"
assert np.isfinite(data["seconds"]).all(), "稳定时间须为无缺失的有限数值。"
assert data.groupby("group").size().ge(2).all(), "每组至少需要两个观测估计样本方差。"
print(f"读取：{data_path}\n{data.to_string(index=False)}")

# %% 1. 主例：按组看样本量、均值和样本方差（pandas var 默认 ddof=1）

# 本节先看数据：loc按条件选行，再取seconds列；to_numpy转成数值数组。
A = data.loc[data["group"] == "A", "seconds"].to_numpy(float)
B = data.loc[data["group"] == "B", "seconds"].to_numpy(float)
nA = len(A)
nB = len(B)
meanA = A.mean()
meanB = B.mean()
varA = A.var(ddof=1)
varB = B.var(ddof=1)
# ddof=1使分母为n−1；这估计个体波动，尚不是均数差标准误。
assert varA > 0 and varB > 0, "逆方差加权公式要求两组样本方差均大于0。"
delta = meanB - meanA
direction = "B-A"

# %% 2. 共同方差模型：组内平方和、MSE 和独立计算的 ANOVA F
# 本节问题：把总变异分成组间和组内后，F从哪里来？
# 两组各估计一个均数，故组内df=(nA−1)+(nB−1)。
df_error = nA + nB - 2
# (n−1)乘样本方差，换回该组的组内平方和。
ss_within = (nA - 1) * varA + (nB - 1) * varB
mse = ss_within / df_error
# 总均数按人数加权；ss_between比较组均数与总均数，不是比较两个样本方差。
grand_mean = (nA * meanA + nB * meanB) / (nA + nB)
ss_between = nA * (meanA - grand_mean) ** 2 + nB * (meanB - grand_mean) ** 2
ss_total = ((data["seconds"] - grand_mean) ** 2).sum()
print(f"ANOVA平方和：总={ss_total:.8f}，组内={ss_within:.8f}，组间={ss_between:.8f}；总df={nA+nB-1}，组间df=1，组内df={df_error}。")
# 均数方差要除以n；两组独立，均数差的方差相加。
se_equal = np.sqrt(mse * (1 / nA + 1 / nB))
t_equal = delta / se_equal
F_equal = (ss_between / 1) / mse
# abs取绝对值；t分布对称，右尾概率乘2就是双侧P。
p_t_equal = 2 * stats.t.sf(abs(t_equal), df_error)  # sf 是右尾生存函数
# F本身已合并两个差异方向，故只取右尾，不再乘2。
p_F_equal = stats.f.sf(F_equal, 1, df_error)
tcrit_equal = stats.t.ppf(0.975, df_error)  # 双侧95% CI的0.975分位点
# ppf(.975)的左侧面积是97.5%；两端各留2.5%，得到双侧95%区间。
ci_equal = (float(delta - tcrit_equal * se_equal), float(delta + tcrit_equal * se_equal))

# %% 3. Welch：各组均值方差 s²/n，独立计算逆方差权重的 F
# 本节问题：不用共同MSE时，两个均数的方差怎样分别进入推断？
# component对应正文的v=s²/n，weight是其倒数。
componentA = varA / nA
componentB = varB / nB
weightA, weightB = 1 / componentA, 1 / componentB
weighted_mean = (weightA * meanA + weightB * meanB) / (weightA + weightB)
se_welch = np.sqrt(componentA + componentB)
# 按正文的Welch–Satterthwaite公式分开写分子、分母；自由度不用取整。
df_numerator = (componentA + componentB) ** 2
df_denominator = componentA**2 / (nA - 1) + componentB**2 / (nB - 1)
df_welch = df_numerator / df_denominator
t_welch = delta / se_welch
F_welch = (weightA * (meanA - weighted_mean) ** 2 + weightB * (meanB - weighted_mean) ** 2)
p_t_welch = 2 * stats.t.sf(abs(t_welch), df_welch)
p_F_welch = stats.f.sf(F_welch, 1, df_welch)
tcrit_welch = stats.t.ppf(0.975, df_welch)
ci_welch = (float(delta - tcrit_welch * se_welch), float(delta + tcrit_welch * se_welch))

# %% 4. 读结果，并与原生函数核对
# 读法：delta对应正文的样本均数差d；SE是差值标准误，df是参考分布自由度。
# 同一方法内p_t与p_F相同，F=t²；比较方向从delta及区间读取。
print(f"\n=== 主例：{direction}（秒）===")
print(f"nA={nA}, nB={nB}; A均值={meanA:.8f}, B均值={meanB:.8f}, 差={delta:.8f}")
print(f"方差A={varA:.8f}, 方差B={varB:.8f}; SS组内={ss_within:.8f}, MSE={mse:.8f}, df={df_error}")
print(f"经典：SS组间={ss_between:.8f}, SE={se_equal:.8f}, t={t_equal:.8f}, F={F_equal:.8f}, p_t={p_t_equal:.8f}, p_F={p_F_equal:.8f}, 95%CI={ci_equal}")
print(f"Welch：权重=({weightA:.8f},{weightB:.8f}), 加权均值={weighted_mean:.8f}, SE={se_welch:.8f}, t={t_welch:.8f}, df={df_welch:.8f}, F={F_welch:.8f}, p_t={p_t_welch:.8f}, p_F={p_F_welch:.8f}, 95%CI={ci_welch}")
# equal_var=True合并方差；False分别估计方差并采用Welch近似自由度。
# SciPy默认True，此处两套都写明参数。
native_equal = stats.ttest_ind(B, A, equal_var=True)
native_welch = stats.ttest_ind(B, A, equal_var=False)
native_anova = stats.f_oneway(A, B)
print("SciPy equal_var=True：", native_equal)
print("SciPy equal_var=False（Welch）：", native_welch)
print("SciPy f_oneway：", native_anova)
# allclose比较未舍入结果，只允许浮点误差；无报错是算法一致，不是显著性。
np.testing.assert_allclose([t_equal, p_t_equal, F_equal], [native_equal.statistic, native_equal.pvalue, native_anova.statistic], rtol=1e-10, atol=1e-12)
np.testing.assert_allclose([t_welch, df_welch, p_t_welch], [native_welch.statistic, native_welch.df, native_welch.pvalue], rtol=1e-10, atol=1e-12)
np.testing.assert_allclose([F_equal, F_welch], [t_equal**2, t_welch**2], rtol=1e-10, atol=1e-12)
np.testing.assert_allclose([p_t_equal, p_t_welch], [p_F_equal, p_F_welch], rtol=1e-10, atol=1e-12)
print("手算、原生函数及两套F=t²核对一致。")

alpha = 0.05
for name, value in [("共同方差法", p_t_equal), ("Welch法", p_t_welch)]:
    decision = "拒绝" if value < alpha else "未拒绝"
    print(f"{name}：P={value:.6f}，在α={alpha}下{decision}两总体均数相等的原假设。")

# %% 5. 变式辅助函数
# 此函数复用同样公式，仅处理下面两个对照，主例变量保留在顶层。
def analyze(frame, label, reverse=False):
    """逐步计算一组结果；reverse 只交换比较方向，不改变原始时间。"""
    A = frame.loc[frame["group"] == "A", "seconds"].to_numpy(float)
    B = frame.loc[frame["group"] == "B", "seconds"].to_numpy(float)
    nA, nB = len(A), len(B)
    meanA, meanB = A.mean(), B.mean()
    varA, varB = A.var(ddof=1), B.var(ddof=1)  # 样本方差分母为 n-1
    first, second = (B, A) if reverse else (A, B)
    first_mean, second_mean = first.mean(), second.mean()
    delta = second_mean - first_mean
    direction = "A-B" if reverse else "B-A"

    # 经典共同方差模型：组内平方和、MSE 和独立计算的 ANOVA F
    df_error = nA + nB - 2
    ss_within = (nA - 1) * varA + (nB - 1) * varB
    mse = ss_within / df_error
    grand_mean = (nA * meanA + nB * meanB) / (nA + nB)
    ss_between = nA * (meanA - grand_mean) ** 2 + nB * (meanB - grand_mean) ** 2
    se_equal = np.sqrt(mse * (1 / nA + 1 / nB))
    t_equal = delta / se_equal
    F_equal = (ss_between / 1) / mse
    p_t_equal = 2 * stats.t.sf(abs(t_equal), df_error)  # sf 是右尾生存函数
    p_F_equal = stats.f.sf(F_equal, 1, df_error)
    tcrit_equal = stats.t.ppf(0.975, df_error)  # 双侧95% CI的0.975分位点
    ci_equal = (float(delta - tcrit_equal * se_equal), float(delta + tcrit_equal * se_equal))

    # Welch：各组均值方差 s²/n，独立计算逆方差权重的 F
    componentA, componentB = varA / nA, varB / nB
    weightA, weightB = 1 / componentA, 1 / componentB
    weighted_mean = (weightA * meanA + weightB * meanB) / (weightA + weightB)
    se_welch = np.sqrt(componentA + componentB)
    df_welch = (componentA + componentB) ** 2 / (componentA**2 / (nA - 1) + componentB**2 / (nB - 1))
    t_welch = delta / se_welch
    F_welch = (weightA * (meanA - weighted_mean) ** 2 + weightB * (meanB - weighted_mean) ** 2)
    p_t_welch = 2 * stats.t.sf(abs(t_welch), df_welch)
    p_F_welch = stats.f.sf(F_welch, 1, df_welch)
    tcrit_welch = stats.t.ppf(0.975, df_welch)
    ci_welch = (float(delta - tcrit_welch * se_welch), float(delta + tcrit_welch * se_welch))

    print(f"\n=== {label}：{direction}（秒）===")
    print(f"nA={nA}, nB={nB}; A均值={meanA:.8f}, B均值={meanB:.8f}, 差={delta:.8f}")
    print(f"方差A={varA:.8f}, 方差B={varB:.8f}; SS组内={ss_within:.8f}, MSE={mse:.8f}, df={df_error}")
    print(f"经典：SS组间={ss_between:.8f}, SE={se_equal:.8f}, t={t_equal:.8f}, F={F_equal:.8f}, p_t={p_t_equal:.8f}, p_F={p_F_equal:.8f}, 95%CI={ci_equal}")
    print(f"Welch：权重=({weightA:.8f},{weightB:.8f}), 加权均值={weighted_mean:.8f}, SE={se_welch:.8f}, t={t_welch:.8f}, df={df_welch:.8f}, F={F_welch:.8f}, p_t={p_t_welch:.8f}, p_F={p_F_welch:.8f}, 95%CI={ci_welch}")
    # equal_var 必须显式写出：SciPy 默认 equal_var=True，并非 Welch。
    native_equal = stats.ttest_ind(second, first, equal_var=True)
    native_welch = stats.ttest_ind(second, first, equal_var=False)
    native_anova = stats.f_oneway(A, B)
    print("SciPy equal_var=True：", native_equal)
    print("SciPy equal_var=False（Welch）：", native_welch)
    print("SciPy f_oneway：", native_anova)
    # allclose比较未舍入结果，只允许浮点误差；无报错是算法一致，不是显著性。
    np.testing.assert_allclose([t_equal, p_t_equal, F_equal], [native_equal.statistic, native_equal.pvalue, native_anova.statistic], rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose([t_welch, df_welch, p_t_welch], [native_welch.statistic, native_welch.df, native_welch.pvalue], rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose([F_equal, F_welch], [t_equal**2, t_welch**2], rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose([p_t_equal, p_t_welch], [p_F_equal, p_F_welch], rtol=1e-10, atol=1e-12)
    print("手算、原生函数及两套F=t²核对一致。")

# %% 6. 变式：B 最后一个观测由21改为17，不覆盖主例
# 运行前先预测：B均数是否改变？组内波动是否改变？F=t²还会成立吗？
# copy保留主例，不把修改写回原始CSV。
variant = data.copy()
b_indices = variant.index[variant["group"] == "B"]
variant.loc[b_indices[-1], "seconds"] = 17
analyze(variant, "B最后一个观测改为17")

# %% 7. 方向对照：保留原始时间，只交换 first/second 的作差顺序
# 先预测：差值和t变号，区间[L,U]变为[−U,−L]；F、df和双侧P不变。
# reverse=True仅交换作差顺序，不改变任何传感器的原始时间。
analyze(data, "交换方向", reverse=True)
