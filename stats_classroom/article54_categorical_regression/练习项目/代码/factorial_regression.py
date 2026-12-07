# %% 统计课堂54：分类变量进入线性回归（UTF-8）
# 四种孔结构设计、20个独立试件；来源为课堂改编的支架CSV，单位是MPa。
# 在Spyder把项目根目录设为工作目录，从第1节按顺序运行；也可F5整文件运行。
# 依赖NumPy、pandas、statsmodels、SciPy（见requirements.txt）；只打印结果、不保存文件。
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

# %% 1. 读取共享CSV：字段、组均数与样本量
project_dir = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
d = pd.read_csv(project_dir / "data.csv")  # 读取共享CSV。
# 在第0列加入从1开始的CSV行号；len(d)是观测总数。
d.insert(0, "id", range(1, len(d) + 1))
print(d.to_string(index=False))
print("字段：group=孔结构设计；modulus=有效压缩模量（MPa）；id=CSV行号。")
if d[["group", "modulus"]].isna().any().any():
    raise ValueError("group、modulus不能缺失。")
group_order = ["A1", "A2", "A3", "A4"]
if set(d["group"]) != set(group_order):
    raise ValueError("需要且只允许A1、A2、A3、A4四组。")
# groupby按类别分组，size数行数，mean求均数，reindex按A1至A4排列。
group_sizes = d.groupby("group", sort=False).size().reindex(group_order)
group_means = d.groupby("group", sort=False)["modulus"].mean().reindex(group_order)
print(pd.DataFrame({"n": group_sizes, "mean_modulus": group_means}))

# %% 2. 显式建立三列0/1指示变量（A1为参照）
# 比较得到True/False，astype(int)把它们转为1/0。
d["I_A2"] = (d["group"] == "A2").astype(int)
d["I_A3"] = (d["group"] == "A3").astype(int)
d["I_A4"] = (d["group"] == "A4").astype(int)
print("A1为参照：I_A2、I_A3、I_A4分别表示是否属于对应设计；每行只有一个1或全为0。")
print(d[["id", "group", "I_A2", "I_A3", "I_A4"]].to_string(index=False))

# %% 3. A1为参照：ols系数、逐件拟合值/残差与OLS小演示
# ~左边是模量，右边三列共同表示设计类别；公式默认包含截距。
fit_A1 = smf.ols("modulus ~ I_A2 + I_A3 + I_A4", data=d).fit() # ols().fit()返回拟合模型。
print("params是系数，fittedvalues是拟合值，resid是残差，三者单位均为MPa。")
print(fit_A1.params)
print(pd.DataFrame({"id": d["id"], "observed": d["modulus"], "fitted": fit_A1.fittedvalues, "residual": fit_A1.resid}).to_string(index=False))
# OLS让每个观测等权；取A1组后，平方残差并求和比较两个共同拟合值。
# loc先按条件筛选A1行，再取modulus列；**2逐个平方，sum求和。
a1_values = d.loc[d["group"] == "A1", "modulus"]
a1_mean = a1_values.mean()
a1_fit_mean = a1_mean
a1_fit_plus1 = a1_mean + 1
sse_at_mean = ((a1_values - a1_fit_mean) ** 2).sum()
sse_at_plus1 = ((a1_values - a1_fit_plus1) ** 2).sum()
print(pd.DataFrame({"common_fitted": [a1_fit_mean, a1_fit_plus1], "residual_sse": [sse_at_mean, sse_at_plus1]}).to_string(index=False))
print(f"A1均数处SSE最小；上移1 MPa时SSE增加A1人数×1²={sse_at_plus1-sse_at_mean:.10f}。")

# %% 4. 改A2及A4参照：三组差值与预测/残差核对
d["I_A1"] = (d["group"] == "A1").astype(int)
fit_A2 = smf.ols("modulus ~ I_A1 + I_A3 + I_A4", data=d).fit()
fit_A4 = smf.ols("modulus ~ I_A1 + I_A2 + I_A3", data=d).fit()
print("A2参照（截距、A1−A2、A3−A2、A4−A2）：")
print(fit_A2.params)
print("A4参照（截距、A1−A4、A2−A4、A3−A4）：")
print(fit_A4.params)
print(f"A1/A2参照拟合值最大差：{abs(fit_A1.fittedvalues-fit_A2.fittedvalues).max():.12g}；残差最大差：{abs(fit_A1.resid-fit_A2.resid).max():.12g}")
print(f"A1/A4参照拟合值最大差：{abs(fit_A1.fittedvalues-fit_A4.fittedvalues).max():.12g}；残差最大差：{abs(fit_A1.resid-fit_A4.resid).max():.12g}")

# %% 5. 只含截距与四组模型：SSE、SSB、F与P
fit_null = smf.ols("modulus ~ 1", data=d).fit()
# C(group)把group按类别展开，自动表示四个组均数。
fit_group = smf.ols("modulus ~ C(group)", data=d).fit()
sse_null = fit_null.ssr # ssr是残差平方和SSE。
sse_group = fit_group.ssr
df_model = fit_group.df_model
df_error = fit_group.df_resid
ssb = sse_null - sse_group
mse = fit_group.mse_resid # 误差均方，单位MPa²。
F_value = (ssb / df_model) / mse
P_value = stats.f.sf(F_value, df_model, df_error) # sf直接取F右尾。
print(f"SST（共同均数模型SSE）={sse_null:.10f}；四组模型SSE={sse_group:.10f}；SSB={ssb:.10f}（单位均为MPa²）")
print(f"df=({df_model:.0f},{df_error:.0f})；MSE={mse:.10f}；F={F_value:.10f}；P={P_value:.12g}")
print(f"原生fit_group交叉核对：F={fit_group.fvalue:.10f}；P={fit_group.f_pvalue:.12g}")
print("整体F按alpha=0.05" + ("拒绝四组均数全相等。" if P_value < 0.05 else "尚不足以拒绝四组均数全相等。"))

# %% 6. 指定A3−A2：SE、t、P与未调整95%CI
diff_32 = group_means["A3"] - group_means["A2"]
n_A2 = group_sizes["A2"]
n_A3 = group_sizes["A3"]
se_32 = (mse * (1 / n_A2 + 1 / n_A3)) ** 0.5
t_32 = diff_32 / se_32
p_32 = 2 * stats.t.sf(abs(t_32), df_error) # t右尾乘2，得到双侧P。
# 双侧alpha=0.05，两尾各0.025；ppf输入累计概率0.975，返回正侧界值。
t_cut = stats.t.ppf(0.975, df_error) # 双侧0.05区间的正侧分位点。
ci_32 = diff_32 + np.array([-1, 1]) * t_cut * se_32
print(f"A3−A2={diff_32:.10f} MPa；SE={se_32:.10f} MPa；t({df_error:.0f})={t_32:.10f}；双侧P={p_32:.12g}")
print(f"未调整95% CI=({ci_32[0]:.10f}, {ci_32[1]:.10f}) MPa")
print("A3−A2按alpha=0.05" + ("有统计学证据不为0。" if p_32 < 0.05 else "尚无充分证据不为0。"))
