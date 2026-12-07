# %% 统计课堂54：分类变量进入线性回归（UTF-8）
# 学习目标：0/1编码、截距/均数差、拟合值/残差、换参照及整体F与单项t。
# 数据：项目根目录data.csv，三组12人的装配用时（秒），为本篇讲解构造。
# 依赖：NumPy、pandas、SciPy、statsmodels；在当前解释器安装requirements.txt。
# 运行：Spyder先将项目根目录设为工作目录，从第1节按顺序运行；也可F5。
# 输出：UTF-8控制台数表与解释，不自动保存文件或作图；入口详见README。
# Spyder可从第1个单元逐节运行；整文件只在控制台打印，不保存文件、不作图。

# %% 1. 读取数据：字段、组均数与样本量
# __file__存在时支持从任意目录整文件运行；Spyder按节运行时先设工作目录。
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

project_dir = Path(__file__).resolve().parent.parent if "__file__" in globals() else Path.cwd()
d = pd.read_csv(project_dir / "data.csv")
print(d.to_string(index=False))
print("字段：id=受试者编号；group=手柄型号；seconds=用时（秒）。")
if d[["id", "group", "seconds"]].isna().any().any():
    raise ValueError("id、group、seconds不能缺失。")
if not set(["A", "B", "C"]).issubset(set(d["group"])):
    raise ValueError("需要A、B、C三组。")
group_order = ["A", "B", "C"]
# groupby按组汇总；size统计人数，mean求均数，reindex固定A/B/C展示顺序。
group_sizes = d.groupby("group", sort=False).size().reindex(group_order)
group_means = d.groupby("group", sort=False)["seconds"].mean().reindex(group_order)
print("各组样本量与均数（均数由当前CSV计算）：")
print(pd.DataFrame({"n": group_sizes, "mean_seconds": group_means}))

# %% 2. 把三组写成两列0/1指示变量
# 比较结果True/False转成整数，逐行展示编码如何对应三组。
d["I_B"] = (d["group"] == "B").astype(int)
d["I_C"] = (d["group"] == "C").astype(int)
print("A为参照：I_B=是否B，I_C=是否C；A=(0,0)、B=(1,0)、C=(0,1)。")
# 双层方括号按列名选出这四列，原表其他列仍保留。
print(d[["id", "group", "I_B", "I_C"]].to_string(index=False))

# %% 3. A为参照：ols的截距和两个系数，以及逐人拟合值
# params是系数，fittedvalues/resid是预测和残差。
fit_A = smf.ols("seconds ~ I_B + I_C", data=d).fit()
print(fit_A.params)
print(pd.DataFrame({"id": d["id"], "observed": d["seconds"], "fitted": fit_A.fittedvalues, "residual": fit_A.resid}).to_string(index=False))
print("这些系数的单位均为秒；拟合值是所属组的平均预测。")
# 取出A组观测；每个观测等权，平方残差再求和就是该共同拟合值的SSE。
a_seconds = d.loc[d["group"] == "A", "seconds"]
a_mean = a_seconds.mean()
a_fit_mean = a_mean
a_fit_plus1 = a_mean + 1
sse_at_mean = ((a_seconds - a_fit_mean) ** 2).sum()
sse_at_plus1 = ((a_seconds - a_fit_plus1) ** 2).sum()
print(pd.DataFrame({"common_fitted": [a_fit_mean, a_fit_plus1],
                    "residual_sse": [sse_at_mean, sse_at_plus1]}).to_string(index=False))
print(f"A组均数处SSE最小；拟合值偏离均数1秒时，SSE增加A组人数×1²={sse_at_plus1-sse_at_mean:.10f}。")

# %% 4. 换参照组：B及C为参照，核对预测和残差
# C参照的系数由当前数据计算，不把本例的−5、+1写成固定输出。
d["I_A"] = (d["group"] == "A").astype(int)
fit_B = smf.ols("seconds ~ I_A + I_C", data=d).fit()
fit_C = smf.ols("seconds ~ I_A + I_B", data=d).fit()
print("B参照系数（截距、A−B、C−B）：")
print(fit_B.params)
print("C参照系数（截距、A−C、B−C）：")
print(fit_C.params)
print(f"A/B参照拟合值最大差：{abs(fit_A.fittedvalues-fit_B.fittedvalues).max():.12g}；残差最大差：{abs(fit_A.resid-fit_B.resid).max():.12g}")
print("换参照只改变系数的比较对象，不改变每个人的预测和残差。")

# C参照也逐人核对；极小的差（如1e-14）来自计算舍入。
print(f"A/C参照拟合值最大差：{abs(fit_A.fittedvalues-fit_C.fittedvalues).max():.12g}；残差最大差：{abs(fit_A.resid-fit_C.resid).max():.12g}")

# %% 5. 只含截距与三组模型：SSE、SSB、F与P
# null模型给所有人一个共同均数；C(group)为三组各估计一个均数。
fit_null = smf.ols("seconds ~ 1", data=d).fit()
fit_group = smf.ols("seconds ~ C(group)", data=d).fit()
sse_null = fit_null.ssr  # ssr是残差平方和SSE。
sse_group = fit_group.ssr
df_model = fit_group.df_model
df_error = fit_group.df_resid
ssb = sse_null - sse_group
mse = fit_group.mse_resid
F_value = (ssb / df_model) / mse
P_value = stats.f.sf(F_value, df_model, df_error)  # sf直接取F分布右尾。
print(f"共同均数模型SSE={sse_null:.10f}；三组模型SSE={sse_group:.10f}；SSB={ssb:.10f}")
print(f"df=({df_model:.0f},{df_error:.0f})；MSE={mse:.10f}；F={F_value:.10f}；P={P_value:.10g}")
print(f"原生fit_group交叉核对：F={fit_group.fvalue:.10f}；P={fit_group.f_pvalue:.10g}")
print("整体F按alpha=0.05" + ("拒绝三组均数全相等。" if P_value < 0.05 else "尚不足以拒绝三组均数全相等。"))

# %% 6. 指定C−B：均数差、SE、t、P与未调整95%CI
# ppf(0.975,df)是双侧alpha=0.05的正侧界值；区间未作多重比较调整。
diff_CB = group_means["C"] - group_means["B"]
n_B = group_sizes["B"]
n_C = group_sizes["C"]
se_CB = (mse * (1 / n_B + 1 / n_C)) ** 0.5
t_CB = diff_CB / se_CB
p_CB = 2 * stats.t.sf(abs(t_CB), df_error)  # sf取右尾，再乘2得到双侧P。
t_cut = stats.t.ppf(0.975, df_error)  # 双侧0.05区间的正侧界值。
ci_CB = diff_CB + np.array([-1, 1]) * t_cut * se_CB
print(f"C−B={diff_CB:.10f}；SE={se_CB:.10f}；t({df_error:.0f})={t_CB:.10f}；双侧P={p_CB:.10g}")
print(f"未调整95% CI=({ci_CB[0]:.10f}, {ci_CB[1]:.10f})")
print("C−B按alpha=0.05" + ("有统计学证据不为0。" if p_CB < 0.05 else "尚无充分证据不为0。"))
