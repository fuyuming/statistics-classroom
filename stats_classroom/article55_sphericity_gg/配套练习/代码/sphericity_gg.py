"""统计课堂55：球形性与 Greenhouse–Geisser 校正。
来源：颜艳、王彤《医学统计学》第5版例8-9；原题采用Friedman检验，
本练习借用同一张8人×4声音条件表演示重复测量方差分析、球形性与GG。
在Spyder把当前工作目录设为“配套练习”，按 # %% 从第1节依次运行；仅打印结果。
"""

# %% 1. 读取原始数据：先看每一行的受试者和四个声音条件
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.anova import AnovaRM

def find_root():
    """兼容Spyder没有__file__：从当前目录向上寻找数据文件。"""
    for p in (Path.cwd(), *Path.cwd().parents):
        if (p / "数据" / "四种声音条件反应率.csv").exists():
            return p
    raise FileNotFoundError("请把当前工作目录设为配套练习或其子目录")

ROOT = find_root()
DATA = ROOT / "数据" / "四种声音条件反应率.csv"
CONDS = ["A", "B", "C", "D"]
dat = pd.read_csv(DATA)
print("原始数据（每行=1名受试者；反应率单位：%）：")
print(dat.to_string(index=False))
if list(dat.columns) != ["subject", *CONDS] or dat.isna().any().any():
    raise ValueError("数据必须包含subject、A、B、C、D且不能缺失")
y = dat[CONDS].to_numpy(float)
n = y.shape[0]
k = y.shape[1]
d = k - 1
alpha = 0.05
tol = 1e-10
print(f"字段：{list(dat.columns)}；n={n}人，k={k}条件，普通效应df=({d},{d*(n-1)})")

# %% 2. 条件均数、个人均数、平方和与原生重复测量函数
# axis=0沿受试者行求平均，得到四个条件均数；axis=1得到每个人的均数。
condition_mean = y.mean(axis=0)
subject_mean = y.mean(axis=1)
grand_mean = y.mean()
print("条件均数：", dict(zip(CONDS, condition_mean)))
print("前3名个人均数：", subject_mean[:3])
ss_total = np.sum((y - grand_mean) ** 2)
ss_condition = n * np.sum((condition_mean - grand_mean) ** 2)
ss_subject = k * np.sum((subject_mean - grand_mean) ** 2)
ss_error = ss_total - ss_condition - ss_subject
df_condition = d
df_error = d * (n - 1)
F = (ss_condition / df_condition) / (ss_error / df_error)
# sf是右尾概率，输入观察F及两个自由度；这里先用未校正自由度。
P = stats.f.sf(F, df_condition, df_error)
ss_table = pd.DataFrame({
    "source": ["声音条件", "受试者", "剩余误差"],
    "SS": [ss_condition, ss_subject, ss_error],
    "df": [df_condition, n - 1, df_error],
    "MS": [ss_condition / df_condition, ss_subject / (n - 1), ss_error / df_error],
})
print("正文表2的SS、df、MS：\n", ss_table.to_string(index=False))
# repeat每个编号连续出现k次；tile为每个人重复A/B/C/D；ravel按人展开四个数。
long = pd.DataFrame({
    "subject": np.repeat(dat["subject"].to_numpy(), k),
    "condition": np.tile(CONDS, n),
    "response": y.ravel(),
})
# AnovaRM的within指定人内条件，subject指定编号；本函数只核对未校正F/P。
native = AnovaRM(long, "response", "subject", within=["condition"]).fit()
# loc按名称取condition这一行；F Value和Pr > F是原生F和右尾P字段。
native_row = native.anova_table.loc["condition"]
print(f"SS_total={ss_total:.10f}; SS_condition={ss_condition:.10f}; SS_subject={ss_subject:.10f}; SS_error={ss_error:.10f}")
print(f"手算F={F:.10f}; P={P:.10g}; AnovaRM F={native_row['F Value']:.10f}; P={native_row['Pr > F']:.10g}")
assert np.isclose(F, native_row["F Value"], rtol=0, atol=tol)
assert np.isclose(P, native_row["Pr > F"], rtol=0, atol=tol)

# %% 3. 六对同人差值与协方差：球形性比较的是差值方差
print("各条件样本方差：", dict(zip(CONDS, y.var(axis=0, ddof=1))))
print("六对同人差值样本方差：")
# Python索引从0开始；只取j>i，恰好得到六种不同的条件对。
for i in range(k):
    for j in range(i + 1, k):
        diff = y[:, j] - y[:, i]
        print(f"  {CONDS[j]}-{CONDS[i]}: var={diff.var(ddof=1):.10f}")
# cov返回A/B的2×2协方差表；[0,1]取A与B的交叉格，ddof=1用n-1分母。
cov_AB = np.cov(y[:, 0], y[:, 1], ddof=1)[0, 1]
print(f"cov(A,B)={cov_AB:.10f}")

# %% 4. 去个人均值，得到V=cov(z)，再算GG epsilon
# [:, None]把n个个人均数排成n×1的列，再向四列广播作减法。
z = y - subject_mean[:, None]
# rowvar=False指定每列为一个条件；ddof=1按n-1计算样本协方差。
V = np.cov(z, rowvar=False, ddof=1)
trace_V = np.trace(V)
sum_V2 = np.sum(V ** 2)
epsilon_GG = trace_V ** 2 / (d * sum_V2)
df1_GG = epsilon_GG * df_condition
df2_GG = epsilon_GG * df_error
P_GG = stats.f.sf(F, df1_GG, df2_GG)
print("z前3行：\n", pd.DataFrame(z[:3], columns=CONDS).to_string(index=False))
print("V=cov(z)：\n", pd.DataFrame(V, index=CONDS, columns=CONDS).round(10).to_string())
print(f"trace(V)={trace_V:.12f}; sum(V^2)={sum_V2:.12f}")
print(f"epsilon_GG={epsilon_GG:.10f}; GG df=({df1_GG:.10f},{df2_GG:.10f}); P_GG={P_GG:.10g}")

# %% 5. 两个df同乘epsilon；Mauchly一阶/二阶口径与原生结果
# eigvalsh用于对称矩阵；近零阈值仅作数值过滤，与alpha无关。
eigenvalues = np.linalg.eigvalsh(V)
positive = eigenvalues[eigenvalues > 1e-10]
W = np.prod(positive) / positive.mean() ** d
rho = 1 - (2 * d ** 2 + d + 2) / (6 * d * (n - 1))
chi = -(n - 1) * rho * np.log(W)
df_mauchly = d * (d + 1) / 2 - 1
P_mauchly_1 = stats.chi2.sf(chi, df_mauchly)
w2 = ((d + 2) * (d - 1) * (d - 2) * (2 * d ** 3 + 6 * d ** 2 + 3 * k + 2) /
      (288 * ((n - 1) * d * rho) ** 2))
P_mauchly_2 = P_mauchly_1 + w2 * (stats.chi2.sf(chi, df_mauchly + 4) - P_mauchly_1)
print(f"Mauchly W={W:.10f}; chi²={chi:.10f}; df={df_mauchly:.0f}")
print(f"一阶近似P（MATLAB口径）={P_mauchly_1:.10g}; 二阶近似P（R口径）={P_mauchly_2:.10g}")
print("两种P是同一检验的不同近似，不应强行要求数值相同。")

# %% 6. 方向方差：特征值与有效自由度nu，用于正文矩匹配
direction_variance = positive
# nu等于(k-1)*epsilon，核对正文的矩匹配分子自由度。
nu = direction_variance.sum() ** 2 / np.sum(direction_variance ** 2)
print("三个正特征值（方向方差）：", direction_variance)
print(f"nu=(sum(lambda))^2/sum(lambda^2)={nu:.10f}；与3*epsilon_GG={3*epsilon_GG:.10f}一致={abs(nu-d*epsilon_GG)<tol}")

# %% 7. 教学变式：只反转D列，均值/方差不变但配对结构改变
reverse = y.copy()
# 列索引3是D，步长-1将这一列倒序；其他三列不变。
reverse[:, 3] = reverse[::-1, 3]

# 比较同一条件对在反转前后的样本方差；两次都在受试者内作差。
print("六对差值方差（原表 -> 反转D）：")
for i in range(k):
    for j in range(i + 1, k):
        before_diff = y[:, j] - y[:, i]
        after_diff = reverse[:, j] - reverse[:, i]
        print(f"  {CONDS[j]}-{CONDS[i]}: {before_diff.var(ddof=1):.10f} -> {after_diff.var(ddof=1):.10f}")

reverse_subject_mean = reverse.mean(axis=1)
reverse_ss_condition = n * np.sum((reverse.mean(axis=0) - reverse.mean()) ** 2)
reverse_ss_subject = k * np.sum((reverse_subject_mean - reverse.mean()) ** 2)
reverse_ss_error = np.sum((reverse - reverse.mean()) ** 2) - reverse_ss_condition - reverse_ss_subject
reverse_F = (reverse_ss_condition / d) / (reverse_ss_error / df_error)
reverse_z = reverse - reverse_subject_mean[:, None]
reverse_V = np.cov(reverse_z, rowvar=False, ddof=1)
reverse_epsilon = np.trace(reverse_V) ** 2 / (d * np.sum(reverse_V ** 2))
reverse_P_GG = stats.f.sf(reverse_F, reverse_epsilon * d, reverse_epsilon * df_error)
print("原表与反转D列的均数/样本方差一致：", np.allclose(y.mean(0), reverse.mean(0)) and np.allclose(y.var(0, ddof=1), reverse.var(0, ddof=1)))
print(f"reverse_D：F={reverse_F:.10f}; epsilon_GG={reverse_epsilon:.10f}; GG df=({reverse_epsilon*d:.10f},{reverse_epsilon*df_error:.10f}); P_GG={reverse_P_GG:.10g}")
print(f"alpha={alpha}时原表拒绝均值相等={P_GG < alpha}；reverse_D拒绝均值相等={reverse_P_GG < alpha}")

if P_GG < alpha:
    print("原表GG整体检验：在指定alpha下拒绝四个总体均数相等的原假设。")
else:
    print("原表GG整体检验：在指定alpha下尚无充分证据拒绝四个总体均数相等。")
print("整体检验考察四个均数是否全相同；具体条件对需要另作配对比较。")
