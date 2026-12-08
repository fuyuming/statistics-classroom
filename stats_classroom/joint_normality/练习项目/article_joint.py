"""联合正态分布练习（UTF-8）。设当前工作目录为本项目，依次运行三节。
模拟来自固定随机种子，课堂数据来自第13课教材例题。依赖见 requirements.txt。
第2节在IDE里显示图。计算结果打印到控制台。
"""
# %% 1. 读共享的2,000行模拟输入
from pathlib import Path

from matplotlib import pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import shapiro

from joint_shapiro_wilk import joint_shapiro_wilk
from plot_article import (
    plot_normal_combinations,
    plot_pairs,
    plot_sum_distribution,
    random_sign_sum_probabilities,
)

# 整文件运行用脚本所在目录。Spyder分节运行可用当前工作目录。
try:
    project_dir = Path(__file__).resolve().parent
except NameError:
    project_dir = Path.cwd()
data_dir = project_dir / "数据"

model = pd.read_csv(data_dir / "model.csv")
print(model.head(3).to_string(index=False))
# x、z来自相互独立的标准正态，sign是独立硬币给出的±1。
x = model["x"].to_numpy()
z = model["z"].to_numpy()
sign = model["sign"].to_numpy()

# %% 2. 比较配对、线性组合与两数之和
rho = 0.8
if not -1 < rho < 1:
    raise ValueError("rho须在−1与1之间。")
# 0.8² + 0.6² = 1。改rho时，Z的权重自动调整。
v = rho * x + np.sqrt(1 - rho**2) * z
y = sign * x
pairs = (
    ("独立 X、Z", z, 0, 0),
    ("相关 X、V", v, rho, 0),
    ("翻号 X、Y", y, 0, 0.5),
)
print(f"\n表1：n={len(x)}，rho={rho:.2f}。")
for name, ordinate, theory_r, theory_zero in pairs:
    # corrcoef 返回相关矩阵，[0, 1]取X与所选纵坐标之间的Pearson r。
    sample_r = np.corrcoef(x, ordinate)[0, 1]
    # 布尔和数出恰好为0的行，布尔均值给出其比例。
    is_zero = x + ordinate == 0
    print(f"{name} | 理论r={theory_r:.4f} | 样本r={sample_r:.12f} | "
          f"和为0：{is_zero.sum()}行，占{is_zero.mean():.3f} | 理论概率={theory_zero:.1f}")

print("r 描述线性关系。和为0的行数可与翻号模型的理论概率0.5比较。")

# 图2：同一行的两个数按固定权重合成一个数。
weight_choices = (("X", 1, 0), ("Z", 0, 1), ("X+Z", 1, 1))
for name, weight_a, weight_b in weight_choices:
    values = weight_a * x + weight_b * z
    # 独立标准正态的理论方差是权重平方和。ddof=1 给出样本方差。
    theory_variance = weight_a**2 + weight_b**2
    sample_variance = np.var(values, ddof=1)
    print(f"图2 | {name} | a={weight_a} b={weight_b} | 样本均值={values.mean():.6f} | "
          f"样本方差={sample_variance:.6f} | 理论方差={theory_variance:.1f}")

# 图3：公平硬币的一支让和为0，另一支是2X，标准差为2。
# 绘图模块用标准差2的正态累计概率计算连续部分每个区间的概率。
_, sum_probabilities, zero_probability = random_sign_sum_probabilities()
simulated_zeros = np.count_nonzero(x + y == 0)
visible_continuous = sum_probabilities.sum()
tail_continuous = 1 - zero_probability - visible_continuous
print(f"图3 | 理论零点概率={zero_probability:.3f} | "
      f"模拟零点={simulated_zeros}/{len(x)}={simulated_zeros/len(x):.3f} | "
      f"[-8,8]内连续概率={visible_continuous:.8f} | 区间外连续概率={tail_continuous:.8f}")
# X、V 的协方差为 rho，式（4）的和方差包含两倍协方差。
print(f"式（4） | 理论 Var(X+Z)={2.0:.3f} | 理论 Var(X+V)={2+2*rho:.3f}")

# 自动调用同目录绘图文件。图留在IDE图窗，默认不写PNG。
pairing_figure, covariance_figure = plot_pairs(x, z, sign, rho=rho)
# 三个固定线性组合都取自同一套独立的 X、Z 输入。
combinations_figure = plot_normal_combinations(x, z)
# 和的分布图使用模型的理论概率。图中0点的50%对应控制台打印的0.5。
sum_distribution_figure = plot_sum_distribution()
figures = (pairing_figure, combinations_figure, sum_distribution_figure, covariance_figure)
if plt.get_backend().lower() != "agg":
    plt.show()

# %% 3. 每人形成三个差值，再读逐列和联合正态诊断
for file_name in ("hba1c.csv", "sound.csv"):
    readings = pd.read_csv(data_dir / file_name)
    print(f"\n课堂数据：{file_name}，字段及前三行原始读数。")
    print(readings.head(3).to_string(index=False))
    time_names = readings.columns[1:]
    # 跳过编号列，保留四次读数。[:, [0]]保留第一列为二维列，
    # 让后三列各减去同一行的第一个条件。
    times = readings.loc[:, time_names].to_numpy()
    differences = times[:, 1:] - times[:, [0]]
    contrast_names = [f"{name}-{time_names[0]}" for name in time_names[1:]]
    print(pd.DataFrame(differences, columns=contrast_names).round(2).to_string(index=False))
    # axis=0逐列，ddof=1使用n-1作分母。
    print("前三种配对差的样本方差（百分点²）：", np.var(differences, axis=0, ddof=1))
    first_pair_r = np.corrcoef(differences[:, 0], differences[:, 1])[0, 1]
    print(f"前两列差值的样本相关 r={first_pair_r:.8f}")
    print("表4逐列部分：")
    for j, contrast in enumerate(contrast_names):
        # SciPy的shapiro接收单列，返回W统计量与P值。
        w, p = shapiro(differences[:, j])
        print(f"{contrast} | W={w:.10f} | P={p:.10f}")

    # 输入三列逐人差值，沿数据选择的一个方向投成一列，再用 SciPy 做检验。
    joint = joint_shapiro_wilk(differences)
    print(f"表4三列联合 | W={joint.statistic:.10f} | P={joint.pvalue:.10f}")
    if joint.pvalue < 0.05:
        print("按0.05，联合诊断给出偏离的证据。")
    else:
        print("按0.05，未检出显著偏离。小样本还要结合差值图和测量背景判断。")
