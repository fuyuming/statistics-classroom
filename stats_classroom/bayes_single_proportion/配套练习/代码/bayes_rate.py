# %% 1. 输入与项目定位
from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib import font_manager

if "__file__" in globals():
    PROJECT = Path(__file__).resolve().parents[1]
else:
    PROJECT = Path.cwd()
    if not (PROJECT / "数据" / "共享教学数据.csv").exists():
        PROJECT = PROJECT.parent
data = pd.read_csv(PROJECT / "数据" / "共享教学数据.csv").iloc[0]
# 人数必须为整数，先核查原值，避免把小数悄悄截成整数。
for field in ["n", "x", "future_n"]:
    if not float(data[field]).is_integer():
        raise ValueError(f"{field}必须是整数")
n = int(data["n"])
x = int(data["x"])
a0 = float(data["prior_a"])
b0 = float(data["prior_b"])
target = float(data["target"])
future_n = int(data["future_n"])
if (
    n <= 0
    or x < 0
    or x > n
    or a0 <= 0
    or b0 <= 0
    or future_n < 0
    or not 0 <= target <= 1
):
    raise ValueError("请检查n、x、先验形状、future_n和target的范围")
out = PROJECT / "运行结果" / "Python"
out.mkdir(parents=True, exist_ok=True)
figout = PROJECT / "文章配图"
figout.mkdir(parents=True, exist_ok=True)
print("输入字段:", data.to_dict())

# %% 2. 贝叶斯公式：先验乘似然，再统一归一化
coin = pd.read_csv(PROJECT / "数据" / "硬币更新.csv")
if abs(float(coin["prior"].sum()) - 1) > 1e-10:
    raise ValueError("当前互斥且完整的候选解释，其先验概率之和应为1")
# 相同的观察结果，在不同候选正面概率下得到不同的似然。
coin["likelihood"] = stats.binom.pmf(
    coin["heads"], coin["tosses"], coin["p_heads"]
)
coin["weight"] = coin["prior"] * coin["likelihood"]
coin_evidence = float(coin["weight"].sum())
coin["posterior"] = coin["weight"] / coin_evidence
coin.to_csv(out / "coin_update.csv", index=False)
print("硬币更新的数据概率P(D)=", coin_evidence)
print(coin.to_string(index=False))

# %% 3. 先看Beta分布的密度与面积，再更新后验
# pdf给横轴一点的密度高度；cdf之差给一段区间的概率。
beta22_density_half = stats.beta.pdf(0.5, 2, 2)
beta22_middle = stats.beta.cdf(0.6, 2, 2) - stats.beta.cdf(0.4, 2, 2)
beta22_variance = 2 * 2 / ((2 + 2) ** 2 * (2 + 2 + 1))
print(
    "Beta(2,2)：p=.5密度",
    beta22_density_half,
    "；p在.4至.6内概率",
    beta22_middle,
    "；方差",
    beta22_variance,
)

# %% 3b. Gamma/Beta函数与 d/p/q/r：逐项计算并导出核对表
# special.gamma、special.beta给函数值；B(2,2)用Gamma函数比值核对。
from scipy import special

gamma2 = special.gamma(2)
gamma4 = special.gamma(4)
beta22 = special.beta(2, 2)
beta22_gamma_ratio = special.gamma(2) * special.gamma(2) / special.gamma(4)
gamma_density_x1 = stats.gamma.pdf(1, a=2, scale=1 / 1)
beta_density_half = stats.beta.pdf(0.5, a=2, b=2)
beta_cdf_04 = stats.beta.cdf(0.4, a=2, b=2)
beta_cdf_06 = stats.beta.cdf(0.6, a=2, b=2)
beta_interval_04_06 = beta_cdf_06 - beta_cdf_04
beta_q975 = stats.beta.ppf(0.975, a=2, b=2)
beta_cdf_q975 = stats.beta.cdf(beta_q975, a=2, b=2)
distribution_functions = pd.DataFrame(
    {
        "metric": [
            "Gamma_2",
            "Gamma_4",
            "Beta_2_2",
            "Beta_2_2_gamma_ratio",
            "Gamma_density_shape2_rate1_x1",
            "Beta_density_2_2_x0.5",
            "Beta_cdf_2_2_x0.4",
            "Beta_cdf_2_2_x0.6",
            "Beta_interval_2_2_0.4_0.6",
            "Beta_q_2_2_0.975",
            "Beta_cdf_at_q_2_2_0.975",
        ],
        "value": [
            gamma2,
            gamma4,
            beta22,
            beta22_gamma_ratio,
            gamma_density_x1,
            beta_density_half,
            beta_cdf_04,
            beta_cdf_06,
            beta_interval_04_06,
            beta_q975,
            beta_cdf_q975,
        ],
    }
)
distribution_functions.to_csv(out / "distribution_functions.csv", index=False)
rng = np.random.default_rng(20261201)
beta_random5 = pd.DataFrame({"draw": np.arange(1, 6), "value": rng.beta(2, 2, size=5)})
beta_random5.to_csv(out / "beta_random5.csv", index=False)
print("Gamma/Beta函数、密度、累计概率与分位点：")
print(distribution_functions.to_string(index=False))
print("从Beta(2,2)生成的5个值：")
print(beta_random5.to_string(index=False))

# %% 3c. 用观察计数更新主分析的后验
# 后验的两个形状参数分别加上当前的成功和失败计数。
a = a0 + x
b = b0 + n - x
posterior_mean = a / (a + b)
# 内部众数公式要求a、b均大于1；边界情形单独处理。
posterior_mode = np.nan
if a > 1 and b > 1:
    posterior_mode = (a - 1) / (a + b - 2)
elif a <= 1 and b > 1:
    posterior_mode = 0.0
elif a > 1 and b <= 1:
    posterior_mode = 1.0
posterior_sd = math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1)))
# ppf把左侧累计概率转换成参数p的分位点。
credible_low, credible_high = stats.beta.ppf([0.025, 0.975], a, b)
# sf直接算右尾概率P(p>target)，不把密度高度当概率。
prob_target = stats.beta.sf(target, a, b)
prob_half = stats.beta.sf(0.5, a, b)
baseline_label = f"Beta({a0:g},{b0:g})"
rows = [
    (baseline_label, "posterior_a", a),
    (baseline_label, "posterior_b", b),
    (baseline_label, "posterior_mean", posterior_mean),
    (baseline_label, "posterior_mode", posterior_mode),
    (baseline_label, "posterior_sd", posterior_sd),
    (baseline_label, "credible_025", credible_low),
    (baseline_label, "credible_975", credible_high),
    (baseline_label, "P_p_gt_target", prob_target),
    (baseline_label, "P_p_gt_0.5", prob_half),
]
print("baseline后验形状:", a, b)

# %% 4. 先验敏感性：Beta(8,12)仅作课堂对照
sensitivity_a0 = 8.0
sensitivity_b0 = 12.0
sa = sensitivity_a0 + x
sb = sensitivity_b0 + n - x
sensitivity_low, sensitivity_high = stats.beta.ppf([0.025, 0.975], sa, sb)
sensitivity_label = f"Beta({sensitivity_a0:g},{sensitivity_b0:g})"
sensitivity_rows = [
    (sensitivity_label, "posterior_a", sa),
    (sensitivity_label, "posterior_b", sb),
    (sensitivity_label, "posterior_mean", sa / (sa + sb)),
    (sensitivity_label, "posterior_mode", (sa - 1) / (sa + sb - 2)),
    (
        sensitivity_label,
        "posterior_sd",
        math.sqrt(sa * sb / ((sa + sb) ** 2 * (sa + sb + 1))),
    ),
    (sensitivity_label, "credible_025", sensitivity_low),
    (sensitivity_label, "credible_975", sensitivity_high),
    (sensitivity_label, "P_p_gt_target", stats.beta.sf(target, sa, sb)),
    (sensitivity_label, "P_p_gt_0.5", stats.beta.sf(0.5, sa, sb)),
]

# %% 5. Wald区间与似然比
phat = x / n
wald_half = stats.norm.ppf(0.975) * math.sqrt(phat * (1 - phat) / n)
# 本段只回顾课堂的Wald估计；不改变贝叶斯后验。
rows += [
    ("Wald", "estimate", phat),
    ("Wald", "ci_025", phat - wald_half),
    ("Wald", "ci_975", phat + wald_half),
]
log_likelihood_ratio = x * math.log(0.4 / 0.6) + (n - x) * math.log(0.6 / 0.4)
likelihood_ratio = math.exp(log_likelihood_ratio)
rows += [("Likelihood", "L_0.4_over_L_0.6", likelihood_ratio)]

# %% 6. 未来人数：Beta-binomial完整PMF与精确CDF分位点
k = np.arange(future_n + 1)
pmf = stats.betabinom.pmf(k, future_n, a, b)
cdf = np.cumsum(pmf)
lower_index = int(np.flatnonzero(cdf >= 0.025)[0])
upper_index = int(np.flatnonzero(cdf >= 0.975)[0])
predictive_mean = float(np.sum(k * pmf))
predictive_tail = float(np.sum(pmf[k >= 10]))
plugin_pmf = stats.binom.pmf(k, future_n, phat)
plugin_cdf = np.cumsum(plugin_pmf)
plugin_low = int(np.flatnonzero(plugin_cdf >= 0.025)[0])
plugin_high = int(np.flatnonzero(plugin_cdf >= 0.975)[0])
rows += [(baseline_label, "predictive_sum", float(pmf.sum()))]
rows += [
    ("Beta_illustration", "density_at_half_2_2", beta22_density_half),
    ("Beta_illustration", "P_0.4_to_0.6_2_2", beta22_middle),
    ("Beta_illustration", "variance_2_2", beta22_variance),
]
if abs(float(pmf.sum()) - 1) > 1e-8:
    raise ArithmeticError("完整预测概率的和应为1，请检查数值计算")
summary = pd.DataFrame(
    rows
    + sensitivity_rows
    + [
        (baseline_label, "predictive_mean", predictive_mean),
        (baseline_label, "predictive_q025", lower_index),
        (baseline_label, "predictive_q975", upper_index),
        (
            baseline_label,
            "predictive_interval_mass",
            pmf[(k >= lower_index) & (k <= upper_index)].sum(),
        ),
        (baseline_label, "P_Y_ge_10", predictive_tail),
        ("Plugin_Binomial", "q025", plugin_low),
        ("Plugin_Binomial", "q975", plugin_high),
    ],
    columns=["scenario", "metric", "value"],
)
predictive = pd.DataFrame({"k": k, "probability": pmf, "scenario": baseline_label})
summary.to_csv(out / "summary.csv", index=False)
predictive.to_csv(out / "predictive.csv", index=False)
print(summary.to_string(index=False))
print(
    "预测概率和",
    pmf.sum(),
    "区间",
    lower_index,
    upper_index,
    "区间质量",
    pmf[(k >= lower_index) & (k <= upper_index)].sum(),
)

# %% 7. 绘图：曲线参数与正文相同，中文标签适合手机阅读
# 注册macOS系统中文字库；其他系统从已安装的中文字体中选择。
# 这样同一代码在新会话和不同Matplotlib字体缓存下也能显示中文。
for font_file in [
    Path("/System/Library/Fonts/STHeiti Light.ttc"),
    Path("/System/Library/Fonts/PingFang.ttc"),
]:
    if font_file.exists():
        font_manager.fontManager.addfont(str(font_file))
available_fonts = {item.name for item in font_manager.fontManager.ttflist}
chinese_font = None
for candidate in [
    "Heiti SC",
    "STHeiti",
    "PingFang SC",
    "Microsoft YaHei",
    "Noto Sans CJK SC",
    "Noto Sans SC",
    "SimHei",
    "Arial Unicode MS",
]:
    if candidate in available_fonts:
        chinese_font = candidate
        break
if chinese_font is None:
    raise RuntimeError("请安装中文字体（如Noto Sans CJK SC）后重新运行绘图节")
plt.rcParams.update(
    {
        "font.family": [chinese_font, "DejaVu Sans"],
        "axes.unicode_minus": False,
        "axes.labelsize": 12,
        "xtick.labelsize": 11,
        "ytick.labelsize": 11,
        "legend.fontsize": 10.5,
        "axes.titlesize": 13,
    }
)
p_grid = np.linspace(0.001, 0.999, 1200)

# 图1先认识分布：比较密度/面积、集中程度和中心位置。
fig, axes = plt.subplots(3, 1, figsize=(4.3, 8.0))
beta22_density = stats.beta.pdf(p_grid, 2, 2)
axes[0].plot(p_grid, stats.beta.pdf(p_grid, 1, 1), label="Beta(1,1)", color="#7a8595")
axes[0].plot(p_grid, beta22_density, label="Beta(2,2)", color="#1688d8")
axes[0].fill_between(
    p_grid, beta22_density, where=(p_grid >= 0.4) & (p_grid <= 0.6), color="#bbdcf4"
)
axes[0].set_title("密度高度与区间面积")
axes[0].set_ylim(0, 2)
axes[0].legend(frameon=False, loc="upper right")
axes[1].plot(p_grid, beta22_density, label="Beta(2,2)", color="#1688d8")
axes[1].plot(
    p_grid, stats.beta.pdf(p_grid, 10, 10), label="Beta(10,10)", color="#f28e2b"
)
axes[1].set_title("均值同为0.5，集中程度不同")
axes[1].legend(frameon=False)
axes[2].plot(p_grid, stats.beta.pdf(p_grid, 8, 12), label="Beta(8,12)", color="#1688d8")
axes[2].plot(p_grid, stats.beta.pdf(p_grid, 12, 8), label="Beta(12,8)", color="#f28e2b")
axes[2].set_title("a+b同为20，均值分别为0.4与0.6")
axes[2].legend(frameon=False)
for ax in axes:
    ax.set_xlim(0, 1)
    ax.set_xlabel("概率参数 p")
    ax.set_ylabel("概率密度")
fig.tight_layout()
fig.savefig(figout / "图1_Beta分布.png", dpi=200)
plt.close(fig)

# 图2：似然用最大值缩放，先验/后验则是面积为1的密度。
relative_likelihood = stats.binom.pmf(x, n, p_grid) / stats.binom.pmf(x, n, phat)
fig, axes = plt.subplots(3, 1, figsize=(4.3, 6.5), sharex=True)
axes[0].plot(p_grid, stats.beta.pdf(p_grid, a0, b0), color="#16324f")
# 密度从0画起，避免均匀曲线的浮点误差触发偏移坐标轴。
prior_density_max = float(stats.beta.pdf(p_grid, a0, b0).max())
axes[0].set_ylim(0, max(1.2, prior_density_max * 1.15))
axes[0].set_ylabel("先验密度")
axes[0].set_title("先验、似然与后验")
axes[1].plot(p_grid, relative_likelihood, color="#1688d8")
axes[1].set_ylabel("相对似然")
axes[1].text(0.01, 0.08, "最大值缩放为1", transform=axes[1].transAxes, fontsize=10.5)
axes[2].plot(p_grid, stats.beta.pdf(p_grid, a, b), color="#f28e2b")
axes[2].set_ylabel("后验密度")
axes[2].set_xlabel("共同缓解概率 p")
fig.tight_layout()
fig.savefig(figout / "图2_更新.png", dpi=200)
plt.close(fig)

# 图3：两个面积对应不同问题，使用相同后验密度。
posterior_density = stats.beta.pdf(p_grid, a, b)
fig, axes = plt.subplots(2, 1, figsize=(4.3, 5.5), sharex=True)
axes[0].plot(p_grid, posterior_density, color="#1688d8")
axes[0].fill_between(p_grid, posterior_density, where=p_grid > target, color="#75b9e6")
axes[0].axvline(target, color="#f28e2b", ls="--")
axes[0].set_title(f"P(p > {target:g}) = {prob_target:.2%}")
axes[0].set_ylabel("后验密度")
axes[1].plot(p_grid, posterior_density, color="#1688d8")
# 只填后验曲线下的区间面积，避免把整块矩形误读为概率。
axes[1].fill_between(
    p_grid,
    posterior_density,
    where=(p_grid >= credible_low) & (p_grid <= credible_high),
    color="#75b9e6",
)
axes[1].set_title("95%等尾可信区间")
axes[1].set_ylabel("后验密度")
axes[1].set_xlabel("共同缓解概率 p")
fig.tight_layout()
fig.savefig(figout / "图3_后验概率.png", dpi=200)
plt.close(fig)

# 图4：完整0到future_n人数；每组柱的概率分别相加为1。
fig, ax = plt.subplots(figsize=(4.3, 3.5))
ax.bar(k - 0.18, pmf, 0.36, color="#1688d8", label="后验预测")
ax.bar(k + 0.18, plugin_pmf, 0.36, color="#f28e2b", label=f"固定p={phat:.2f}")
ax.set_xlabel(f"未来{future_n}人中的缓解人数")
ax.set_ylabel("概率")
ax.set_title("未来人数预测")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(figout / "图4_未来人数.png", dpi=200)
plt.close(fig)
