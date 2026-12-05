# %% 1. 读取同一份数据与分析设置
from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln, betaln, expit, logit
import matplotlib.pyplot as plt
from matplotlib import font_manager

# 本练习：比较两组独立28天缓解率；依赖numpy/pandas/scipy/matplotlib。
# 输入在数据/，CSV输出在运行结果/Python，Python图输出在文章配图/。

# 整文件运行按脚本位置定位；Spyder分节运行可把工作目录设为项目根目录。
PROJECT = Path.cwd()
if "__file__" in globals():
    candidate = Path(__file__).resolve().parents[1]
    if (candidate / "数据" / "两组教学数据.csv").exists():
        PROJECT = candidate
if not (PROJECT / "数据" / "两组教学数据.csv").exists():
    PROJECT = PROJECT.parent

groups = pd.read_csv(PROJECT / "数据" / "两组教学数据.csv")
settings = pd.read_csv(PROJECT / "数据" / "分析设置.csv").iloc[0]
if len(groups) != 2 or set(groups.group) != {"A", "B"}:
    raise ValueError("两组数据必须各含一行A、B")
for _, row in groups.iterrows():
    values = row[["n", "x", "prior_a", "prior_b"]].astype(float)
    if not np.isfinite(values).all():
        raise ValueError("数据必须为有限数值")
    if not float(row.n).is_integer() or not float(row.x).is_integer():
        raise ValueError("n和x必须为整数")
    if row.n <= 0 or not 0 <= row.x <= row.n:
        raise ValueError("需要n>0且0<=x<=n")
    if row.prior_a <= 0 or row.prior_b <= 0:
        raise ValueError("Beta先验的两个参数都应大于0")

seed = int(settings.seed)
S = int(settings.n_draws)
margin = float(settings.margin)
level = float(settings.credible_level)
null_a = float(settings.null_prior_a)
null_b = float(settings.null_prior_b)
prior_prob_H1 = float(settings.prior_prob_H1)
if (S != settings.n_draws or S <= 0 or not 0 < margin < 1 or not 0 < level < 1
        or null_a <= 0 or null_b <= 0 or not 0 < prior_prob_H1 < 1):
    raise ValueError("抽样次数应为正整数，阈值与可信水平在0到1之间")
if math.ceil(level * S) >= S:
    raise ValueError("抽样次数太小，无法构造指定水平的滑窗HDI")
out = PROJECT / "运行结果" / "Python"
figout = PROJECT / "文章配图"
out.mkdir(parents=True, exist_ok=True)
figout.mkdir(parents=True, exist_ok=True)
print("输入数据：\n", groups.to_string(index=False))
print("分析设置：\n", settings.to_string())

# %% 2. 共轭更新：第一个参数加缓解数，第二个参数加未缓解数
rows = []
tails = [(1 - level) / 2, (1 + level) / 2]
for _, row in groups.iterrows():
    a = row.prior_a + row.x
    b = row.prior_b + row.n - row.x
    # beta.ppf把等尾累计概率转成Beta后验率的上下端点。
    lo, hi = stats.beta.ppf(tails, a, b)
    rows.append({
        "group": row.group, "n": int(row.n), "x": int(row.x),
        "sample_rate": row.x / row.n,
        "prior_a": row.prior_a, "prior_b": row.prior_b,
        "posterior_a": a, "posterior_b": b,
        "posterior_mean": a / (a + b),
        "posterior_sd": math.sqrt(a * b / ((a + b)**2 * (a + b + 1))),
        "credible_lower": lo, "credible_upper": hi,
    })
post = pd.DataFrame(rows)
post.to_csv(out / "posterior_parameters.csv", index=False)
print("后验参数：\n", post.to_string(index=False))

# %% 3. 独立抽样与两目标概率：每次从两个后验各取一个值
A = post.loc[post.group == "A"].iloc[0]
B = post.loc[post.group == "B"].iloc[0]
# loc按组名筛选，iloc[0]取该组唯一一行（Python索引从0开始）。
rng = np.random.default_rng(seed)
p_A = rng.beta(A.posterior_a, A.posterior_b, S)
p_B = rng.beta(B.posterior_a, B.posterior_b, S)
delta = p_B - p_A

# 条件为真的抽样比例近似后验概率；margin来自分析设置，可修改。
q0 = float(np.mean(delta > 0))
qm = float(np.mean(delta > margin))

# %% 4. 等尾区间与HDI：都基于同一批率差抽样
# quantile把累计概率转换为等尾区间端点。
qlo, qhi = np.quantile(delta, tails)
# 排序滑窗给出连续单峰后验的MC近似HDI。
ordered = np.sort(delta)
k_hdi = int(math.ceil(level * S))
starts = ordered[:S - k_hdi]
ends = ordered[k_hdi:]
hdi_index = int(np.argmin(ends - starts))
# starts/ends是排序抽样的滑动窗口端点；argmin返回最窄窗口的0起位置。
hdi_lo, hdi_hi = float(starts[hdi_index]), float(ends[hdi_index])

# %% 5. 边际似然与BF：先在参数先验下平均数据概率
mean_exact = B.posterior_mean - A.posterior_mean
# comb是两组二项组合数的对数；log_m0共享p，log_m1两率独立。
comb = (gammaln(A.n + 1) - gammaln(A.x + 1) - gammaln(A.n - A.x + 1)
        + gammaln(B.n + 1) - gammaln(B.x + 1) - gammaln(B.n - B.x + 1))
log_m0 = comb + betaln(null_a + A.x + B.x, null_b + A.n + B.n - A.x - B.x) - betaln(null_a, null_b)
log_m1 = comb + betaln(A.posterior_a, A.posterior_b) - betaln(A.prior_a, A.prior_b) + betaln(B.posterior_a, B.posterior_b) - betaln(B.prior_a, B.prior_b)
log_bf10 = log_m1 - log_m0
m0 = float(np.exp(log_m0))
m1 = float(np.exp(log_m1))
bf10 = float(np.exp(log_bf10))
post_prob_h1 = float(expit(logit(prior_prob_H1) + log_bf10))

# %% 6. 汇总输出：CSV保留原始抽样与可复核摘要
results = {
    "mean_exact": mean_exact,
    "mean_mc": float(delta.mean()),
    "cri_lower": qlo, "cri_upper": qhi,
    "hdi_lower": hdi_lo, "hdi_upper": hdi_hi,
    "P_delta_gt0": q0, "P_delta_gt_margin": qm,
    "mcse_gt0": math.sqrt(q0 * (1 - q0) / S),
    "mcse_gt_margin": math.sqrt(qm * (1 - qm) / S),
    "n_draws": S, "margin": margin, "credible_level": level,
    "log_m0": log_m0, "log_m1": log_m1, "m0": m0, "m1": m1, "log_BF10": log_bf10,
    "BF10": bf10, "prior_prob_H1": prior_prob_H1,
    "posterior_prob_H1": post_prob_h1,
}
summary = pd.DataFrame(results.items(), columns=["metric", "value"])
summary.to_csv(out / "comparison_summary.csv", index=False)
pd.DataFrame({
    "p_A": p_A[:10], "p_B": p_B[:10], "delta": delta[:10]
}).to_csv(out / "draws_first10.csv", index=False)
print("比较摘要（ETI/HDI、概率为Monte Carlo近似）：\n", summary.to_string(index=False))
print("指标含义：mean=率差均值；P_delta=率差超过阈值的概率；m0/m1=H0/H1边际似然；BF10=模型证据比。")
print(f"边际似然 m0={m0:.15g}（H0），m1={m1:.15g}（H1）；BF10=m1/m0={bf10:.12f}；H1后验概率={post_prob_h1:.12f}（不是P(Δ>0)）")

# %% 7. 绘制两组后验、联合抽样与率差后验
# 优先使用已安装的中文字体；macOS可直接注册系统黑体。
installed_fonts = {font.name for font in font_manager.fontManager.ttflist}
for font_name in ["Noto Sans CJK SC", "Microsoft YaHei", "PingFang SC", "Arial Unicode MS"]:
    if font_name in installed_fonts:
        plt.rcParams["font.sans-serif"] = [font_name]
        break
else:
    font_path = Path("/System/Library/Fonts/STHeiti Light.ttc")
    if font_path.exists():
        font_manager.fontManager.addfont(str(font_path))
        plt.rcParams["font.sans-serif"] = [font_manager.FontProperties(fname=str(font_path)).get_name()]
plt.rcParams.update({"font.size": 11, "axes.unicode_minus": False})
blue, orange, gray = "#287db6", "#e89444", "#b7bec7"
xgrid = np.linspace(0, 1, 600)

fig, ax = plt.subplots(figsize=(4.3, 3.4), dpi=200)
for row, color in [(A, blue), (B, orange)]:
    ax.plot(xgrid, stats.beta.pdf(xgrid, row.posterior_a, row.posterior_b),
            color=color, label=f"组{row.group}")
    ax.axvline(row.posterior_mean, color=color, ls="--", lw=1)
ax.set(xlabel="总体缓解率 p", ylabel="后验密度", title="两组总体率的后验")
ax.legend()
fig.tight_layout()
fig.savefig(figout / "图1_两组后验.png")
plt.show()
plt.close(fig)

# 仅取3000对作图，正式数值用全部S对计算。
ix = np.linspace(0, S - 1, min(3000, S)).astype(int)
fig, ax = plt.subplots(figsize=(4.3, 3.8), dpi=200)
ax.scatter(p_A[ix], p_B[ix], s=3, alpha=0.22, color=blue)
ax.plot([0, 1], [0, 1], "k--", label=r"$p_B=p_A$")
ax.plot([0, 1 - margin], [margin, 1], "--", color=orange,
        label=rf"$p_B=p_A+{margin:.2f}$")
ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"$p_A$", ylabel=r"$p_B$",
       title="联合后验中的抽样点")
ax.legend(fontsize=10)
fig.tight_layout()
fig.savefig(figout / "图2_配对取差.png")
plt.show()
plt.close(fig)

# 横轴换为百分点，分箱边界含0和目标阈值，三色准确分区。
delta_pp = 100 * delta
margin_pp = 100 * margin
edges = np.unique(np.r_[np.linspace(delta_pp.min(), delta_pp.max(), 101), 0, margin_pp])
heights, edges = np.histogram(delta_pp, bins=edges, density=True)
centers = (edges[:-1] + edges[1:]) / 2
colors = np.where(centers <= 0, gray, np.where(centers <= margin_pp, blue, orange))
fig, ax = plt.subplots(figsize=(4.3, 3.6), dpi=200)
ax.bar(centers, heights, width=np.diff(edges), color=colors, edgecolor="none")
ax.axvline(0, color="#333333", ls="--", lw=1)
ax.axvline(margin_pp, color="#a35316", ls="--", lw=1)
interval_y = heights.max() * 0.07
ax.plot([100 * qlo, 100 * qhi], [interval_y, interval_y], "|-",
        color="#132843", lw=2, ms=9, label=f"{level:.0%}等尾可信区间")
ax.plot([100 * hdi_lo, 100 * hdi_hi], [interval_y * 1.8, interval_y * 1.8], "|--",
        color="#6a3d9a", lw=2, ms=9, label=f"{level:.0%}HDI")
ax.set(xlabel=r"率差 $\Delta=p_B-p_A$（百分点）", ylabel="后验密度", title="总体率差的后验")
xlimits = ax.get_xlim()
ticks = [tick for tick in ax.get_xticks() if xlimits[0] <= tick <= xlimits[1]]
ax.set_xticks(sorted(set(ticks) | {margin_pp}))
ax.set_xlim(xlimits)
ax.legend(fontsize=10, loc="upper left")
fig.tight_layout()
fig.savefig(figout / "图3_率差后验.png")
plt.show()
plt.close(fig)
print("结果保存在运行结果/Python；三张图保存在文章配图。")

# %% 8. 专用函数对照（可选包，不替代核心计算）
# 重新运行时，包对照文件只保留本轮实际生成的结果。
(out / "package_hdi.csv").unlink(missing_ok=True)
try:
    import arviz as az
    package_hdi = np.asarray(az.hdi(delta, hdi_prob=level)).reshape(-1)
    pd.DataFrame({"lower": [package_hdi[0]], "upper": [package_hdi[1]]}).to_csv(
        out / "package_hdi.csv", index=False
    )
    print("ArviZ hdi(delta)：", package_hdi)
except ImportError:
    print("未安装可选包 arviz；如需第8节对照，可在当前Python环境安装：python -m pip install arviz")
