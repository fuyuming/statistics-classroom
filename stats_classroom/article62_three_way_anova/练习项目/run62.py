# 统计课堂 62 · 三因素方差分析与逐项简化模型（UTF-8）
# 用100人的热感觉评分复算表2至表4，最后重画图1。
# 数据来自颜艳、王彤主编《医学统计学》第5版例11-3、表11-11。
# 需要 Python 3、NumPy、pandas、SciPy、statsmodels 和 Matplotlib，安装方法见 README。
# Spyder 将工作目录切到本文件夹，从1.1按顺序运行各单元，查看每节最后的对象。
# F5 跑整份后可在变量浏览器查看表格。图显示在绘图窗格或图窗中，默认不保存。

# %% 1.1 表1的一行有5个人，CSV 的一行有几个人？
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

# 分节运行用当前目录。整份运行且当前目录没有 CSV 时，改用脚本所在目录。
root = Path.cwd()
if not (root / "heat.csv").exists() and "__file__" in globals():
    root = Path(__file__).resolve().parent
heat = pd.read_csv(root / "heat.csv")
# 每行1人。suit 是军装 A，env 是环境 B，state 是活动状态 C，score 为评分（分）。
# dry、wet 表示干燥和潮湿，rest、move 表示静坐和活动。先看前5人。
preview = heat.head()
preview

# %% 1.2 怎样找出表1第1组的5个人和他们的均数？
# 练习时只把 0 改为 1，从1.1重新运行。用原始列计算，反复运行本节也不会累加。
score_shift = 0
scores = heat["score"] + score_shift
# 复制一张本次分析用的表，原始 heat 和磁盘上的 CSV 保持不变。
data = heat.copy()
data["score"] = scores
factors = ["suit", "env", "state"]
# groupby 按三列组合分组。size 数每组人数，nunique 数不同的值有几个。
# 本例要求5×2×2种组合齐全、各组人数相同且没有缺失。
counts = data.groupby(factors).size()
levels_n = data[factors].nunique()
if levels_n.tolist() != [5, 2, 2] or len(counts) != 20 or counts.nunique() != 1:
    raise ValueError("请核对三项因素的水平、20种组合及每组人数")
if data.isna().any().any():
    raise ValueError("请先核对表格中的缺失值")

# transform("mean") 将组均数填回每名组员所在行，100人仍有100个对应值。
cell_mean = data.groupby(factors)["score"].transform("mean")
# & 要求三个条件同时成立。loc 方括号里先选行，再选列。
first_group = (data["suit"] == "A1") & (data["env"] == "dry") & (data["state"] == "rest")
first_people = data.loc[first_group, ["suit", "env", "state", "score"]].copy()
first_people["cell_mean"] = cell_mean.loc[first_group]
first_people

# %% 1.3 总平方和怎样分为组内、组间两部分？
# ** 2 逐人平方，sum 再把100项加起来。组均数已重复5次，组间平方和已计入组人数。
grand_mean = scores.mean()
total_ss = ((scores - grand_mean) ** 2).sum()
within_ss = ((scores - cell_mean) ** 2).sum()
between_ss = ((cell_mean - grand_mean) ** 2).sum()
# 原表总均数为2.5704分，三个平方和的单位是分²。核对 350.565184 = 34.388440 + 316.176744。
decomposition = pd.Series({"grand_mean": grand_mean, "total_ss": total_ss,
                           "within_ss": within_ss, "between_ss": between_ss})
decomposition

# %% 1.4 表1中每个条件的均数是多少？
# 这里直接求各组均数，每组只出现一次。按三列条件查找，显示顺序可能与表1不同。
cell_means = data.groupby(factors)["score"].mean()
cell_means

# %% 2 表2的“组间SS”和“效应SS”差在哪里？
# 字典中的键是效应名，值是分组列。例如 env:state 把5种军装合在一起，分成4组。
term_groups = {
    "suit": ["suit"],
    "env": ["env"],
    "state": ["state"],
    "suit:env": ["suit", "env"],
    "suit:state": ["suit", "state"],
    "env:state": ["env", "state"],
    "suit:env:state": factors,
}
terms = list(term_groups)
raw_group_ss = {}
# 每轮取出一个效应名和它的分组列，按1.3的办法算该种分组的组间平方和。
for term, columns in term_groups.items():
    group_mean = data.groupby(columns)["score"].transform("mean")
    raw_group_ss[term] = ((group_mean - grand_mean) ** 2).sum()

# 保留原始组间平方和，另算各效应独占的部分。
# 例如 B×C 的305.926568包含 B 和 C。扣掉9.922500与283.316224，剩下12.687844。
effect_ss = raw_group_ss.copy()
effect_ss["suit:env"] = raw_group_ss["suit:env"] - raw_group_ss["suit"] - raw_group_ss["env"]
effect_ss["suit:state"] = raw_group_ss["suit:state"] - raw_group_ss["suit"] - raw_group_ss["state"]
effect_ss["env:state"] = raw_group_ss["env:state"] - raw_group_ss["env"] - raw_group_ss["state"]
# 切片 [:6] 取前6项，即3个主效应和3个二因素交互。逐一扣除后，三因素交互应为1.608226。
lower_ss = 0.0
for term in terms[:6]:
    lower_ss = lower_ss + effect_ss[term]
effect_ss["suit:env:state"] = between_ss - lower_ss
# DataFrame 把同名项放在同一行，reset_index 把行名恢复成 term 列。对照表2。
ss_table = pd.DataFrame({"raw_group_ss": raw_group_ss, "ss": effect_ss})
ss_table.index.name = "term"
ss_table = ss_table.reset_index()
ss_table

# %% 3.1 表3的自由度、均方、F 值和 P 值怎样计算？
# 每个主效应的自由度为水平数减1，交互项的自由度是相应独立对比数的乘积。
df_a = levels_n["suit"] - 1
df_b = levels_n["env"] - 1
df_c = levels_n["state"] - 1
df_by_term = {
    "suit": df_a, "env": df_b, "state": df_c,
    "suit:env": df_a * df_b,
    "suit:state": df_a * df_c,
    "env:state": df_b * df_c,
    "suit:env:state": df_a * df_b * df_c,
}
# 100人估计20个组均数，误差自由度为80。所有效应在 M0 中共用这一个误差均方。
error_df = len(data) - len(counts)
error_ms = within_ss / error_df
anova_manual = ss_table[["term", "ss"]].copy()
# map 按效应名找自由度，逐行相除得到均方和 F。三因素交互有4×1×1 = 4个自由度。
anova_manual["df"] = anova_manual["term"].map(df_by_term)
anova_manual["ms"] = anova_manual["ss"] / anova_manual["df"]
anova_manual["F"] = anova_manual["ms"] / error_ms
# sf 取 F 分布的右尾概率。后两个参数分别是本行分子自由度和共同的分母自由度。
anova_manual["p"] = stats.f.sf(anova_manual["F"], anova_manual["df"], error_df)
anova_manual = anova_manual[["term", "df", "ss", "ms", "F", "p"]]
anova_manual

# %% 3.2 软件给出的全模型 M0 和手算表一致吗？
# ols 指定普通最小二乘模型，fit 用本次评分拟合。C() 把列视作分类变量。
# 星号展开全部主效应与交互。typ=2 使用Ⅱ型平方和，本例平衡设计下与上面的手算相同。
m0 = ols("score ~ C(suit) * C(env) * C(state)", data=data).fit()
anova_native = anova_lm(m0, typ=2)
# 按项名对照 sum_sq、df、F、PR(>F)。最后一行 Residual 是误差。
# B×C 看平均交互，A×B×C 看这种交互是否因军装而异。
anova_native

# %% 4.1 M0 中为什么只试删 A×B×C？
# 只要保留三因素交互，就要保留它包含的3个主效应和3个二因素交互。
# loc 选出三因素行的 F 和右尾 P。原表约为0.935和0.448，未检出 B×C 随军装而变。
# 下面只复现本文的探索性选择。每轮在允许删的项中，试删 P 最大且大于0.05的一项。
three_way = anova_native.loc["C(suit):C(env):C(state)", ["F", "PR(>F)"]]
three_way

# %% 4.2 去掉 A×B×C 后，M1 的哪项 P 最大？
# 原表三因素交互 P 大于0.05。保留全部二因素交互，重新估计残差。
# 三列都是文字，ols 会按分类变量处理。这里的 suit*env 同时包含 A、B 和 A×B。
m1 = ols("score ~ suit*env + suit*state + env*state", data=data).fit()
table1 = anova_lm(m1, typ=2)
# 只比较三个二因素项。suit:state 的 P 约0.489，高于 suit:env 的0.345。
table1

# %% 4.3 再删 A×C，M2 中 A×B 的 P 还是原来的值吗？
m2 = ols("score ~ suit*env + env*state", data=data).fit()
table2 = anova_lm(m2, typ=2)
# 看 suit:env。重新拟合后 P 约0.342，仍大于0.05。env:state 的 P 小于0.001。
table2

# %% 4.4 去掉 A×B 后，为什么停在 M3？
m3 = ols("score ~ suit + env*state", data=data).fit()
table3 = anova_lm(m3, typ=2)
# 可试删的 A 与 B×C 的 P 均小于0.05。保留 B×C 时也要保留 B、C，故在此停止。
# 对新资料须按研究目的重新判断，不能直接套用原表的删项次序。
table3

# %% 5.1 每删一项，模型损失的拟合程度怎样检验？
# 删项前的模型调用 compare_f_test，括号里放少一项的模型。
# 每次返回 F、右尾 P 和相差的自由度。分母依次取 M0、M1、M2 的残差均方。
test_abc = m0.compare_f_test(m1)
test_ac = m1.compare_f_test(m2)
test_ab = m2.compare_f_test(m3)
steps = pd.DataFrame([test_abc, test_ac, test_ab], index=["ABC", "AC", "AB"],
                     columns=["F", "P", "df"])
# 第一行检验的正是4.1中的三因素交互。三次 P 约为0.448、0.489、0.342。
steps

# %% 5.2 表4中 B×C 的 F 值为什么会变？
# 每轮取一个模型及其检验表。M0 显式写了 C()，相应行名也带 C()。
models = {"M0": m0, "M1": m1, "M2": m2, "M3": m3}
tables = {"M0": anova_native, "M1": table1, "M2": table2, "M3": table3}
rows = []
for name, model in models.items():
    bc_name = "C(env):C(state)" if name == "M0" else "env:state"
    bc_f = tables[name].loc[bc_name, "F"]
    # ssr 为残差平方和，df_resid 为残差自由度，mse_resid 是两者的商。
    rows.append({"model": name, "RSS": model.ssr, "residual_df": model.df_resid,
                 "residual_ms": model.mse_resid, "bc_F": bc_f})
model_table = pd.DataFrame(rows).set_index("model")
# B×C 的平方和相同，各行的残差均方不同。对照 residual_ms 和 bc_F 两列。
model_table

# %% 5.3 练习。用 M2 的残差均方复算删去 A×B 时的 F 值
# 先用表2、表4手算，再看这里的结果是否与 steps 最后一行的1.143相符。
ab_ms = effect_ss["suit:env"] / df_by_term["suit:env"]
ab_F = ab_ms / model_table.loc["M2", "residual_ms"]
ab_F

# %% 5.4 表1中的20个条件，M0 和 M3 各拟合出多少分？
# drop_duplicates 让每个组合只出现一次，predict 用该条件计算模型的拟合均数。
grid = data[factors].drop_duplicates().copy()
grid["full"] = m0.predict(grid)
grid["fitted"] = m3.predict(grid)
# 看 A1、dry、rest。原表 full 为0.1800，fitted 为0.2356。整体加1后两列都应加1。
grid

# %% 6 图1中两种军装的折线为什么形状相同？
# M3 中军装只以主效应出现。切换军装只会使4个拟合均数一起上下平移。
# 以下仅负责作图。先找可用的中文字体，找不到时用英文标签。
from matplotlib import font_manager
from decimal import Decimal, ROUND_HALF_UP

font_choices = ["PingFang SC", "PingFang HK", "Microsoft YaHei", "Noto Sans CJK SC", "SimHei"]
installed = set()
for face in font_manager.fontManager.ttflist:
    installed.add(face.name)
font = None
for family in font_choices:
    if family in installed:
        font = family
        break
if font:
    plt.rcParams["font.family"] = font
plt.rcParams["axes.unicode_minus"] = False

# 先用 A4、A5 全部8个点确定共同的纵轴范围。最高点上方留出数值标注的空间。
selected = grid["suit"].isin(["A4", "A5"])
plotted = grid.loc[selected, "fitted"]
span = max(plotted.max() - plotted.min(), 1.0)
bottom = plotted.min() - 0.09 * span
top = plotted.max() + 0.19 * span
ticks = np.arange(np.ceil(bottom), np.floor(top) + 1)
fig, axes = plt.subplots(1, 2, figsize=(7.3, 4.9), sharey=True)
fig.subplots_adjust(left=0.09, right=0.985, bottom=0.13, top=0.765, wspace=0.12)
# 每个面板对应一种军装，每条线对应一种状态。先干燥、后潮湿，避免按原表顺序连错点。
for ax, suit in zip(axes, ["A4", "A5"]):
    for state in ["rest", "move"]:
        keep = (grid["suit"] == suit) & (grid["state"] == state)
        pair = grid.loc[keep].set_index("env")
        y = pair.loc[["dry", "wet"], "fitted"].to_numpy()
        if state == "rest":
            label = "静坐" if font else "Rest"
            color, marker, style = "#114fba", "o", "-"
        else:
            label = "活动" if font else "Active"
            color, marker, style = "#ae4408", "s", "--"
        ax.plot([0, 1], y, marker=marker, color=color, label=label,
                linewidth=2.7, markersize=8, linestyle=style)
        # enumerate 依次给出横坐标0、1和对应的均数。标签保留两位小数。
        for x, value in enumerate(y):
            # 只在显示时去掉浮点尾差，再按四舍五入标注，避免2.895显示成2.89。
            point_value = Decimal(str(round(float(value), 10)))
            label_value = point_value.quantize(Decimal("0.01"), rounding=ROUND_HALF_UP)
            ax.annotate(str(label_value), (x, value), xytext=(0, 10),
                        textcoords="offset points", ha="center", color=color, fontsize=14)
    title = f"第{suit[1:]}种军装" if font else suit
    ax.set_title(title, fontsize=17, pad=9)
    labels = ["干燥", "潮湿"] if font else ["Dry", "Wet"]
    ax.set(xticks=[0, 1], xticklabels=labels, xlim=(-0.23, 1.23), ylim=(bottom, top), yticks=ticks)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6, labelsize=14, colors="#25364a")
    ax.grid(axis="y", color="#dbe3ed")
    ax.set_axisbelow(True)
fig.text(0.015, 0.922, "拟合均数（分）" if font else "Fitted score", fontsize=16, color="#213550")
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper right", bbox_to_anchor=(1, 1.008),
           ncol=2, frameon=False, fontsize=15, columnspacing=1.3)
# 需要保存时，取消下一行开头的注释符，图1.png 会写入 heat.csv 所在目录。
# fig.savefig(root / "图1.png", dpi=190)
plt.show()
