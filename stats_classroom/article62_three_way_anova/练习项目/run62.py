# %% 1. 读入 heat.csv，计算总均数、总平方和、组内和组间平方和
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

root = Path.cwd()
if not (root / "heat.csv").exists() and "__file__" in globals():
    root = Path(__file__).resolve().parent
heat = pd.read_csv(root / "heat.csv")
heat.head()
factors = ["suit", "env", "state"]
# 各组合必须齐全且人数相同，才能直接按正文的办法拆分组间平方和。
counts = heat.groupby(factors).size()
if len(counts) != 20 or counts.nunique() != 1 or heat.isna().any().any():
    raise ValueError("请核对20组的完整数据和每组人数")
grand_mean = heat["score"].mean()
total_ss = ((heat["score"] - grand_mean) ** 2).sum()
cell_mean = heat.groupby(factors, observed=True)["score"].transform("mean")
within_ss = ((heat["score"] - cell_mean) ** 2).sum()
between_ss = ((cell_mean - grand_mean) ** 2).sum()
cell_means = heat.groupby(factors, observed=True)["score"].mean()
grand_mean, total_ss, within_ss, between_ss, cell_means

# %% 2. 按 A、B、C、AB、AC、BC、ABC 分组，分解组间平方和
# transform 把组均数回填每位受试者；逐元素平方后求和得到该分组的组间平方和。
terms = ["suit", "env", "state", "suit:env", "suit:state", "env:state", "suit:env:state"]
term_groups = {"suit": ["suit"], "env": ["env"], "state": ["state"],
               "suit:env": ["suit", "env"], "suit:state": ["suit", "state"],
               "env:state": ["env", "state"], "suit:env:state": factors}
raw_group_ss = {}
for term in terms:
    grouping = term_groups[term]
    fitted_group_mean = heat.groupby(grouping, observed=True)["score"].transform("mean")
    raw_group_ss[term] = ((fitted_group_mean - grand_mean) ** 2).sum()
# 复制原值。第4至6项分别扣除相关主效应，最后一项扣除前6个效应。
effect_ss = raw_group_ss.copy()
effect_ss["suit:env"] = raw_group_ss["suit:env"] - raw_group_ss["suit"] - raw_group_ss["env"]
effect_ss["suit:state"] = raw_group_ss["suit:state"] - raw_group_ss["suit"] - raw_group_ss["state"]
effect_ss["env:state"] = raw_group_ss["env:state"] - raw_group_ss["env"] - raw_group_ss["state"]
effect_ss["suit:env:state"] = between_ss - sum(effect_ss[t] for t in terms[:6])
ss_table = pd.DataFrame({"term": terms, "raw_group_ss": [raw_group_ss[t] for t in terms],
                         "ss": [effect_ss[t] for t in terms]})
ss_table

# %% 3. 按水平数计算 df、MS、F 和右尾 P，并用原生 ANOVA 核验
levels_n = [heat[f].nunique() for f in factors]
df_values = [n - 1 for n in levels_n] + [(levels_n[0]-1)*(levels_n[1]-1),
             (levels_n[0]-1)*(levels_n[2]-1), (levels_n[1]-1)*(levels_n[2]-1),
             np.prod([n-1 for n in levels_n])]
error_df = len(heat) - np.prod(levels_n)
error_ms = within_ss / error_df
ms = {t: effect_ss[t] / df_values[i] for i, t in enumerate(terms)}
F_value = {t: ms[t] / error_ms for t in terms}
# sf 求右尾概率。第 i 项用它自己的分子自由度，分母都用组内自由度。
p_value = {t: stats.f.sf(F_value[t], df_values[i], error_df) for i, t in enumerate(terms)}
anova_manual = pd.DataFrame({"term": terms, "df": df_values,
    "ss": [effect_ss[t] for t in terms], "ms": [ms[t] for t in terms],
    "F": [F_value[t] for t in terms], "p": [p_value[t] for t in terms]})
anova_manual
# C 把三列当作分类变量。这里各组等大、所有组合齐全，Ⅱ型结果与手算一致。
fit = ols("score ~ C(suit) * C(env) * C(state)", data=heat).fit()
anova_native = anova_lm(fit, typ=2)
anova_native
three_way = anova_native.loc["C(suit):C(env):C(state)", ["F", "PR(>F)"]]
three_way


# %% 4. 复现本例逐项删减。每次先检查当前模型，再看下一次拟合。
# 三列都是字符串，ols 会自动视为分类变量。星号展开主效应和全部交互。
m0 = fit
anova_native
# m1 删去三因素交互。m2 再删 suit:state。m3 最后删 suit:env。
m1 = ols("score ~ suit*env + suit*state + env*state", data=heat).fit()
table1 = anova_lm(m1, typ=2)
table1
m2 = ols("score ~ suit*env + env*state", data=heat).fit()
table2 = anova_lm(m2, typ=2)
table2
m3 = ols("score ~ suit + env*state", data=heat).fit()
table3 = anova_lm(m3, typ=2)
table3
# 此顺序只演示原例。保留交互时也保留其组成项，不按表中全部 P 值机械排序。

# %% 5. 比较相邻的两个模型，先写删项前的模型
# compare_f_test 返回 F、右尾 P、两个模型相差的自由度。三次分母用各自删项前的均方。
steps = pd.DataFrame([m0.compare_f_test(m1), m1.compare_f_test(m2), m2.compare_f_test(m3)],
                     index=["ABC","AC","AB"], columns=["F","P","df"])
steps
# ssr 是残差平方和，df_resid 是相应的自由度。
rows = []
for model, result, bc in [(m0,anova_native,"C(env):C(state)"),(m1,table1,"env:state"),
                          (m2,table2,"env:state"),(m3,table3,"env:state")]:
    rows.append([model.ssr,model.df_resid,model.mse_resid,result.loc[bc,"F"]])
model_table = pd.DataFrame(rows, index=["M0","M1","M2","M3"],
                           columns=["RSS","residual_df","residual_ms","bc_F"])
model_table
# %% 6. 用最终模型的预测值画图1，按两种军装分面
# 字体按电脑上的中文字体选择。找不到中文字体时改用英文标注。
from matplotlib import font_manager as fm
import glob
mac_fonts = glob.glob('/System/Library/AssetsV2/com_apple_MobileAsset_Font7/*/AssetData/PingFang.ttc')
if mac_fonts:
    fm.fontManager.addfont(mac_fonts[0])
families = [fm.FontProperties(fname=x).get_name() for x in mac_fonts]
families += ['PingFang SC', 'Microsoft YaHei', 'Noto Sans CJK SC', 'SimHei']
installed = {face.name for face in fm.fontManager.ttflist}
font = next((family for family in families if family in installed), None)
if font:
    plt.rcParams['font.family'] = font
plt.rcParams['axes.unicode_minus'] = False
# 每种军装有4个条件，每个条件只留一个组合，predict 给出回归模型估计的组均数。
grid = heat[['suit', 'env', 'state']].drop_duplicates().copy()
grid['full'] = m0.predict(grid)
grid['fitted'] = m3.predict(grid)
grid
means = grid.set_index(['suit', 'state','env'])['fitted'].sort_index()
fig, axes = plt.subplots(1, 2, figsize=(7.3, 4.9), sharey=True)
fig.subplots_adjust(left=.09, right=.985, bottom=.13, top=.765, wspace=.12)
for ax, suit_id in zip(axes, [4, 5]):
    for state, col, point in [('rest', '#114fba', 'o'),('move', '#ae4408', 's')]:
        label = {'rest':'静坐','move':'活动'}[state] if font else state
        y = means.loc['A'+str(suit_id),state].loc[['dry','wet']].values
        ax.plot([0,1], y, marker=point, color=col, label=label, linewidth=2.7,
                markersize=8, linestyle='-' if state=='rest' else '--')
        for x,v in enumerate(y):
            ax.annotate(f'{v:.2f}', (x,v), xytext=(0,10),textcoords='offset points',
                        ha='center', color=col, fontsize=14)
    ax.set_title(f'第{suit_id}种军装' if font else f'A{suit_id}', fontsize=17, pad=9)
    ax.set(xticks=[0,1], xticklabels=['干燥','潮湿'] if font else ['dry','wet'],
           xlim=(-.23,1.23), ylim=(-.58,5.55),yticks=range(6))
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6, labelsize=14, colors='#25364a')
    ax.grid(axis='y', color='#dbe3ed')
    ax.set_axisbelow(True)
fig.text(.015,.922,'拟合均数（分）' if font else 'Fitted score', fontsize=16, color='#213550')
fig.legend(*axes[0].get_legend_handles_labels(),loc='upper right',bbox_to_anchor=(1,1.008),
           ncol=2,frameon=False,fontsize=15,columnspacing=1.3)
# 需要保存时，取消下一行的注释。
# fig.savefig('图1.png',dpi=190)
plt.show()
