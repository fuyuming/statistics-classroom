# %% 1. 30人，先写补充剂和先写区组有区别吗？
# 打开“选做”目录。依次运行四节，在交互窗口选中对象名运行即可查看表格。
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

root = Path.cwd()
if not (root / "数据/birth_weight.csv").exists() and "__file__" in globals():
    root = Path(__file__).resolve().parents[1]

birth = pd.read_csv(root / "数据/birth_weight.csv")
# 每行一名孕妇。先数人数，10个区组中每种补充剂都出现一次。
counts30 = pd.crosstab(birth["block"], birth["supplement"])
counts30
# pivot 按区组排成行，按补充剂排成列。axis=1 横向取均数，axis=0 纵向取均数。
# 每个区组都是3人，所以右下角的10个行均数的平均也就是全体30人的均数。
cell1 = birth.pivot(index="block", columns="supplement", values="weight")
table1 = cell1.assign(Mean=cell1.mean(axis=1))
table1.loc["Mean"] = table1.mean(axis=0)
table1.round(2)
# C() 按分类变量拟合，区组编号不表示一条连续上升的直线。
# typ=1 按公式顺序计算，sum_sq 是平方和。比较时根据行名找补充剂，不能都读第1行。
s30 = ols("weight ~ C(supplement) + C(block)", data=birth).fit()
b30 = ols("weight ~ C(block) + C(supplement)", data=birth).fit()
ss30 = pd.DataFrame({
    "S_first": anova_lm(s30, typ=1)["sum_sq"],
    "S_last": anova_lm(b30, typ=1)["sum_sq"],
})
ss30.round(2)

# %% 2. 只让第1区组A缺一条记录，交换两个因素的顺序
# 表中有两个3300 g。用区组编号和补充剂一起定位。~ 表示保留其余各行。
one = (birth["block"] == 1) & (birth["supplement"] == "A")
birth.loc[one]
d = birth.loc[~one].copy()
counts29 = pd.crosstab(d["block"], d["supplement"])
counts29
# 第1区组只剩B、C，用两条记录的均数说明缺失后的区组信息。
block1_BC_mean = d.loc[d["block"] == 1, "weight"].mean()
block1_BC_mean
s = ols("weight ~ C(supplement) + C(block)", data=d).fit()
b = ols("weight ~ C(block) + C(supplement)", data=d).fit()
# DataFrame 按名称把两张表的同一因素对齐。先读补充剂，再看 Residual 一行。
ss29 = pd.DataFrame({
    "S_first": anova_lm(s, typ=1)["sum_sq"],
    "S_last": anova_lm(b, typ=1)["sum_sq"],
})
ss29.round(2)
same_predictions = np.allclose(s.fittedvalues, b.fittedvalues)
same_predictions

# %% 3. 哪两个模型的残差平方和相减，才是控制区组后的结果？
# 右侧为1表示只用总均数预测。这里的 .ssr 是所有残差的平方和。
m0 = ols("weight ~ 1", data=d).fit()
ms = ols("weight ~ C(supplement)", data=d).fit()
mb = ols("weight ~ C(block)", data=d).fit()
rss = pd.Series({"mean_only": m0.ssr, "S_only": ms.ssr, "B_only": mb.ssr, "both": b.ssr})
rss.round(2)
# 没有交互项。Ⅱ型与Ⅲ型检验补充剂时，都先调整区组。和两次手动相减对照。
ii = anova_lm(s, typ=2)
iii = anova_lm(s, typ=3)
supplement = pd.Series({
    "S_first": m0.ssr - ms.ssr,
    "S_last": mb.ssr - b.ssr,
    "II": ii.loc["C(supplement)", "sum_sq"],
    "III": iii.loc["C(supplement)", "sum_sq"],
})
supplement.round(2)

# %% 4. 回到29人，调整区组后怎样读出补充剂的F与P？
# 第3节的 ii 来自补充剂写在前面的模型。Ⅱ型仍调整了区组。
adjusted_test = ii.loc["C(supplement)", ["sum_sq", "df", "F", "PR(>F)"]]
adjusted_test.round(6)
