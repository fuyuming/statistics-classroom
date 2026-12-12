"""重绘正文式（1）。在练习项目中运行 python 代码/plot_formula.py，将图片写入运行结果。
从CSV按笼计算样本方差，再将合并方差和标准误填入公式。
"""
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

project = Path(__file__).resolve().parents[1]
df = pd.read_csv(project / "数据" / "cage_feed.csv")
groups = df.groupby(["treatment", "cage"])["weight_gain_g"].mean()
by_food = groups.groupby(level="treatment")
sizes = by_food.size()
# 这里的排版为每组4笼的课堂示例设计。
if list(sizes) != [4, 4]:
    raise ValueError("请使用原题两组各4笼的数据。")
pooled = by_food.var().mean()  # 两组自由度相同，合并方差就是两个样本方差的均值。
se = (pooled * (1 / 4 + 1 / 4)) ** .5
plt.rcParams["mathtext.fontset"] = "stix"
fig = plt.figure(figsize=(7.4, 1.72), dpi=180)
line1 = r"$\mathrm{SE}(\bar{Y}_B-\bar{Y}_A)=\sqrt{s_p^2\left(\frac{1}{4}+\frac{1}{4}\right)}$"
line2 = r"$=\sqrt{%.6f\times0.5}\ \approx\ %.4f\ \mathrm{g}$" % (pooled, se)
for y, text in [(.67, line1), (.23, line2)]:
    fig.text(.5, y, text, ha="center", va="center", fontsize=27, color="#1c2c40")
folder = project / "运行结果"
folder.mkdir(exist_ok=True)
fig.savefig(folder / "式1_标准误.png", facecolor="white")
plt.close(fig)
