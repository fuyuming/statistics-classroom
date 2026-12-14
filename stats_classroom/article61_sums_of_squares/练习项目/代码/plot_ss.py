# %% 统计课堂61 图1 | 为什么两条色带一样长，分界却不同？（UTF-8）
# 数据来自颜艳、王彤《医学统计学》第5版例11-2、表11-7。原始表在 数据/analgesic.csv。
# 依赖见 requirements.txt。默认由 ss_types.py 第4节调用本文件的 figure 函数。
# 也可在“练习项目”内运行 python 代码/plot_ss.py。追加 --save 图1.png 才会保存。
from pathlib import Path
import argparse
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
from matplotlib import font_manager


# 自编函数。按顺序寻找系统可用的中文字体，选到第一种就返回。
def chinese_font():
    families = {f.name for f in font_manager.fontManager.ttflist}
    for family in ["PingFang SC", "Microsoft YaHei", "Noto Sans CJK SC",
                   "Source Han Sans SC", "SimHei", "WenQuanYi Micro Hei"]:
        if family in families:
            return font_manager.FontProperties(family=family)
    for name in ["Hiragino Sans GB.ttc", "STHeiti Medium.ttc"]:
        path = Path("/System/Library/Fonts") / name
        if path.exists():
            return font_manager.FontProperties(fname=str(path))
    raise RuntimeError("请安装 Noto Sans CJK SC 或其他可用的中文字体。")


# 自编函数。输入27人的原始数据表，返回图形对象，交给主脚本显示。
def figure(data):
    # 只排除左上格的105分钟，另一个105保留。两个模型均用同一批26人。
    omit = (data["A"] == 1) & (data["B"] == 5) & (data["duration"] == 105)
    data = data.loc[~omit].copy()
    # 交互项都放在最后。图中只比较A和B两个主效应分到的顺序平方和。
    first = smf.ols("duration ~ C(A) * C(B)", data).fit()
    last = smf.ols("duration ~ C(B) * C(A)", data).fit()
    # typ=1 给出按顺序分配的平方和。C 把数字剂量视为分类变量。
    a = sm.stats.anova_lm(first, typ=1)["sum_sq"]
    b = sm.stats.anova_lm(last, typ=1)["sum_sq"]
    # 同一批人加入相同两个主效应后，合计相同。两条色带共用同一个坐标范围。
    total_a = a["C(A)"] + a["C(B)"]
    total_b = b["C(A)"] + b["C(B)"]
    total = max(total_a, total_b)
    x1, x2 = a["C(A)"], b["C(A)"]
    fig, ax = plt.subplots(figsize=(7.6,4.62))
    fig.subplots_adjust(left=.02,right=.98,top=.99,bottom=.01)
    ax.axis("off")
    ax.set(xlim=(0,total),ylim=(0,5.12))
    font = chinese_font()
    navy, teal, blue = "#173750", "#006f65", "#36558c"
    # 下面的自编函数将文字放到坐标(x, y)，统一字体、颜色和对齐方向。
    def label(x,y,text,color=navy,size=19,align="center"):
        ax.text(x,y,text,ha=align,va="center",fontproperties=font,fontsize=size,color=color)
    # 外层循环画上下两种顺序，内层按A、B着色。left 记录下一段的起点。
    for t,y,order in [(a,3.64,"先放 A，再放 B"),(b,0.24,"先放 B，再放 A")]:
        label(4,y+1.17,order,align="left")
        left=0
        for term,color,name in [("C(A)",teal,"A 药"),("C(B)",blue,"B 药")]:
            v=t[term]
            ax.barh(y+.4,v,height=.85,left=left,color=color)
            label(left+v/2,y+.60,name,"white",16)
            label(left+v/2,y+.26,f"{v:,.2f}","white",18)
            left+=v
    # 用虚线连接同一条色带的两处边界，标明差值。
    for x in [x1,x2]:
        ax.plot([x,x],[1.12,3.57],color="#7b8792",linestyle="--",linewidth=1.6)
    ax.annotate("", xy=(x2,2.17),xytext=(x1,2.17),
                arrowprops=dict(arrowstyle="<->",lw=2.1,color="#a74812",shrinkA=0,shrinkB=0))
    label(max(x1,x2)+total*.035,2.17,f"相差 {abs(x1-x2):,.2f} 分钟²",color="#9b3f0c",size=18,align="left")
    return fig

# 直接运行此文件才读取命令行参数。由主脚本导入时使用传入的数据。
if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--save",type=Path,help="可选，给出另存的 PNG 路径")
    args=parser.parse_args()
    root = Path.cwd()
    if not (root / "数据/analgesic.csv").exists() and "__file__" in globals():
        root = Path(__file__).resolve().parents[1]
    pain = pd.read_csv(root / "数据/analgesic.csv")
    fields = pain.columns.tolist()
    fields
    sample = pain.head(6)
    sample
    fig = figure(pain)
    if args.save:
        fig.savefig(args.save,dpi=230,facecolor="white")
    else:
        plt.show()
