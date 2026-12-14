"""统计课堂61的图1。安装 pandas、statsmodels 和 matplotlib 后直接运行。"""
from pathlib import Path
import argparse
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
from matplotlib import font_manager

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

def figure(data):
    # 和正文一样，只让第1区组中A的记录缺失。保留第4区组的3300 g。
    missing = (data["block"] == 1) & (data["supplement"] == "A")
    data = data.loc[~missing].copy()
    # 每次按相同的名称取平方和。两条图带都把补充剂画在左边，便于比较。
    first = smf.ols("weight ~ C(supplement) + C(block)", data).fit()
    last = smf.ols("weight ~ C(block) + C(supplement)", data).fit()
    a, b = [sm.stats.anova_lm(model, typ=1)["sum_sq"] for model in [first, last]]
    total = max(t["C(supplement)"] + t["C(block)"] for t in [a,b])
    x1, x2 = a["C(supplement)"], b["C(supplement)"]
    fig, ax = plt.subplots(figsize=(7.6,4.62))
    fig.subplots_adjust(left=.02,right=.98,top=.99,bottom=.01)
    ax.axis("off")
    ax.set(xlim=(0,total),ylim=(0,5.12))
    font = chinese_font()
    navy, teal, blue = "#173750", "#006f65", "#36558c"
    def label(x,y,text,color=navy,size=19,align="center"):
        ax.text(x,y,text,ha=align,va="center",fontproperties=font,fontsize=size,color=color)
    for t,y,order in [(a,3.64,"先放补充剂，再放区组"),(b,0.24,"先放区组，再放补充剂")]:
        label(4,y+1.17,order,align="left")
        left=0
        for term,color,name in [("C(supplement)",teal,"补充剂"),("C(block)",blue,"区组")]:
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
    label(max(x1,x2)+total*.035,2.17,f"相差 {abs(x1-x2):,.2f} g²",color="#9b3f0c",size=18,align="left")
    return fig

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--save",type=Path,help="可选，给出另存的 PNG 路径")
    args=parser.parse_args()
    src=Path(__file__).resolve().parents[1]/"数据"/"birth_weight.csv"
    fig=figure(pd.read_csv(src))
    if args.save:
        fig.savefig(args.save,dpi=230,facecolor="white")
    else:
        plt.show()
