"""统计课堂60的两模型对照图。默认显示，命令行可用 --save 目录名 另存为 PNG。"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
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
    raise RuntimeError("没有找到可用的中文字体，请先安装 Noto Sans CJK SC。")


def plot_means(cell_mean, font):
    """左边只含两个主效应，右边加入交互项。两幅图共用同一纵轴。"""
    # 各组样本量相同。加性模型的预测均数等于行均数加列均数减总均数。
    row_mean = cell_mean.mean(axis=1)
    col_mean = cell_mean.mean(axis=0)
    grand_mean = cell_mean.to_numpy().mean()
    additive = np.add.outer(row_mean.to_numpy(), col_mean.to_numpy()) - grand_mean
    # 每种组合都有独立的均数时，拟合值就是该组合的样本均数。
    full = cell_mean.to_numpy()
    fig, axes = plt.subplots(1, 2, figsize=(8.0, 5.80), sharey=True)
    fig.subplots_adjust(left=.115, right=.967, bottom=.227, top=.757, wspace=.14)
    colors = ["#B74513", "#485EAA", "#007267"]
    markers = ["o", "s", "^"]
    for ax, values, title in zip(axes, [additive, full], ["不考虑交互作用", "考虑交互作用"]):
        ax.set(xlim=(-.19, 2.19), ylim=(60, 185))
        ax.set_yticks([60, 90, 120, 150, 180])
        ax.set_xticks(range(3), [f"{b:g}" for b in cell_mean.columns])
        ax.tick_params(length=0, labelsize=16, colors="#28455E", pad=6)
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color="#DDE6EE", lw=1)
        ax.set_axisbelow(True)
        ax.set_title(title, fontproperties=font, fontsize=19, color="#173551", pad=11)
        for i, a in enumerate(cell_mean.index):
            ax.plot(range(3), values[i], lw=2.7, color=colors[i],
                    marker=markers[i], markersize=10, markeredgewidth=1.1,
                    markeredgecolor="white", label=f"A = {a:g} mg")
        # 两个面板都用绿色三角的值减橙色圆点的值。下方是三个剂量差。
        for j, diff in enumerate(values[-1] - values[0]):
            ax.text(j, -.244, f"{diff:.2f}", transform=ax.get_xaxis_transform(),
                    ha="center", va="center", fontsize=14.7, fontweight="bold",
                    color="#075D57" if diff >= 0 else "#9F3926")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center",
               bbox_to_anchor=(.5,1.0), ncol=3, frameon=False, fontsize=16,
               handlelength=1.25, columnspacing=1.4, handletextpad=.35, labelcolor="linecolor")
    fig.text(.027,.503,"镇痛时间（分钟）",fontproperties=font,fontsize=15.5,
             rotation=90, ha="center", va="center",color="#25435B")
    fig.text(.049,.158,"B剂量",fontproperties=font,fontsize=13.8,ha="center",color="#25435B")
    fig.text(.048,.073,"差值",fontproperties=font,fontsize=14.3,ha="center",color="#075D57")
    return fig


def draw_all(cell_mean, save=None):
    fig = plot_means(cell_mean, chinese_font())
    if save is None:
        plt.show()
    else:
        save.mkdir(parents=True, exist_ok=True)
        fig.savefig(save / "图1.png", dpi=240, facecolor="white")
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="绘制第60篇的两个模型对照图")
    parser.add_argument("--save", type=Path)
    args = parser.parse_args()
    project = Path(__file__).resolve().parents[1]
    data = pd.read_csv(project / "数据" / "analgesic.csv")
    means = data.groupby(["A", "B"])["duration"].mean().unstack("B")
    draw_all(means, args.save)
