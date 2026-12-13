"""统计课堂59配图。单独运行显示三幅图，命令行加 --save 输出目录 可另存为PNG。
图1左侧重现R的完全随机抽签，右侧按原始试件记录还原。图2和式（1）由出生体重CSV计算。文件编码 UTF-8。
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch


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


def schedule(crd, rcbd, font):
    """同一个字母在两种实验方案中使用同一种颜色。"""
    colors = {"A": ("#CCEFE6", "#066154"), "B": ("#D6E8FF", "#144B9E"),
              "C": ("#FFE6CC", "#9F4510"), "D": ("#EAE3FA", "#654094")}
    fig, ax = plt.subplots(figsize=(7.4, 5.6))
    ax.set(xlim=(-0.08, 9.74), ylim=(-0.12, 6.86))
    ax.axis("off")
    for i in range(5):
        center_y = 4.53 - i
        ax.text(4.83, center_y, f"第{i + 1}天", fontproperties=font,
                fontsize=15, ha="center", va="center", color="#384F68")
    for grid, x0, title in [(crd, 0.05, "完全随机设计"), (rcbd, 5.61, "随机区组设计")]:
        ax.text(x0 + 2, 6.35, title, fontproperties=font, fontsize=19,
                ha="center", va="center", color="#132E51")
        rule = "20件一起抽签" if x0 < 1 else "每天单独抽签"
        ax.text(x0 + 2, 5.63, rule, fontproperties=font, fontsize=15,
                ha="center", va="center", color="#425E76")
        for i, row in enumerate(grid):
            for j, label in enumerate(row):
                bg, fg = colors[label]
                x = x0 + j + 0.5
                y = 4.53 - i
                ax.add_patch(FancyBboxPatch((x-.435, y-.397), .87, .794,
                             boxstyle="round,pad=0,rounding_size=0.105",
                             edgecolor="none", facecolor=bg))
                ax.text(x, y, label, fontsize=19, color=fg, fontweight="bold",
                        ha="center", va="center")
        ax.add_patch(FancyBboxPatch((x0-.024, 4.037), 4.048, .986, fill=False,
                     boxstyle="round,pad=0,rounding_size=0.145",
                     edgecolor="#506B87", linewidth=1.35))
    return fig


def differences(wide, font):
    """一行一个区组。横坐标是B减A，竖虚线是十个差的平均数。"""
    diff = wide["B"] - wide["A"]
    avg = diff.mean()
    fig, ax = plt.subplots(figsize=(7.15, 5.4))
    ax.set(xlim=(-830, 290), ylim=(10.7, -.35))
    ax.set_yticks(range(1, 11))
    ax.set_xticks(np.arange(-800, 201, 200))
    ax.tick_params(axis="both", labelsize=14, length=0, pad=6, colors="#304963")
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#E1E9F1", linewidth=.85)
    ax.axvline(0, color="#566B7C", lw=1.3)
    ax.axvline(avg, ymax=.91, ls=(0, (4, 3)), color="#444CB1", lw=1.65, zorder=3)
    ax.text(avg, .04, f"平均差 {avg:.0f} g".replace("-", "−"), va="center",
            ha="center", color="#3944A0", fontproperties=font, fontsize=15,
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.text(-855, .05, "区组", va="center", ha="center", color="#304963",
            fontproperties=font, fontsize=14)
    for index, value in diff.items():
        color = "#00786D" if value < 0 else "#C0511A"
        ax.hlines(index, 0, value, color=color, lw=2.5, alpha=.47)
        ax.scatter(value, index, color=color, edgecolor="white",
                   linewidth=.8, s=110, zorder=4)
    ax.set_xlabel("区组内的出生体重差  B − A（g）", labelpad=12,
                  fontproperties=font, fontsize=16, color="#193C5B")
    return fig


def standard_error(wide):
    """只用于本文每个区组各一种处理一次的完整数据。"""
    n, k = wide.shape
    residuals = wide.sub(wide.mean(axis=1), axis=0) - wide.mean() + wide.values.mean()
    mse = (residuals ** 2).values.sum() / ((n - 1) * (k - 1))
    se = np.sqrt(2 * mse / n)
    fig, ax = plt.subplots(figsize=(6.35, 1.9))
    ax.axis("off")
    first = r"$\mathrm{SE}(\bar{Y}_{B}-\bar{Y}_{A})=\sqrt{\frac{\mathrm{MSE}}{%d}+\frac{\mathrm{MSE}}{%d}}$" % (n, n)
    second = r"$=\sqrt{\frac{2\times %.2f}{%d}}\ \approx\ %.2f\ \mathrm{g}$" % (mse, n, se)
    for y, line in [(.76, first), (.18, second)]:
        ax.text(.5, y, line, ha="center", va="center", fontsize=24,
                color="#1D344C", math_fontfamily="stix")
    return fig


def draw_all(crd, rcbd, wide, save=None):
    font = chinese_font()
    figures = {"图1": schedule(crd, rcbd, font),
               "图2": differences(wide, font),
               "式1_标准误": standard_error(wide)}
    if save is None:
        plt.show()
    else:
        save = Path(save)
        save.mkdir(parents=True, exist_ok=True)
        for label, fig in figures.items():
            fig.savefig(save / (label + ".png"), dpi=240, facecolor="white",
                        bbox_inches="tight", pad_inches=.09)
            plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--save", type=Path, help="保存PNG的文件夹，省略时显示图片")
    args = parser.parse_args()
    data = Path(__file__).resolve().parents[1] / "数据" / "birth_weight.csv"
    birth = pd.read_csv(data)
    wide = birth.pivot(index="block", columns="supplement", values="weight")
    crd = ["ADCA", "DCDB", "CDCB", "BABC", "AADB"]
    pieces = pd.read_csv(data.with_name("force.csv")).sort_values("plots")
    # 按原始记录的位置编号还原测试顺序，避免按字母重排已经抽好的签。
    rcbd = pieces["trt"].to_numpy().reshape(5, 4)
    draw_all(crd, rcbd, wide, args.save)
