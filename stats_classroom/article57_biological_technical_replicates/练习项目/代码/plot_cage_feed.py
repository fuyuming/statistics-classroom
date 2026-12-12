"""图1：各笼6个个体点与笼均值。默认显示；--save 路径可保存。
只从共享CSV绘图，不依赖前一步计算输出。UTF-8。
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D


def chinese_font():
    # 优先常见中文字体；macOS另检查系统字体文件。
    names = {font.name for font in font_manager.fontManager.ttflist}
    for name in ["PingFang SC", "Microsoft YaHei", "Noto Sans CJK SC", "SimHei"]:
        if name in names:
            return font_manager.FontProperties(family=name)
    for filename in ["/System/Library/Fonts/Hiragino Sans GB.ttc",
                     "/System/Library/Fonts/STHeiti Medium.ttc"]:
        if Path(filename).is_file():
            return font_manager.FontProperties(fname=filename)
    raise RuntimeError("请安装中文字体，例如Noto Sans CJK SC，再重新绘图。")


def plot_cages(data, save_path=None, show=True):
    """data为CSV读得的DataFrame；save_path为空时不写文件。"""
    font = chinese_font()
    fig, ax = plt.subplots(figsize=(6.2, 4.8), dpi=180)
    colors = {"普通饲料": "#2674c6", "添加剂饲料": "#d25a33"}
    # 固定错开6只小鼠，避开均数所在整数位置，重复读数也能看见。
    offsets = np.array([-0.38, -0.26, -0.14, 0.14, 0.26, 0.38])
    for number in range(1, 9):
        subset = data.loc[data.cage == f"C{number}"].sort_values("animal")
        if len(subset) != 6:
            raise ValueError("本图对应每笼6只的教学设计，请核对数据。")
        treatment = subset.treatment.iloc[0]
        ax.scatter(number + offsets, subset.weight_gain_g, s=29,
                   color=colors[treatment], edgecolor="white", linewidth=.4, zorder=3)
        ax.scatter(number, subset.weight_gain_g.mean(), marker="D", s=46,
                   color="#172533", edgecolor="white", linewidth=.5, zorder=4)
    ax.axvspan(.5, 4.5, color=colors["普通饲料"], alpha=.055, zorder=0)
    ax.axvspan(4.5, 8.5, color=colors["添加剂饲料"], alpha=.055, zorder=0)
    ax.axvline(4.5, color="#81909d", linewidth=.8, linestyle="--")
    ax.text(2.5, 3.77, "普通饲料", ha="center", fontproperties=font, fontsize=13, color=colors["普通饲料"])
    ax.text(6.5, 3.77, "添加剂饲料", ha="center", fontproperties=font, fontsize=13, color=colors["添加剂饲料"])
    handles = [Line2D([], [], marker="o", linestyle="None", color=colors["普通饲料"], markersize=5, label="普通组个体"),
               Line2D([], [], marker="o", linestyle="None", color=colors["添加剂饲料"], markersize=5, label="添加剂组个体"),
               Line2D([], [], marker="D", linestyle="None", color="#172533", markersize=6, label="笼均值")]
    legend_font = font.copy()
    legend_font.set_size(12)
    ax.legend(handles=handles, frameon=False, ncol=3, loc="upper left",
              bbox_to_anchor=(0, 1.16), prop=legend_font, handletextpad=.4, columnspacing=1.0)
    ax.set_xlim(.4, 8.6)
    ax.set_ylim(1.45, 3.95)
    ax.set_xticks(range(1, 9))
    ax.tick_params(labelsize=12)
    ax.set_xlabel("笼编号（每笼6只）", fontproperties=font, fontsize=14)
    ax.set_ylabel("7天体重增量（g）", fontproperties=font, fontsize=14)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dce3e9", linewidth=.6)
    fig.subplots_adjust(left=.15, right=.98, bottom=.16, top=.87)
    if save_path:
        output = Path(save_path)
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, facecolor="white")
        print(f"已保存：{output}")
    if show and plt.get_backend().lower() != "agg":
        plt.show()
    else:
        plt.close(fig)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", help="可选输出PNG路径")
    parser.add_argument("--no-show", action="store_true", help="只保存或验证，不显示窗口")
    args = parser.parse_args()
    project = Path(__file__).resolve().parents[1]
    data = pd.read_csv(project / "数据/cage_feed.csv")
    plot_cages(data, save_path=args.save, show=not args.no_show)
