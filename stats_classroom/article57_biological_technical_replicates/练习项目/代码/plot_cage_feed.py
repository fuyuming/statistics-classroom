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
    fig, ax = plt.subplots(figsize=(6.5, 4.85), dpi=200)
    # 横轴每列代表一笼。两种饲料分居左右，每一笼用自己的颜色。
    cage_colors = ["#2371BD", "#008B82", "#6652B4", "#147EAB",
                   "#CE5B20", "#BA3861", "#AD770D", "#B04130"]
    # 固定横向错开的位置，给中央的笼均值留出空间。增重值保持原样。
    offsets = np.array([-0.30, -0.185, -0.16, 0.055, 0.165, 0.325])
    for number in range(1, 9):
        subset = data.loc[data.cage == f"C{number}"].sort_values("animal")
        if len(subset) != 6:
            raise ValueError("本图对应每笼6只的教学设计，请核对数据。")
        group = "普通饲料" if number <= 4 else "添加剂饲料"
        if not subset.treatment.eq(group).all():
            raise ValueError("请核对饲料与笼号的对应关系。")
        color = cage_colors[number - 1]
        gains = subset.weight_gain_g
        ax.scatter(number + offsets, gains, s=32, color=color, marker="o",
                   edgecolors="white", linewidths=0.4, zorder=3)
        ax.scatter(number, gains.mean(), s=68, color=color, marker="D",
                   edgecolors="white", linewidths=0.85, zorder=4)

    ax.axvspan(0.5, 4.5, color="#F3F8FC", zorder=0)
    ax.axvspan(4.5, 8.5, color="#FCF6F1", zorder=0)
    for x in (1.5, 2.5, 3.5, 5.5, 6.5, 7.5):
        ax.axvline(x, color="#D9E1E7", linewidth=0.55, zorder=1)
    ax.axvline(4.5, color="#8798AA", linestyle="--", linewidth=0.9, zorder=2)
    ax.text(2.5, 3.78, "普通饲料", ha="center", va="center",
            fontproperties=font, fontsize=14, color="#204F7D")
    ax.text(6.5, 3.78, "添加剂饲料", ha="center", va="center",
            fontproperties=font, fontsize=14, color="#9F4A25")
    handles = [Line2D([], [], marker="o", linestyle="None", color="#405369",
                      markersize=5.6, label="单只小鼠增重"),
               Line2D([], [], marker="D", linestyle="None", color="#405369",
                      markersize=7.0, label="笼均值")]
    legend_font = font.copy()
    legend_font.set_size(12)
    ax.legend(handles=handles, frameon=False, ncol=2, loc="upper center",
              bbox_to_anchor=(0.5, 1.16), prop=legend_font, handletextpad=.25,
              columnspacing=1.6, labelcolor="#23374C")
    ax.set_xlim(.5, 8.5)
    ax.set_ylim(1.45, 3.96)
    ax.set_xticks(range(1, 9))
    ax.set_yticks([1.5, 2.0, 2.5, 3.0, 3.5])
    ax.tick_params(labelsize=12, length=0, pad=6, colors="#293D50")
    ax.set_xlabel("笼编号（每笼6只）", fontproperties=font, fontsize=14, labelpad=5, color="#203548")
    ax.set_ylabel("7天体重增量（g）", fontproperties=font, fontsize=14, labelpad=4, color="#203548")
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#94A6B3")
    ax.grid(axis="y", color="#D0DCE6", linewidth=.55, zorder=0)
    fig.subplots_adjust(left=.146, right=.987, bottom=.17, top=.865)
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
