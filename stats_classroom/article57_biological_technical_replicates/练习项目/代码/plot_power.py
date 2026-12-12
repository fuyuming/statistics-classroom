"""重画统计课堂57图2。独立运行默认显示，--save 路径 可保存PNG。"""
import argparse
from pathlib import Path
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from plot_cage_feed import chinese_font


def plot_power(save_path=None, show=True):
    """按文章的假设计算两条功效曲线，横轴为每组笼数。"""
    font = chinese_font()
    n = np.arange(2, 33)
    df = 2 * n - 2
    alpha = 0.05
    target = 0.80
    sd = 0.25
    # 双侧拒绝域的正临界值，每个笼数使用自己的自由度。
    critical = stats.t.ppf(1 - alpha / 2, df)
    fig, ax = plt.subplots(figsize=(6.4, 4.85), dpi=190)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dce3eb", linewidth=.7)
    ax.axhline(target, color="#536377", linewidth=1.2, linestyle=(0, (4, 3)))
    for delta, color, marker in [(0.30, "#1169B3", "o"), (0.20, "#B84B25", "s")]:
        # 非中心t分布在两端拒绝域内的概率之和即该差异下的功效。
        ncp = delta / (sd * np.sqrt(2 / n))
        lower = stats.nct.cdf(-critical, df, ncp)
        upper = stats.nct.sf(critical, df, ncp)
        power = lower + upper
        first = np.flatnonzero(power >= target)[0]
        minimum = n[first]
        value = power[first]
        print(f"差异 {delta:.2f} g，首次达到目标：每组 {minimum} 笼，功效 {value:.7f}")
        ax.plot(n, power, color=color, lw=2.2, marker=marker, markersize=3.6,
                label=f"差异 {delta:.2f} g")
        ax.vlines(minimum, 0, value, color=color, alpha=.75, linestyle=":", lw=1.4)
        ax.scatter(minimum, value, color=color, marker=marker, edgecolor="white", s=94, zorder=5)
        x = minimum - 0.65 if delta == .30 else minimum
        y = .938 if delta == .30 else .676
        ax.text(x, y, f"{minimum} 笼", color=color, fontproperties=font, ha="center",
                va="center", fontsize=15, weight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.4))
    ax.set_ylim(0, 1.025)
    ax.set_xlim(1.5, 32.5)
    ax.set_xticks([2, 6, 12, 18, 22, 26, 32])
    ax.set_yticks(np.arange(0, 1.01, .2))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.tick_params(labelsize=13, length=3, color="#64748b", labelcolor="#23354a")
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#64748b")
    ax.set_xlabel("每组独立笼数", fontproperties=font, fontsize=15, labelpad=6)
    ax.set_ylabel("检验功效", fontproperties=font, fontsize=15, labelpad=4)
    legend_font = font.copy()
    legend_font.set_size(15)
    ax.legend(loc="upper center", bbox_to_anchor=(.48, 1.20), ncol=2, frameon=False,
              prop=legend_font, handletextpad=.5, columnspacing=1.6)
    fig.subplots_adjust(left=.202, right=.966, top=.851, bottom=.178)
    if save_path:
        path = Path(save_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(path, facecolor="white")
    if show and plt.get_backend().lower() != 'agg':
        plt.show()
    else:
        plt.close(fig)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", help="保存图2的PNG路径")
    parser.add_argument("--no-show", action="store_true")
    args = parser.parse_args()
    plot_power(args.save, not args.no_show)
