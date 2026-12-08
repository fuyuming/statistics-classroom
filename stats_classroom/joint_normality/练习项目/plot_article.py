"""从共享 model.csv 重画正文图1、图2和公式 PNG。"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
from matplotlib import font_manager as fm
import numpy as np


INK = "#163048"
MUTED = "#48667a"
BLUE = "#1976a7"
BROWN = "#a64f27"
EDGE = "#bbcbd5"
TICKS = [-4, -2, 0, 2, 4]


def _font_setup() -> tuple[str, bool]:
    """Return an available font and whether it supports the Chinese labels."""
    for name in ("Noto Sans CJK SC", "Microsoft YaHei", "Arial Unicode MS"):
        try:
            fm.findfont(fm.FontProperties(family=name), fallback_to_default=False)
            return name, True
        except ValueError:
            pass
    return "DejaVu Sans", False


def _style_joint(ax, y_label: str) -> None:
    ax.set(xlim=(-4, 4), ylim=(-4, 4), xticks=TICKS, yticks=TICKS,
           xlabel=r"$X$", ylabel=y_label, aspect="equal")
    ax.tick_params(length=0, labelcolor=MUTED, pad=5)
    ax.grid(color="#edf2f5", linewidth=0.8)
    for border in ax.spines.values():
        border.set_color(EDGE)


def _draw_histogram(ax, values: np.ndarray, color: str, bins: np.ndarray,
                    path: np.ndarray, density: np.ndarray,
                    horizontal: bool = False) -> None:
    counts, edges = np.histogram(values, bins=bins)
    heights = counts / (len(values) * np.diff(edges))
    if horizontal:
        ax.barh(edges[:-1], heights, height=np.diff(edges), align="edge",
                color=color, alpha=0.29, linewidth=0)
        ax.plot(density, path, color=color, lw=1.6)
        ax.set(ylim=(-4, 4), xlim=(0, 0.52))
    else:
        ax.bar(edges[:-1], heights, width=np.diff(edges), align="edge",
               color=color, alpha=0.29, linewidth=0)
        ax.plot(path, density, color=color, lw=1.6)
        ax.set(xlim=(-4, 4), ylim=(0, 0.52))
    ax.axis("off")


def plot_pairs(x, z, sign, rho: float = 0.8):
    """Return ``(figure1, figure2)`` for the article's paired examples.

    ``x``, ``z`` and ``sign`` are one-dimensional arrays.  The second panel
    uses ``V = rho*X + sqrt(1-rho**2)*Z``; thus changing ``rho`` changes the
    same points, the displayed covariance label, and the contour geometry.
    """
    import matplotlib.pyplot as plt
    font_name, has_cjk = _font_setup()
    with plt.rc_context({"font.family": font_name, "font.size": 15, "mathtext.fontset": "stix"}):
        return _draw_pairs(x, z, sign, rho, has_cjk)


def random_sign_sum_probabilities():
    """Fair-sign mixture for Figure 3, with probabilities in [0, 1]."""
    from scipy.stats import norm

    zero_probability = 0.5
    edges = np.arange(-8.0, 9.0, 1.0)
    continuous = (1 - zero_probability) * np.diff(norm.cdf(edges, scale=2))
    return edges, continuous, zero_probability


def plot_sum_distribution():
    """Return the teaching figure for the mixed distribution of ``X + Y``.

    Here ``X ~ N(0, 1)``, ``S`` is an independent fair sign, and ``Y = S*X``.
    Thus half the mass is an atom at zero and the other half is ``N(0, 4)``.
    The atom and the continuous probabilities deliberately use the same percent
    scale, while the latter are shown as unit-width interval probabilities.
    """
    import matplotlib.pyplot as plt

    font_name, has_cjk = _font_setup()
    with plt.rc_context({"font.family": font_name, "font.size": 15,
                         "mathtext.fontset": "stix"}):
        # Zero is a bin boundary, so the atom's needle cannot be confused with
        # the adjacent continuous bars.  A small gap keeps the two sides clear.
        edges, probabilities, zero_probability = random_sign_sum_probabilities()
        left = edges[:-1]
        percent = probabilities * 100.0
        zero_percent = zero_probability * 100.0

        fig = plt.figure(figsize=(8.6, 4.45), facecolor="white")
        ax = fig.add_axes([0.12, 0.18, 0.82, 0.70])
        ax.bar(left + 0.10, percent, width=0.80, align="edge",
               color=BLUE, alpha=0.78, edgecolor="white", linewidth=0.8,
               zorder=2)
        # The point mass is not a density: draw it as a needle and a filled dot.
        ax.vlines(0, 0, zero_percent, color=BROWN, linewidth=2.7, zorder=5)
        ax.scatter([0], [zero_percent], color=BROWN, s=45, zorder=6)
        ax.annotate("恰好等于 0：50%" if has_cjk else "exactly 0: 50%",
                    xy=(0, zero_percent), xytext=(0.55, zero_percent + 2.5), color=BROWN,
                    fontsize=19, ha="left", va="bottom",
                    arrowprops={"arrowstyle": "-", "color": BROWN,
                                "lw": 1.0}, zorder=7)
        ax.set_xlim(-8, 8)
        ax.set_ylim(0, 60)
        ax.set_xticks(np.arange(-8, 9, 2))
        ax.set_yticks([0, 10, 20, 30, 40, 50])
        ax.set_xlabel(r"$X+Y$ 的数值" if has_cjk else r"value of $X+Y$", fontsize=17)
        ax.set_ylabel("理论概率（%）" if has_cjk else "theoretical probability (%)", fontsize=17)
        ax.tick_params(length=0, labelcolor=MUTED, labelsize=15, pad=5)
        ax.grid(axis="y", color="#edf2f5", linewidth=0.8, zorder=0)
        for border in ax.spines.values():
            border.set_color(EDGE)
        ax.spines[["top", "right"]].set_visible(False)
        return fig


def plot_normal_combinations(x, z):
    """Draw three linear combinations of independent standard normals.

    The supplied ``x`` and ``z`` columns are the independent standard-normal
    draws in ``model.csv``.  Keeping the same axes on all three panels makes
    the change in theoretical variance visible without changing the visual
    scale between panels.
    """
    import matplotlib.pyplot as plt

    font_name, has_cjk = _font_setup()
    x, z = (np.asarray(a, dtype=float).ravel() for a in (x, z))
    if len(x) != len(z):
        raise ValueError("x 和 z 的长度必须相同")
    if len(x) == 0:
        raise ValueError("x 和 z 不能为空")

    combinations = (
        (x, r"$X$", r"$(a,b)=(1,0)$", r"$N(0,1)$"),
        (z, r"$Z$", r"$(a,b)=(0,1)$", r"$N(0,1)$"),
        (x + z, r"$X+Z$", r"$(a,b)=(1,1)$", r"$N(0,2)$"),
    )
    bins = np.linspace(-4, 4, 33)
    path = np.linspace(-4, 4, 501)
    with plt.rc_context({"font.family": font_name, "mathtext.fontset": "stix"}):
        fig = plt.figure(figsize=(6.6, 10.0), facecolor="white")
        # A common density scale is intentional: X+Z has the wider distribution,
        # so its lower peak is directly comparable with the two N(0,1) panels.
        for index, (values, variable, weights, theory) in enumerate(combinations):
            ax = fig.add_axes([0.16, 0.705 - index * 0.285, 0.76, 0.205])
            # Normalize against all rows, including any outside the plotted range.
            counts, edges = np.histogram(values, bins=bins)
            heights = counts / (len(values) * np.diff(edges))
            ax.bar(edges[:-1], heights, width=np.diff(edges), align="edge",
                   color=BLUE, alpha=0.30, edgecolor="white", linewidth=0.45)
            variance = 2.0 if index == 2 else 1.0
            density = np.exp(-path**2 / (2 * variance)) / np.sqrt(2 * np.pi * variance)
            ax.plot(path, density, color=BLUE, lw=2.0)
            ax.set_xlim(-4, 4)
            ax.set_ylim(0, 0.52)
            ax.set_xticks(TICKS)
            ax.set_yticks([0, 0.2, 0.4])
            ax.tick_params(length=0, labelcolor=MUTED, labelsize=13, pad=4)
            ax.grid(axis="y", color="#edf2f5", linewidth=0.8)
            for border in ax.spines.values():
                border.set_color(EDGE)
            ax.spines[["top", "right"]].set_visible(False)
            title = f"{variable}   {weights}   {theory}"
            ax.set_title(title, loc="left", color=INK, fontsize=18, pad=9)
            ax.set_ylabel("密度" if has_cjk else "density", color=MUTED, fontsize=14)
            if index == len(combinations) - 1:
                ax.set_xlabel("取值" if has_cjk else "value", color=MUTED, fontsize=14)
        return fig


def _draw_pairs(x, z, sign, rho, has_cjk):
    import matplotlib.pyplot as plt
    x, z, sign = (np.asarray(a, dtype=float).ravel() for a in (x, z, sign))
    if not (len(x) == len(z) == len(sign)):
        raise ValueError("x、z 和 sign 的长度必须相同")
    if not -1 < rho < 1:
        raise ValueError("rho 必须在 −1 与 1 之间")
    y = sign * x
    v = rho * x + np.sqrt(1 - rho**2) * z
    bins = np.linspace(-4, 4, 25)
    path = np.linspace(-4, 4, 401)
    density = np.exp(-path**2 / 2) / np.sqrt(2 * np.pi)

    fig1 = plt.figure(figsize=(8.6, 4.55), facecolor="white")
    direction = int(np.sign(rho)) + 1
    if has_cjk:
        titles1 = ("A　独立配对", "B　随机翻号")
        titles2 = ("A　独立", ("B　负相关", "B　零相关", "B　正相关")[direction])
        covariance = "总体协方差 "
    else:
        titles1 = ("A  independent", "B  random sign")
        titles2 = ("A  independent", ("B  negative correlation", "B  zero correlation", "B  positive correlation")[direction])
        covariance = "population covariance "
    for (left, title_left), outcome, label, title, color in zip(
            ((0.09, 0.07), (0.57, 0.55)), (z, y), (r"$Z$", r"$Y$"),
            titles1, (BLUE, BROWN)):
        fig1.text(title_left, 0.94, title, fontsize=21, color=INK, va="top")
        plot = fig1.add_axes([left, 0.16, 0.30, 0.567])
        _style_joint(plot, label)
        plot.scatter(x, outcome, s=8, alpha=0.37, c=color, linewidths=0, zorder=3)
        _draw_histogram(fig1.add_axes([left, 0.752, 0.30, 0.115]), x, color,
                        bins, path, density)
        _draw_histogram(fig1.add_axes([left + 0.315, 0.16, 0.070, 0.567]),
                        outcome, color, bins, path, density, horizontal=True)

    fig2 = plt.figure(figsize=(8.6, 4.45), facecolor="white")
    grid = np.linspace(-4, 4, 221)
    gx, gy = np.meshgrid(grid, grid)
    for left, out, label, panel_rho, title in (
            (0.09, z, r"$Z$", 0.0, titles2[0]),
            (0.57, v, r"$V$", rho, titles2[1])):
        fig2.text(left - 0.02, 0.95, title, fontsize=21, va="top", color=INK)
        fig2.text(left - 0.02, 0.86, covariance + f"{panel_rho:g}",
                  fontsize=16, va="top", color=MUTED)
        plot = fig2.add_axes([left, 0.155, 0.32, 0.62])
        _style_joint(plot, label)
        plot.scatter(x, out, c=BLUE, s=7, alpha=0.18, linewidths=0, zorder=2)
        denom = 1 - panel_rho**2
        relative_height = np.exp(-0.5 * (gx**2 - 2 * panel_rho * gx * gy + gy**2) / denom)
        plot.contour(gx, gy, relative_height, levels=(0.06, 0.25, 0.60),
                     linewidths=(1.2, 1.4, 1.6), colors=(BLUE,), zorder=3)
    return fig1, fig2


FORMULAS = [
    [r"aX+bY"],
    [r"X+Y=2X\quad(S=+1)", r"X+Y=0\qquad(S=-1)"],
    [r"V=0.8X+0.6Z"],
    [r"\mathrm{Var}(X+V)=\mathrm{Var}(X)+\mathrm{Var}(V)",
     r"\qquad+2\,\mathrm{Cov}(X,V)", r"\qquad=1+1+2\times0.8=3.6"],
    [r"T_6-T_3=(T_6-T_0)-(T_3-T_0)", r"\qquad =D_6-D_3"],
]


def _write_formulas(output_dir: Path) -> None:
    import matplotlib.pyplot as plt
    positions = []
    scale, css_font_size = 3, 17
    for number, lines in enumerate(FORMULAS, start=1):
        dpi = 96 * scale
        height = 0.32 * len(lines) + 0.13
        fig = plt.figure(figsize=(4.2, height), dpi=dpi, facecolor="white")
        nodes = [fig.text(0.04, (height - 0.065 - 0.32 * (i + 0.5)) / height,
                          f"${line}$", va="center",
                          fontsize=css_font_size * 72 / 96, color=INK)
                 for i, line in enumerate(lines)]
        fig.canvas.draw()
        right = max(node.get_window_extent(fig.canvas.get_renderer()).x1 for node in nodes)
        width = (right + 12 * scale) / dpi
        from matplotlib.transforms import Bbox
        fig.savefig(output_dir / f"式{number}.png", dpi=dpi,
                    bbox_inches=Bbox.from_bounds(0, 0, width, height), facecolor="white")
        positions.append({"file": f"式{number}.png", "css_width": round(width * 96), "math": lines})
        plt.close(fig)
    (output_dir / "公式显示参数.json").write_text(
        json.dumps(positions, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("生成配图"))
    parser.add_argument("--data", type=Path,
                        default=Path(__file__).resolve().parent / "数据" / "model.csv")
    args = parser.parse_args(argv)
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    font_name, has_cjk = _font_setup()
    plt.rcParams.update({"font.family": font_name, "font.size": 15,
                         "mathtext.fontset": "stix"})
    args.output_dir.mkdir(parents=True, exist_ok=True)
    model = np.genfromtxt(args.data, delimiter=",", names=True)
    fig1, fig4 = plot_pairs(model["x"], model["z"], model["sign"])
    fig2 = plot_normal_combinations(model["x"], model["z"])
    fig3 = plot_sum_distribution()
    fig1.savefig(args.output_dir / "图1.png", dpi=240, facecolor="white")
    fig2.savefig(args.output_dir / "图2.png", dpi=240, facecolor="white",
                 bbox_inches="tight", pad_inches=0.16)
    fig3.savefig(args.output_dir / "图3.png", dpi=240, facecolor="white")
    fig4.savefig(args.output_dir / "图4.png", dpi=240, facecolor="white")
    plt.close(fig1)
    plt.close(fig2)
    plt.close(fig3)
    plt.close(fig4)
    _write_formulas(args.output_dir)
    (args.output_dir / "绘图参数.json").write_text(
        json.dumps({"font": font_name, "chinese_labels": has_cjk, "rho": 0.8},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
