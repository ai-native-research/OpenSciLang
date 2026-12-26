"""Plot age and beta interpolation choices. Local IOP file and Chinese font.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
from choices import COARSE, FINE, linear, read
from matplotlib import font_manager
from matplotlib import pyplot as plt
from matplotlib.ticker import FormatStrFormatter

NAVY, GRAY = "#142e44", "#4f6274"
TEAL, RED = "#006f70", "#b04724"
LINE = "#d5e1e6"


def plot(table, font):
    font_manager.fontManager.addfont(font)
    family = font_manager.FontProperties(fname=font).get_name()
    mpl.rcParams.update(
        {
            "font.family": [family, "DejaVu Sans"],
            "font.weight": 300,
            "axes.titleweight": 300,
            "axes.labelweight": 300,
            "font.size": 11.5,
            "text.color": NAVY,
            "axes.titlecolor": NAVY,
            "axes.labelcolor": GRAY,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": LINE,
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "legend.frameon": False,
            "mathtext.fontset": "dejavusans",
            "axes.titlepad": 12,
        }
    )
    rows, _ = read(table)
    ids = (624, 625, 626, 627, 628, 629, 630, 631)
    t = {i: rows[i][0] / 10**9 for i in ids}
    b = {i: rows[i][1] / 10**6 for i in ids}
    fig = plt.figure(figsize=(12.4, 6.5))
    fig.text(0.066, 0.91, "同一个印出年龄，两个重力昏暗指数", fontsize=21)
    fig.text(
        0.067,
        0.846,
        r"初始质量 $1.5\,M_\odot$。从第 624 行出发，比较直连 625 和经 626–629 到达 630 的两条折线。两者最后都接到 631。",
        color=GRAY,
        fontsize=11.7,
    )

    def panel(left, width, name, marks):
        a = fig.add_axes([left, 0.263, width, 0.448])
        a.set_title(name, loc="left", fontsize=13.8)
        a.grid(axis="y", color=LINE, lw=0.8)
        a.set_xlim(2.04, 2.365)
        a.set_xticks([2.05, 2.10, 2.15, 2.20, 2.25, 2.30, 2.35])
        a.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        a.set_xlabel("刊表年龄（十亿年）", labelpad=7)
        a.set_yticks(marks)
        a.set_axisbelow(True)
        return a

    ax = panel(0.073, 0.408, r"A    逐行重建的 $\beta$", [0.306, 0.310, 0.314, 0.318, 0.322])
    ax.set_ylim(0.3044, 0.3249)
    ax.axvline(t[625], color="#92a4af", lw=0.95, ls=":")
    for seq, color, ls, label, shape in (
        (FINE, TEAL, "-", "经 626–630", "o"),
        (COARSE, RED, "--", "经 625", "D"),
    ):
        ax.plot([t[i] for i in seq], [b[i] for i in seq], ls, color=color, label=label, lw=2)
        for i in seq:
            if i in (624, 631) and color == RED:
                continue
            dot = NAVY if i in (624, 631) else color
            ax.scatter(t[i], b[i], s=45, color=dot, marker=shape, edgecolor="white", zorder=4)
    for i, dx, dy in [
        (624, 0, -15),
        (625, 14, 7),
        (626, 8, -20),
        (627, -29, 4),
        (628, 0, 9),
        (629, -6, 10),
        (630, -17, -12),
        (631, -40, 5),
    ]:
        ax.annotate(
            str(i),
            (t[i], b[i]),
            xytext=(dx, dy),
            textcoords="offset points",
            ha="center",
            fontsize=10,
            color=RED if i == 625 else NAVY,
        )
    ax.legend(loc="lower center", ncols=2, bbox_to_anchor=(0.54, -0.36), fontsize=10.8)
    ax = panel(0.561, 0.402, r"B    两条折线的差（五步减一步，$10^{-3}$）", [-2, 0, 2, 4, 6])
    ax.set_ylim(-3.7, 7.35)
    xx = [t[i] for i in FINE]
    diffs = [(rows[i][1] - linear(COARSE, rows, rows[i][0])) / 1000 for i in FINE]
    y = [float(v) for v in diffs]
    ax.axhline(0, color=GRAY, lw=1)
    for mult, color in [(1, TEAL), (-1, RED)]:
        ax.fill_between(
            xx, 0, y, where=[mult * d >= 0 for d in y], interpolate=True, color=color, alpha=0.14
        )
    ax.plot(xx, y, color=NAVY, lw=1.8)
    ax.scatter(xx, y, s=44, c=[TEAL if v >= 0 else RED for v in y], edgecolor="white", zorder=4)
    for i, dx, dy in [(628, -4, 10), (630, -46, -2)]:
        j = FINE.index(i)
        ax.annotate(
            f"{i}   {y[j]:+.3f}",
            (xx[j], y[j]),
            xytext=(dx, dy),
            textcoords="offset points",
            color=TEAL if y[j] > 0 else RED,
            ha="center",
            fontsize=11,
        )
    ax.text(
        0.5,
        -0.291,
        "最大差在 628，超过同龄两行之差的两倍。",
        transform=ax.transAxes,
        color=GRAY,
        fontsize=10.7,
        ha="center",
    )
    fig.text(
        0.066,
        0.048,
        "取值来自 Claret 与 Torres（2025）机读表 1 revision1。行号含 22 行表头。线段仅用于比较插值选择。",
        fontsize=10.5,
        color=GRAY,
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path)
    p.add_argument("font", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--dpi", type=int, default=152)
    args = p.parse_args()
    figure = plot(args.table, args.font)
    with args.out.open("xb") as file:
        figure.savefig(file, dpi=args.dpi, facecolor="white", format="png")
