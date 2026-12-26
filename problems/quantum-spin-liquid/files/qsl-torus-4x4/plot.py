"""Plot the certified piecewise linear data. Requires Matplotlib and NumPy.
Usage: python -B plot.py output.png. dainuofei, CC BY 4.0.
"""

import sys
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def u(g):
    return g / (1 + g)


def main(out):
    base = Path(__file__).resolve().parent
    x, s, t = np.loadtxt(base / "curves.csv", delimiter=",", skiprows=1, unpack=True)
    navy, blue, rust = "#182D43", "#175DA2", "#B34B1D"
    muted, line = "#536579", "#C7D2D9"
    mpl.rcParams.update(
        {
            "text.color": navy,
            "font.size": 11,
            "axes.labelcolor": navy,
            "axes.edgecolor": line,
            "xtick.color": muted,
            "ytick.color": muted,
            "font.family": "DejaVu Sans",
            "mathtext.fontset": "dejavusans",
        }
    )
    fig, axs = plt.subplots(1, 2, figsize=(12.4, 5.0), dpi=155)
    fig.subplots_adjust(left=0.075, bottom=0.16, right=0.975, top=0.82, wspace=0.18)
    for ax in axs:
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=0.75, color="#DFE6EB")
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=3, width=0.7, pad=5, labelsize=10)
        ax.axvspan(
            u(0.407801257485434), u(1.246755278369666), color="#E7F1F8", alpha=0.75, lw=0, zorder=-2
        )
        ax.plot(x, s, lw=2.3, color=blue, label="Excited singlet")
        ax.plot(x, t, lw=2.3, color=rust, ls=(0, (5, 2)), label="Triplet")
        ax.set_xlabel(r"$u=g/(1+g)$", labelpad=7)
    a, b = axs
    a.set(xlim=(0, 1), ylim=(0, 3.08))
    a.set_ylabel(r"Normalized gap  $(E-E_0)/(1+g)$", labelpad=9)
    a.set_title("Full coupling range", loc="left", weight="bold", pad=19, fontsize=14)
    b.set_title("Detail near the minimum", loc="left", weight="bold", pad=19, fontsize=14)
    b.set(xlim=(0.265, 0.485), ylim=(0, 0.845))
    b.set_xticks([0.28, 0.32, 0.36, 0.40, 0.44, 0.48])
    a.legend(loc="upper right", frameon=False, fontsize=10)
    a.text(0.422, 2.23, "Singlet\nlower", color=blue, ha="center", weight="bold")
    for g, label, lift, offset in [
        (0.407801257485434, "0.40780", 0.90, -0.176),
        (1.246755278369666, "1.24676", 1.30, 0.065),
    ]:
        xx = u(g)
        y = np.interp(xx, x, s)
        a.scatter(xx, y, s=38, color=navy, edgecolor="white", zorder=5)
        a.annotate(
            "$g=" + label + "$",
            (xx, y),
            (xx + offset, lift),
            fontsize=10,
            ha="center",
            arrowprops={"arrowstyle": "-", "color": muted, "lw": 0.9},
        )
    cusp = u(0.555605408957807)
    b.scatter(cusp, np.interp(cusp, x, t), color=rust, s=38, zorder=5, edgecolor="white")
    b.annotate(
        "Triplet momentum changes\n" + r"$g=0.55561$",
        (cusp, np.interp(cusp, x, t)),
        (0.401, 0.725),
        ha="center",
        fontsize=10,
        color=rust,
        arrowprops={"arrowstyle": "-", "color": rust, "lw": 0.9},
    )
    b.text(0.297, 0.567, r"$(\pi,\pi)$", color=rust, fontsize=10)
    b.text(0.420, 0.473, r"$(0,\pi),\,(\pi,0)$", color=rust, fontsize=10)
    for g, yy in [(0.50, 0.21262286036770), (0.55, 0.11204111865482)]:
        b.scatter(u(g), yy, marker="o", s=40, color=blue, edgecolor="white", zorder=5)
        b.text(
            u(g) - 0.006, yy - 0.017, f"$g={g:.2f}$", ha="right", va="top", fontsize=10, color=blue
        )
    xmin, ymin = u(0.66912156339724), 0.04177858527292
    b.scatter(xmin, ymin, color=navy, marker="o", s=50, edgecolor="white", zorder=5)
    b.annotate(
        "Minimum 0.041779\n" + r"$g=0.66912$",
        (xmin, ymin),
        (0.389, 0.25),
        fontsize=10,
        ha="center",
        weight="normal",
        arrowprops={"arrowstyle": "-", "color": muted},
    )
    fig.savefig(out, dpi=155, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1])
