"""Draw the two controls from derived tables. CC BY 4.0,
dainuofei with OpenAI Codex (GPT-6). Credit: ESA, Gaia DPAC.
"""

import argparse
from math import asinh
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator
from summary import index, load

INK = "#152b3d"
DARK = "#334966"
MUTED = "#596979"
GRID = "#dfe6e9"
TEAL = "#087a75"
BLUE = "#3257a0"
FIRE = "#b44628"
LIME = "#e2f1ef"


def setup(ax, n):
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, lw=0.7)
    ax.set_yticks([])
    ax.spines[["left", "top", "right"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0, pad=6, colors=DARK, labelsize=9)
    for y in range(n - 1):
        ax.axhline(y + 0.5, lw=0.7, color=GRID, zorder=-2)


def tag(ax, y, s):
    ax.text(
        -0.023,
        y,
        s,
        transform=ax.get_yaxis_transform(),
        color=INK,
        fontsize=10,
        va="center",
        ha="right",
        family="monospace",
    )


def key(ax, values):
    h = [
        Line2D(
            [],
            [],
            marker=m,
            ms=6,
            lw=w,
            color=c,
            label=v,
            markerfacecolor="white" if m == "o" else c,
            markeredgewidth=1.4,
        )
        for v, c, m, w in values
    ]
    ax.legend(
        handles=h,
        ncol=len(h),
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(-0.02, 1.012),
        fontsize=9,
        labelcolor=INK,
        columnspacing=1.3,
        handlelength=1.6,
        borderaxespad=0,
        handletextpad=0.5,
    )


def contrasts(ax, folder):
    release = index(load(folder, "both_releases"))
    pairs = index(load(folder, "differential"))
    both = [j for j, t in release.items() if t["dr3"] == t["single"] == "D"]
    fresh = [
        j
        for j, r in pairs.items()
        if r["both_single"] == "0"
        and abs(float(r["delta4single"])) > float(r["half4single"]) + float(r["Dmax"])
    ]
    names = sorted(set(both) - set(fresh), key=int) + sorted(fresh, key=int, reverse=True)
    setup(ax, len(names))
    ticks = [-50, -15, -5, -1, 0, 1, 5, 15, 50]
    ax.set_xlim(-asinh(65), asinh(65))
    ax.set_xticks([asinh(t) for t in ticks], [str(t).replace("-", "−") for t in ticks])
    ax.axvspan(-asinh(1), asinh(1), color=LIME, zorder=-3)
    for s in (-1, 1):
        ax.axvline(asinh(s), color=TEAL, lw=0.9)
    ax.axvline(0, color=MUTED, lw=0.7, ls="--")
    for k, j in enumerate(names):
        y = len(names) - k - 1
        tag(ax, y, j)
        t = pairs[j]
        cap = float(t["Dmax"])
        groups = []
        if j in release:
            groups.append((release[j], "3", BLUE, "o"))
        groups.append((t, "4single", FIRE, "s"))
        if t["both_single"] == "0":
            groups.append((t, "4", TEAL, "D"))
        for step, (row, suffix, col, mark) in enumerate(groups):
            value = float(row["delta" + suffix])
            width = float(row["half" + suffix])
            u, v, w = [asinh(z / cap) for z in (value - width, value, value + width)]
            level = y + 0.25 * ((len(groups) - 1) / 2 - step)
            ax.plot([u, w], [level] * 2, lw=1.85, color=col, marker="|", mew=1, ms=6)
            ax.plot(
                v,
                level,
                marker=mark,
                ms=5.1,
                color=col,
                markeredgewidth=1.3,
                markerfacecolor="white" if mark == "o" else col,
            )
    key(ax, [("DR3", BLUE, "o", 2), ("DR4 single", FIRE, "s", 2), ("DR4 with SB1 fit", TEAL, "D", 2)])
    ax.set_xlabel(r"$(v_2-v_1)/D_{\rm max}$   (asinh spacing)", color=INK, labelpad=9)


def separations(ax, folder):
    t = [j for j in load(folder, "seven") if j["era"] == "EDR3"]
    t.sort(key=lambda z: int(z["upper_au"]))
    setup(ax, len(t))
    ax.set_xscale("log")
    ax.set_xlim(220, 7e5)
    ticks = [300, 1000, 3000, 10000, 30000, 100000, 300000]
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticks(ticks, ["300", "1k", "3k", "10k", "30k", "100k", "300k"])
    for i, row in enumerate(t):
        y = len(t) - 1 - i
        tag(ax, y, row["row1"])
        z, r, w = (float(row[k]) for k in ("near_au", "upper_au", "old_r_au"))
        ax.plot([r, w], [y, y], color="#acb6c1", lw=1.6, ls=(0, (3, 2)))
        ax.plot(z, y, marker="D", color=TEAL, ms=5)
        ax.plot(r, y, marker="|", color=FIRE, ms=18, mew=2)
        ax.plot(w, y, marker="o", color=BLUE, mfc="white", ms=6, mew=1.6)
        ax.text(r, y + 0.2, f"{int(r):,}", ha="center", va="bottom", fontsize=9, color=FIRE)
    key(ax, [("With RVs", TEAL, "D", 0), ("Upper bound", FIRE, "|", 0), ("Before RVs", BLUE, "o", 0)])
    ax.set_xlabel("Three-dimensional separation in au  (log scale)", color=INK, labelpad=9)


def draw(folder, target):
    if target.exists():
        raise FileExistsError(target)
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "text.color": INK, "font.size": 10, "axes.unicode_minus": True}
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 6.25))
    fig.subplots_adjust(top=0.794, bottom=0.20, left=0.102, right=0.973, wspace=0.34)
    for ax, title, subtitle in [
        (a, "A   Which velocity is used?", "Binding requires a value inside the shaded band."),
        (b, "B   How far apart can the stars be?", "Each circle and diamond is a feasible example."),
    ]:
        x = ax.get_position().x0 - 0.069
        fig.text(x, 0.942, title, fontsize=14, fontweight="bold")
        fig.text(x, 0.897, subtitle, color=MUTED, fontsize=10)
    contrasts(a, folder)
    separations(b, folder)
    fig.text(
        0.033,
        0.047,
        "Original catalogue row numbers  ·  EDR3 astrometry  ·  k = 3, b = 0.5 km/s per star",
        color=MUTED,
        fontsize=9,
    )
    fig.text(0.97, 0.047, "Gaia DR3 / DR4   ·   ESA, Gaia DPAC", color=MUTED, fontsize=9, ha="right")
    fig.savefig(target, dpi=170, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    draw(args.folder, args.target)
