"""Visual comparison of paired statistics, using pairs.csv only.
Matplotlib 3.11, NumPy 2.5. CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
from matplotlib import pyplot as plt

INK = "#162f44"
GREY = "#556a78"
BLUE = "#3069a1"
RUST = "#b24b15"
GRID = "#e1e8ec"
CUTOFF = 1.2


def clean(ax):
    ax.set_axisbelow(True)
    ax.grid(which="major", color=GRID, lw=0.6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(GREY)
    ax.tick_params(length=3, colors=GREY, pad=5)


def plot(path, output):
    if output.exists():
        raise FileExistsError(output)
    with path.open(encoding="ascii") as f:
        rows = list(csv.DictReader(f))
    before, after = np.array([[float(z[k]) for z in rows] for k in ("u_old", "u_new")])
    direct = np.array([z["stage"] == "direct" for z in rows])
    full = direct | ~direct
    high = before > CUTOFF
    new = after > CUTOFF
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titlecolor": INK,
            "axes.titlepad": 11,
            "axes.titlesize": 12,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "legend.frameon": False,
        }
    )
    fig = plt.figure(figsize=(12.7, 6.2))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.069,
        right=0.978,
        top=0.87,
        bottom=0.155,
        hspace=0.52,
        wspace=0.24,
        width_ratios=[1, 1.08],
    )
    a = fig.add_subplot(gs[:, 0])
    b = fig.add_subplot(gs[0, 1])
    c = fig.add_subplot(gs[1, 1])
    a.set_title("A    Same pairs, fixed EDR3 distance and mass")
    clean(a)
    a.set_aspect("equal", adjustable="box")
    a.set_xlabel("EDR3    $u$")
    a.set_ylabel("DR4    $u$   (after recovery)")
    ticks = [0, 0.6, 1.2, 1.8, 2.4]
    lim = 2.8
    if max(before.max(), after.max()) >= lim:
        raise ValueError("plot limit")
    a.set(xlim=(0, lim), ylim=(0, lim), xticks=ticks, yticks=ticks)
    a.plot([0, lim], [0, lim], color=GREY, lw=1, ls=(0, (4, 3)), zorder=1)
    a.axhline(CUTOFF, color=INK, lw=0.95, ls=":")
    a.axvline(CUTOFF, color=INK, lw=0.95, ls=":")
    for g, color, marker, label in (
        (direct, BLUE, "o", "Direct"),
        (~direct, RUST, "D", "Recovered"),
    ):
        a.scatter(
            before[g],
            after[g],
            s=9 if g is direct else 14,
            c=color,
            marker=marker,
            ec="none",
            alpha=0.43 if g is direct else 0.73,
            label=f"{label}  ($n$ = {sum(g):,})",
        )
    a.text(0.11, 2.15, f"{sum(new & ~high)} move above 1.2", color=INK, fontsize=10)
    a.text(1.66, 0.16, f"{sum(high & ~new)} move below", color=INK, fontsize=10)
    a.legend(
        loc="upper left",
        fontsize=9,
        markerscale=1.9,
        handletextpad=0.1,
        borderpad=0.28,
        labelspacing=0.5,
    )
    b.set_title("B    Pairs above $u=1.2$ by data availability")
    groups = [("Direct", direct), ("Recovered", ~direct), ("All", full)]
    b.spines[:].set_visible(False)
    b.tick_params(axis="y", length=0, labelcolor=INK)
    b.set_yticks([2, 1, 0], labels=[s for s, g in groups])
    b.set_xticks([])
    b.set(xlim=(0, 169), ylim=(-0.45, 2.49))
    for j, (text, ind, col) in enumerate([("EDR3", high, "#7f9bad"), ("DR4", new, INK)]):
        counts = [int(np.sum(ind & g)) for s, g in groups]
        ypos = np.arange(2, -1, -1) + (0.18 - j * 0.36)
        bars = b.barh(ypos, counts, color=col, height=0.285, label=text)
        b.bar_label(bars, labels=counts, padding=4, fontsize=9.5)
    b.legend(ncols=2, loc="upper right", columnspacing=1, handlelength=1.1, handletextpad=0.5)
    c.set_title("C    Change in the number above each threshold")
    clean(c)
    for g, col, label in ((direct, BLUE, "Direct"), (full, "#007566", "All")):
        x = np.unique(np.r_[before[g], after[g], 1.0, CUTOFF, np.sqrt(2), 2.0])
        x = x[(x >= 1) & (x <= 2)]
        y = np.searchsorted(np.sort(before[g]), x, "right") - np.searchsorted(
            np.sort(after[g]), x, "right"
        )
        c.step(x, y, where="post", color=col, lw=1.35, label=label)
        for t in (CUTOFF, np.sqrt(2)):
            d = y[x == t].item()
            c.plot(t, d, "o", markersize=5, mec="white", mew=0.7, color=col)
    c.set(xlim=(1, 2), ylim=(-34, 2), yticks=[-30, -20, -10, 0], xlabel="Threshold in $u$")
    c.set_ylabel("DR4 minus EDR3")
    c.set_xticks(
        [1, 1.2, np.sqrt(2), 1.6, 1.8, 2], labels=["1.0", "1.2", r"$\sqrt{2}$", "1.6", "1.8", "2.0"]
    )
    c.axhline(0, color=GREY, lw=0.75)
    c.legend(loc="lower right", ncols=2, handlelength=1.6, columnspacing=1.4)
    fig.text(0.066, 0.955, "Gaia wide binaries", weight="bold", fontsize=15, va="center")
    fig.text(
        0.255,
        0.955,
        "4,762 fixed EDR3 pairs   /   250–1,500 au   /   proper motions transported along the short arc",
        fontsize=11,
        va="center",
        color=GREY,
    )
    fig.text(
        0.069,
        0.034,
        "Recovery used motion data from non-single-star tables and, when needed, a new epoch match. "
        "The two releases share observations.",
        fontsize=9.6,
        color=GREY,
    )
    fig.savefig(output, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("pairs", type=Path)
    cli.add_argument("out", type=Path)
    a = cli.parse_args()
    plot(a.pairs, a.out)
