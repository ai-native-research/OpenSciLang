"""Two uses of a scale factor, from the verified event order only.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from cases import HERE
from figure import BLUE, GRAY, INK, MUTED, RUST
from matplotlib import pyplot as plt
from thresholds import BASE, read_events


def plot(output):
    if output.exists():
        raise FileExistsError(output)
    events = read_events(HERE)
    x = [1.0]
    a = [50]
    e = [35]
    for r in events:
        x.append((r["lo"] + r["hi"]) / (2 * BASE))
        a.append(a[-1] - (r["release"] == "AGIS"))
        e.append(e[-1] - (r["release"] == "EDR3"))
    for s, last in ((x, 1.6), (a, a[-1]), (e, e[-1])):
        s.append(last)
    delta = [i - j for i, j in zip(a, e, strict=True)]
    lower = [i - e[0] for i in a]
    upper = [a[0] - i for i in e]

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": MUTED,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
        }
    )
    fig = plt.figure(figsize=(12.4, 4.9), facecolor="white")
    left = fig.add_axes([0.075, 0.25, 0.366, 0.53])
    right = fig.add_axes([0.564, 0.25, 0.366, 0.53])
    fig.text(0.035, 0.908, "A   Pairs with no solution", weight="bold", size=13)
    fig.text(0.524, 0.908, "B   Difference in counts  (DR4 AGIS − EDR3)", weight="bold", size=13)
    fig.text(0.035, 0.837, "Same multiplier for all stars and both releases", color=MUTED)
    fig.text(0.524, 0.837, "Each pair keeps its multiplier across releases", color=MUTED)
    for ax in (left, right):
        ax.set_xlim(1, 1.6)
        ax.set_xticks([1 + i * 0.1 for i in range(7)])
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRAY, lw=0.8)
        ax.tick_params(length=0, pad=7)
        for spine in ax.spines.values():
            spine.set_visible(False)
    left.set_ylim(20, 52)
    left.set_yticks([20, 25, 30, 35, 40, 45, 50])
    left.set_xlabel(r"Common multiplier $h$", labelpad=9)
    for y, color, text in ((a, RUST, "DR4 AGIS"), (e, BLUE, "EDR3")):
        left.step(x, y, where="post", lw=2.1, color=color)
        left.text(1.61, y[-1], str(y[-1]), color=color, weight="bold", va="center")
        left.text(1.31, y[0] - 7, text, color=color, weight="bold", ha="left", va="bottom")
    right.set_ylim(-5, 30)
    right.set_yticks([-5, 0, 5, 10, 15, 20, 25, 30])
    right.set_xlabel(r"Maximum allowed multiplier $H$", labelpad=9)
    right.fill_between(x, lower, upper, step="post", facecolor="#d9ece9")
    right.axhline(0, lw=1, color=MUTED, ls=(0, (4, 3)))
    color = "#007d6e"
    for series in (upper, lower):
        right.step(x, series, where="post", color=color, lw=1.5)
    right.step(x, delta, where="post", color=INK, lw=2.2)
    for series, c in ((upper, color), (lower, color), (delta, INK)):
        right.text(
            1.61,
            series[-1],
            str(series[-1]).replace("-", "−"),
            weight="bold",
            color=c,
            va="center",
        )
    right.text(1.25, 18.1, r"All pairs at $H$", color=INK, weight="bold")
    right.text(1.245, 7.4, r"Pair-specific range, $1\leq h\leq H$", weight="bold", color=color)
    fig.text(
        0.035,
        0.05,
        "4,762 fixed pairs   /   Astrometric standard errors scaled together within each pair. Flux errors stay fixed.",
        color=MUTED,
        size=9.7,
    )
    fig.savefig(output, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    plot(cli.parse_args().output)
