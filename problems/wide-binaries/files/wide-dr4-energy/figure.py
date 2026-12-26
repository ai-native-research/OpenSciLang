"""Rebuild the two panels from results.csv alone. No catalogue required.
CC BY 4.0. dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import math
from collections import Counter
from itertools import permutations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from cases import read
from matplotlib import pyplot as plt

INK = "#142f42"
MUTED = "#516475"
BLUE = "#286692"
RUST = "#af4c21"
GRAY = "#e1e7eb"


def frequencies(n):
    # Count the individual paths directly, independently of effects.csv.
    paths = [Counter() for _ in range(6)]
    for order in permutations(range(6)):
        mask = 0
        for k in order:
            next_mask = mask | 1 << k
            paths[k][n[next_mask] - n[mask]] += 1
            mask = next_mask
    return paths


def pack(d, ax):
    """Move circles vertically to avoid overlap while keeping x exact."""
    sx = ax.get_position().width * ax.figure.get_figwidth() * 72 / 116
    sy = ax.get_position().height * ax.figure.get_figheight() * 72 / 6
    placed = []
    for x, n in sorted(d.items(), key=lambda t: (-t[1], t[0])):
        size = n * 0.22
        r = math.sqrt(size) / 2
        choices = [0.0]
        for x0, y0, s in placed:
            h = (r + math.sqrt(s) / 2 + 1) ** 2 - ((x - x0) * sx) ** 2
            if h > 0:
                choices.extend([y0 + math.sqrt(h), y0 - math.sqrt(h)])
        for h in sorted(choices, key=abs):
            if all(
                math.hypot(h - y, (x - u) * sx) >= r + math.sqrt(s) / 2 + 0.99
                for u, y, s in placed
            ):
                placed.append((x, h, size))
                break
        else:
            raise ArithmeticError("packing")
    hi = max(h + math.sqrt(s) / 2 for _, h, s in placed)
    lo = min(h - math.sqrt(s) / 2 for _, h, s in placed)
    if hi - lo > 0.92 * sy:
        raise ValueError("row height")
    return [(x, (h - (hi + lo) / 2) / sy, s) for x, h, s in placed]


def plot(path, output):
    rows = read(path)
    total = [sum(r["states"][j] == "N" for r in rows) for j in range(64)]
    if len(rows) != 4762 or output.exists():
        raise ValueError("check results.csv and choose a fresh path")
    hist = frequencies(total)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": INK,
            "axes.labelcolor": MUTED,
            "xtick.color": MUTED,
            "ytick.color": INK,
        }
    )
    fig = plt.figure(figsize=(12.4, 5.1), facecolor="white")
    a = fig.add_axes([0.158, 0.225, 0.28, 0.554])
    b = fig.add_axes([0.62, 0.225, 0.313, 0.554])
    fig.text(
        0.035,
        0.916,
        "A    Pairs with no negative-energy solution",
        weight="bold",
        size=13,
    )
    fig.text(
        0.502,
        0.916,
        "B    Change when one input switches to DR4",
        weight="bold",
        size=13,
    )
    fig.text(0.035, 0.849, "Centres", color=MUTED, size=10)
    fig.text(0.1, 0.849, "Errors", color=MUTED, size=10)
    fig.text(0.158, 0.849, r"$|d_0|\leq5$", color=BLUE, weight="bold")
    fig.text(0.248, 0.849, r"$|d_0|>5$", color=RUST, weight="bold")
    fig.text(
        0.502, 0.849, "Circle area shows frequency across all 720 orders", color=MUTED
    )
    fig.text(0.958, 0.849, "Mean", ha="center", color=MUTED)
    for i, (j, idx) in enumerate(((0, 0), (7, 1), (56, 2), (63, 3))):
        gap = sum(r["states"][j] == "N" and r["gap5_grid"][idx] == "1" for r in rows)
        rest = total[j] - gap
        y = 3 - i
        a.text(
            -0.439,
            y,
            ("EDR3", "DR4")[j & 1],
            va="center",
            transform=a.get_yaxis_transform(),
        )
        a.text(
            -0.208,
            y,
            ("EDR3", "DR4")[j >> 5],
            va="center",
            transform=a.get_yaxis_transform(),
        )
        a.barh(y, rest, height=0.49, color=BLUE)
        a.barh(y, gap, height=0.49, left=rest, color=RUST)
        for x, count in ((rest / 2, rest), (rest + gap / 2, gap)):
            if count >= 10:
                a.text(
                    x, y, str(count), color="white", va="center", ha="center", size=9
                )
        if 0 < gap < 10:
            a.text(
                rest + gap / 2,
                y + 0.29,
                str(gap),
                ha="center",
                va="bottom",
                color=RUST,
                size=9,
            )
        a.text(total[j] + 1.7, y, str(total[j]), weight="bold", va="center", size=11)
    a.set(
        xlim=(0, 113),
        ylim=(-0.5, 3.5),
        yticks=[],
        xticks=range(0, 101, 20),
        xlabel="Excluded pairs out of 4,762",
    )
    a.set_axisbelow(True)
    a.grid(axis="x", color=GRAY, lw=0.7)
    b.axvline(0, lw=1, color=MUTED, zorder=0)
    labels = (
        "Sky position",
        "Parallax",
        "Proper motion",
        "Parallax error",
        "Motion errors",
        "Correlations",
    )
    for j, d in enumerate(hist):
        y = 5 - j
        c = INK if j < 3 else "#007461"
        avg = sum(x * weight for x, weight in d.items()) / 720
        pts = pack(d, b)
        b.axhline(y, color=GRAY, lw=0.45, zorder=0)
        b.scatter(
            [x for x, _, _ in pts],
            [y + v for _, v, _ in pts],
            s=[s for _, _, s in pts],
            color=c,
            ec="white",
            lw=0.35,
            alpha=0.95,
            zorder=2,
        )
        b.text(
            1.08,
            y,
            f"{avg:+.2f}".replace("-", "−") if avg else "0.00",
            transform=b.get_yaxis_transform(),
            ha="center",
            va="center",
            weight="bold",
            color=c,
        )
    b.set(
        ylim=(-0.5, 5.5),
        xlim=(-53, 63),
        yticks=range(5, -1, -1),
        yticklabels=labels,
        xticks=(-40, -20, 0, 20, 40, 60),
        xlabel="Net change in excluded pairs",
    )
    b.set_axisbelow(True)
    b.grid(axis="x", color=GRAY, lw=0.7)
    for ax in (a, b):
        ax.spines[:].set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color(GRAY)
        ax.tick_params(length=0, pad=7)
        ax.xaxis.labelpad = 8
    fig.text(
        0.035,
        0.045,
        r"EDR3 and DR4 AGIS   /   $R=5$   /   $\lambda=1.1$   /   $|\bar v_r|\leq 50$ km s$^{-1}$"
        r"      $d_0$ is the parallax difference divided by the quadrature sum of its two formal errors.",
        color=MUTED,
        fontsize=9,
    )
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("png", type=Path)
    args = p.parse_args()
    plot(args.results, args.png)
