"""Generate the numerical summary plot from the output tables only.

Usage: python -B figure.py OUTPUT
dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import csv
from pathlib import Path
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

INK, BLUE, OCHRE = "#142f43", "#006c83", "#ad4524"
FAINT, SOFT = "#e5eaef", "#b6dfe1"


def plot(out):
    def load(key):
        with (out / (key + ".csv")).open() as f:
            return list(csv.DictReader(f))

    def col(table, key):
        return np.array([float(row[key]) for row in table])

    obs = load("observed")
    pred = [r for r in load("predictions") if r["model"] == "thermal"]
    single = [r for r in pred if r["tests"] == "1"]
    joint = [r for r in pred if r["tests"] == "6"]
    mass = [r for r in load("mass_window") if r["tests"] == "6"]
    labels = [r["bin_au"].replace("-", "–") for r in obs]
    y = np.array([2, 1, 0])
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titleweight": "bold",
            "axes.titlecolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.axisbelow": True,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
        }
    )
    fig = plt.figure(figsize=(12.8, 8.1))
    gs = fig.add_gridspec(
        2,
        2,
        left=0.13,
        right=0.963,
        top=0.815,
        bottom=0.135,
        hspace=0.67,
        wspace=0.35,
        height_ratios=(1, 0.93),
    )
    a, b, c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    fig.text(0.03, 0.945, "Gaia eDR3   /   4,762 pairs at 250–1,500 au", fontsize=19, weight="bold")
    fig.legend(
        handles=[
            Line2D([0], [0], marker="o", lw=2, color=INK, label="Observed, 95% pair bootstrap"),
            Patch(color=SOFT, label="Projection only, 95% prediction"),
            Line2D(
                [0],
                [0],
                color=BLUE,
                lw=1.5,
                marker="|",
                ms=10,
                label="Projection only, 6-test adjustment",
            ),
        ],
        ncol=3,
        loc="upper left",
        bbox_to_anchor=(0.022, 0.922),
        frameon=False,
    )
    for ax in (a, b, c):
        ax.set_yticks(y, labels if ax != b else [""] * 3)
        ax.set_ylim(-0.48, 2.48)
        ax.tick_params(length=0, pad=7)
        ax.grid(axis="x", lw=0.9, color=FAINT)
    for ax, key, factor in [(a, "median", 1), (b, "f12", 100)]:
        low, high = [factor * col(single, key + s) for s in ("_lo", "_hi")]
        ll, hh = [factor * col(joint, key + s) for s in ("_lo", "_hi")]
        v = factor * col(obs, key)
        lo, hi = [factor * col(obs, key + s) for s in ("_pair_lo", "_pair_hi")]
        ax.barh(y - 0.14, high - low, height=0.24, left=low, color=SOFT)
        ax.hlines(y - 0.14, ll, hh, color=BLUE, lw=1.7)
        ax.plot(np.r_[ll, hh], np.tile(y - 0.14, 2), "|", color=BLUE, ms=11, mew=1.7)
        ax.plot(factor * col(single, "pred_" + key), y - 0.14, "D", color=BLUE, ms=5)
        ax.errorbar(
            v, y + 0.14, xerr=np.vstack([v - lo, hi - v]), color=INK, fmt="o", lw=2, capsize=4
        )
        for j in range(3):
            txt = f"{v[j]:.3f}" if ax == a else f"{v[j]:.2f}%"
            ax.text(
                hi[j] + (0.002 if ax == a else 0.09),
                y[j] + 0.14,
                txt,
                va="center",
                fontsize=10,
                weight="bold",
            )
    a.set(xlim=(0.492, 0.596), xticks=[0.5, 0.52, 0.54, 0.56, 0.58])
    b.set(xlim=(0, 5.25), xticks=range(6))
    a.set_title("A   Median normalized speed", loc="left", pad=10)
    b.set_title("B   Fraction above 1.2  (%)", loc="left", pad=10)
    a.set_ylabel("Separation (au)", labelpad=8)
    c.set_title("C   Mass multipliers compatible with each statistic", loc="left", pad=16)
    c.set_xscale("log")
    ticks = [0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 3.6]
    c.set_xticks(ticks, [str(i) for i in ticks])
    c.minorticks_off()
    c.set_xlim(0.735, 3.88)
    c.axvline(1, lw=1.2, ls="--", color="#768998", ymax=0.81)
    c.set_ylabel("Separation (au)", labelpad=8)
    for k, l, h, color in [
        ("median", "median_lambda_min", "median_lambda_max", BLUE),
        ("tail", "tail_lambda_min", "tail_lambda_max_open", OCHRE),
    ]:
        lo, hi = col(mass, l), col(mass, h)
        c.hlines(y, lo, hi, color=color, lw=3)
        c.plot(lo, y, "o", color=color, ms=6)
        c.plot(hi, y, "o", color=color, mfc="white" if k == "tail" else color, mew=1.6, ms=6)
        for j in range(3):
            c.text(lo[j], y[j] + 0.16, f"{lo[j]:.3f}", ha="center", color=color, fontsize=10)
            c.text(hi[j], y[j] + 0.16, f"{hi[j]:.3f}", ha="center", color=color, fontsize=10)
    c.legend(
        handles=[
            Line2D([0], [0], lw=3, color=BLUE, label="Median"),
            Line2D([0], [0], lw=3, color=OCHRE, label="Fast fraction"),
        ],
        frameon=False,
        ncol=2,
        loc="lower right",
        bbox_to_anchor=(1, 1.02),
        borderaxespad=0,
    )
    c.set_xlabel("Multiplier of estimated total mass  (log scale)", labelpad=8)
    fig.text(
        0.03,
        0.022,
        "Thermal eccentricities truncated at 0.999, log-uniform semimajor axis in the scale-free limit. Panel C uses adjusted bands and fixed pairs.",
        fontsize=10,
        color="#425b69",
    )
    fig.savefig(out / "calibration.png", dpi=165, metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    plot(Path(sys.argv[1]))
