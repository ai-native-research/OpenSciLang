"""Signed mantle curves and the fluid-equilibrium control. CC BY 4.0, dainuofei."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator


def read(raw, name):
    with (raw / (name + ".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def plot(raw, out):
    if out.exists():
        raise FileExistsError(out)
    table = read(raw, "summary")
    samples = read(raw, "kernels")
    ink = "#142E47"
    blue = "#005A89"
    ochre = "#BA5019"
    grey = "#678397"
    light = "#E1F1F4"
    style = [
        ("K2", blue, "-", 1.95),
        ("K2_fluid_equilibrium", ochre, (0, (4, 2)), 1.5),
        ("K0", grey, (0, (1.4, 2)), 1.4),
    ]
    plt.rcParams.update(
        {
            "font.size": 10,
            "font.family": "DejaVu Sans",
            "text.color": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.edgecolor": "#BAC8D1",
            "axes.linewidth": 0.75,
        }
    )
    fig, axes = plt.subplots(3, 3, figsize=(12.4, 9.6), sharex=True)
    fig.subplots_adjust(
        left=0.084, right=0.973, bottom=0.107, top=0.821, hspace=0.46, wspace=0.215
    )
    fig.text(
        0.084,
        0.944,
        "Signed density kernels above the core–mantle boundary",
        fontsize=18,
        fontweight="bold",
    )
    fig.text(
        0.084,
        0.907,
        "PREM with a 3 km ocean    /    Fixed wave speeds    /    Frequency response per unit fractional density per km",
        fontsize=11,
        color="#335774",
    )
    handles = [Line2D([], [], color=c, linestyle=s, linewidth=w) for _, c, s, w in style]
    handles.append(Patch(color=light))
    fig.legend(
        handles,
        [
            r"$s=2$   Mantle only",
            r"$s=2$   Including fluid adjustment",
            r"$s=0$   Radial control",
            "Lowest 100 km",
        ],
        loc="center left",
        ncol=4,
        bbox_to_anchor=(0.076, 0.87),
        frameon=False,
        handlelength=2.8,
        columnspacing=2.2,
    )
    for i, (ax, r) in enumerate(zip(axes.flat, table, strict=True)):
        mode = r["mode"]
        data = [p for p in samples if p["mode"] == mode and 0 < float(p["h_km"]) < 391]
        ax.axvspan(0, 100, color=light, linewidth=0)
        ax.axhline(0, lw=0.8, color="#698493")
        ax.axvline(200, lw=0.65, color="#AFC1CD", ls=(0, (3, 3)))
        ax.set_title(mode, loc="left", fontsize=12, fontweight="bold", color=ink, pad=7)
        ax.set_title(
            r"$w(100)$ = " + f"{float(r['w100']):.2%}",
            loc="right",
            fontsize=10,
            pad=7,
            color=blue,
        )
        # The contact at h=150 km has two traces. Do not smooth across it.
        for key, c, pattern, lw in reversed(style):
            for a, b in [(0, 150), (150, 391)]:
                part = [p for p in data if a < float(p["h_km"]) < b]
                ax.plot(
                    [float(p["h_km"]) for p in part],
                    [float(p[key]) for p in part],
                    color=c,
                    linestyle=pattern,
                    lw=lw,
                )
        ax.set_axisbelow(True)
        ax.grid(axis="y", linewidth=0.5, color="#DCE4E8")
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlim(0, 391)
        top = max(float(p["K0"]) for p in data)
        ax.set_ylim(-0.095 * top, 1.045 * top)
        ax.yaxis.set_major_locator(
            MaxNLocator(nbins=5, min_n_ticks=3, steps=[1, 2, 2.5, 3, 4, 5, 6, 8, 10])
        )
        ax.set_xticks([0, 100, 200, 300, 391])
        ax.tick_params(length=3, labelsize=9)
    fig.text(
        0.021,
        0.47,
        r"Density kernel  ($\mu$Hz km$^{-1}$)",
        rotation="vertical",
        ha="center",
        va="center",
        fontsize=12,
    )
    fig.text(0.53, 0.055, "Height above the CMB (km)", ha="center", fontsize=12)
    fig.text(
        0.084,
        0.014,
        "Vertical scale varies by mode. Each percentage is the signed area of the solid curve from 0 to 100 km divided by its area from 0 to 391 km.",
        fontsize=9,
        color="#48627A",
    )
    fig.savefig(out, dpi=170, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    plot(args.raw, args.out)
