"""Optional illustration of the T cell and the quadratic comparison.

Run python3 plot_cell.py OUTPUT.png. Uses NumPy 2.5.5 and Matplotlib 3.11.2.
Only the picture uses floating point. The proofs use pairs.py and corners.py.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
"""

import sys
from collections import Counter
from math import pi, sqrt
from pathlib import Path

import matplotlib
import numpy as np
import pairs

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Polygon

INK = "#142f45"
TEAL = "#00756b"
RUST = "#a43e12"
DIM = "#5e7083"
D = pi / (9 * sqrt(3))
TARGET = 5.0393


def unit(v):
    return v / np.linalg.norm(v)


def geometry(ax):
    normals, height = pairs.tetrahedral()
    faces = [set() for v in normals]
    demand = 0.0
    for i, j, _, _, x, y in pairs.edges(normals, height):
        faces[i].update([x, y])
        faces[j].update([x, y])
        beta = np.arccos(unit(normals[i]) @ unit(normals[j]))
        demand += np.linalg.norm(np.array(x, float) - np.array(y, float)) * (pi / 3 - beta)
    pairs.check(Counter(map(len, faces)) == {5: 12, 6: 76})
    eye = unit([2.2, 0.7, 1])
    right = unit(np.cross([0, 0, 1], eye))
    up = np.cross(eye, right)
    light = unit(eye + 0.45 * up - 0.6 * right)
    axes = np.array([right, up]).T
    area = volume = 0.0
    for normal, face in zip(normals, faces):
        n = unit(normal)
        xyz = np.array(sorted(face), float)
        center = xyz.mean(axis=0)
        u = unit(xyz[0] - center)
        v = np.cross(n, u)
        order = np.argsort(np.arctan2((xyz - center) @ v, (xyz - center) @ u))
        xyz = xyz[order]
        a = np.sum(np.cross(xyz, np.roll(xyz, -1, axis=0)), axis=0) @ n / 2
        pairs.check(a > 0)
        area += a
        volume += a * (center @ n) / 3
        if eye @ n <= 0:
            continue
        color = "#ffa859" if len(face) == 5 else "#77c9be"
        fill = np.array(to_rgb(color)) * (0.66 + 0.34 * max(light @ n, 0))
        ax.add_patch(Polygon(xyz @ axes, facecolor=fill, edgecolor=INK, lw=1.10))
    ax.set(xlim=(-1.1, 1.1), ylim=(-1.1, 1.1), aspect="equal")
    ax.axis("off")
    return area / volume ** (2 / 3), demand / volume ** (1 / 3)


def root(s, demand):
    r = TARGET - s
    f = demand / D
    return ((np.sqrt(f) + np.sqrt(f - 4 * TARGET * r)) / (2 * r)) ** 2


def bound(s, weighted):
    gamma = 36 * pi / s**3
    v = (4 - gamma - np.sqrt(gamma * (8 + gamma))) / 8
    B, Q = (1.00752, 0.964) if weighted else (1.007069, 0.6894)
    p = 2 * v / (B + np.sqrt(B**2 + 4 * Q * v))
    length = np.sqrt(2 * sqrt(3) * s / p)
    z = 0.208 if weighted else s**2 / (3 * length)
    demand = (pi / 3 - 2 * np.arctan(z) + 2 * z / (1 + z**2)) * length - 2 * s**2 / (
        3 * (1 + z**2)
    )
    return root(s, demand)


def main(output):
    fig = plt.figure(figsize=(11.8, 5.1), facecolor="white")
    s0, f0 = geometry(fig.add_axes([0.015, 0.148, 0.344, 0.744]))
    q0 = root(s0, f0)
    pairs.check(abs(s0 - 4.893150218863) < 1e-10)
    pairs.check(abs(f0 - 24.835876086276) < 1e-10)
    pairs.check(5700.307 < q0 < 5700.30732)
    print("Illustration only, S, -D, q:", s0, f0, q0)
    fig.text(0.187, 0.905, "T  /  88 faces", weight="bold", color=INK, size=15, ha="center")
    for x, color, name in [(0.073, "#ec8d37", "12 pentagons"), (0.211, TEAL, "76 hexagons")]:
        fig.text(x, 0.08, "●", size=12, va="center", color=color)
        fig.text(x + 0.018, 0.08, name, size=10.5, color=INK, va="center")

    ax = fig.add_axes([0.451, 0.225, 0.524, 0.634])
    fig.text(
        0.451, 0.905, "Lower bounds on the larger root  q(P)", color=INK, weight="bold", size=15
    )
    s = np.linspace(4.886, 4.902, 901)
    ax.set(xlim=(s[0], s[-1]), ylim=(5640, 5710))
    ax.set_xticks(s[::225], labels=[f"{x:.3f}" for x in s[::225]])
    ax.set_yticks(np.arange(5640, 5711, 10))
    ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax.tick_params(length=0, pad=7, labelsize=10, colors=DIM)
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=0.65, color="#dfe5ea")
    ax.plot(s, bound(s, False), color=DIM, lw=1.9, ls="--", label="Unweighted (A3)")
    ax.plot(s, bound(s, True), color=TEAL, lw=2.7, label="Shared sectors (C′1)")
    ax.scatter(s0, q0, s=90, zorder=4, color=RUST, edgecolor="white", linewidth=1)
    ax.annotate(
        f"T     {q0:,.3f}",
        (s0, q0),
        xytext=(10, 0),
        va="center",
        textcoords="offset points",
        color=RUST,
        size=11,
        weight="bold",
    )
    ax.hlines(5661.02, 4.891, 4.897, color=TEAL, lw=1.2, ls=":")
    ax.annotate(
        "≥ 5,661.02",
        (4.89406, 5661.02),
        xytext=(0, 13),
        textcoords="offset points",
        ha="center",
        color=TEAL,
        size=11,
        weight="bold",
    )
    ax.set_xlabel("Unit-volume surface area  S(P)", color=INK, labelpad=9, size=11)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, -0.36),
        ncol=2,
        frameon=False,
        fontsize=10.5,
        labelcolor=INK,
    )
    fig.savefig(
        output, dpi=170, metadata={"Software": "dainuofei / OpenAI Codex (GPT-6), CC BY 4.0"}
    )
    plt.close(fig)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
