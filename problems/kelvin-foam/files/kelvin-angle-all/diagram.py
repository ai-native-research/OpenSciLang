"""Illustrate the 90 faces and the three angle lists in example.md.
Run python3 diagram.py OUTPUT.png. Only this illustration uses floating point.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import sys
from collections import Counter
from itertools import combinations, product
from math import acos, pi, sqrt

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Polygon, Wedge

ink = "#162f46"
dim = "#52667a"
colors = {"A": "#137267", "B": "#355397", "C": "#d5822d", "D": "#d5822d", "E": "#d5822d"}


def unit(v):
    return v / np.linalg.norm(v)


def draw_body(ax):
    phi = (1 + sqrt(5)) / 2
    v = np.array(
        [[1, i, j] for i, j in product((1, -1), repeat=2)]
        + [np.roll([0, 1 / phi, s * phi], i) for s in (1, -1) for i in range(3)]
    )
    eye = unit(np.array([0.71, -1.23, 0.486]))
    right = unit(np.cross([0, 0, 1], eye))
    up = np.cross(eye, right)
    plane = np.stack((right, up))
    light = unit(eye * 0.45 + up * 0.82 - right * 0.3)
    vertices = {}
    edges = {}
    side = []
    for i, j in combinations(range(10), 2):
        axis = unit(np.cross(v[i], v[j]))
        for n in (axis, -axis):
            coord = np.sign(v @ n).astype(int)
            face = []
            for a, b in ((1, 1), (1, -1), (-1, -1), (-1, 1)):
                coord[i] = a
                coord[j] = b
                k = tuple(coord)
                vertices[k] = plane @ (coord @ v / 2)
                face.append(k)
            for a, b in zip(face, face[1:] + face[:1]):
                edges.setdefault(tuple(sorted((a, b))), []).append(n)
            if n @ eye > 0:
                side.append((face, n))
    assert (len(vertices), len(edges), len(side)) == (92, 180, 45)
    for face, n in side:
        base = np.array(to_rgb("#bed6dc"))
        val = np.clip((0.71 + 0.28 * (n @ light) + 0.11 * (n @ eye)) * base, 0, 1)
        ax.add_patch(Polygon([vertices[k] for k in face], fc=val, ec=val, lw=1))
    count = Counter()
    for (a, b), (n, m) in edges.items():
        typ = "A" if acos(np.clip(n @ m, -1, 1)) > 0.34 else "B"
        count[typ] += 1
        if max(n @ eye, m @ eye) > 0:
            ax.plot(
                *np.stack((vertices[a], vertices[b])).T,
                lw=2.2,
                color=colors[typ],
                solid_capstyle="round",
            )
    assert count == {"A": 120, "B": 60}
    ax.set(xlim=(-4.9, 4.9), ylim=(-4.9, 4.9), aspect="equal")
    ax.axis("off")


def draw_list(ax, labels, angles):
    # Center the smaller sector at the right-hand edge.
    start = angles[labels[-1]] / 2
    for label in labels:
        a = angles[label]
        ax.add_patch(
            Wedge((0, 0), 1, start, start + a, facecolor=colors[label], edgecolor="white", lw=2.5)
        )
        p = (start + a / 2) * pi / 180
        ax.text(
            0.60 * np.cos(p),
            0.6 * np.sin(p),
            label,
            ha="center",
            va="center",
            fontsize=15,
            color="white",
            weight="bold",
        )
        start += a
    assert abs(start - angles[labels[-1]] / 2 - 360) < 1e-9
    ax.set(aspect="equal", xlim=(-1.05, 1.05), ylim=(-1.05, 1.05))
    ax.axis("off")


def main(path):
    fig = plt.figure(figsize=(13, 5.2), facecolor="white")

    def text(x, y, s, size=12, color=ink, bold=False, align="left"):
        fig.text(
            x,
            y,
            s,
            ha=align,
            va="center",
            fontsize=size,
            color=color,
            weight="bold" if bold else "normal",
        )

    text(0.038, 0.921, "90-face zonotope", 19, bold=True)
    draw_body(fig.add_axes((0.018, 0.174, 0.353, 0.681)))
    text(0.044, 0.126, "A", 16, colors["A"], True)
    text(0.066, 0.126, "157.761°   ×   120 edges", 13)
    text(0.044, 0.059, "B", 16, colors["B"], True)
    text(0.066, 0.059, "164.478°   ×     60 edges", 13)
    text(0.408, 0.921, "Three ways to complete 360°", 19, bold=True)
    text(0.408, 0.831, "The orange angles are the three corners of one triangular base.", 12, dim)
    a = acos(sqrt((7 + 3 * sqrt(5)) / 16)) * 180 / pi
    b = 60 - 2 * a
    angles = {"A": 180 - a, "B": 180 - b, "C": 2 * a, "D": a + b, "E": (180 + b) / 2}
    for i, (circle, h) in enumerate([("AAC", "H"), ("ABD", "H"), ("BEE", "H / 2")]):
        cx = 0.491 + 0.192 * i
        draw_list(fig.add_axes((cx - 0.087, 0.323, 0.174, 0.435)), circle, angles)
        last = circle[-1]
        text(cx, 0.258, f"{last} = {angles[last]:.3f}°", 14, "#974906", True, "center")
        text(cx, 0.172, "Length   " + h, 13, ink, False, "center")
    text(
        0.408,
        0.059,
        "H = 40 N ℓ      ·      N copies with edge length ℓ and one prism of height H",
        12,
        dim,
    )
    fig.savefig(
        path,
        dpi=150,
        metadata={
            "Title": "Angle lists on a 90-face zonotope",
            "Author": "dainuofei with OpenAI Codex (GPT-6), CC BY 4.0",
        },
    )


if __name__ == "__main__":
    main(sys.argv[1])
