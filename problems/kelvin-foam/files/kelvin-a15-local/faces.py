"""Optional plot for kelvin-a15-local. Original by dainuofei, CC BY 4.0.
From the attachment directory: python3 faces.py OUTPUT.png
Matplotlib 3.11.2, NumPy 2.5.5. Not part of the certificate.
"""

import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from a15 import D, T, build, cycle, sq
from certificate import SEEDS
from exact import U
from matplotlib.colors import to_rgb
from matplotlib.patches import Polygon

INK = "#152d46"
PAINT = {5: "#52b8ad", 6: "#ffc564", 4: "#a29edb"}
LETTER = {5: "A", 6: "B", 4: "H"}
ACCENT = {"long": "#036457", "short": "#b54314"}


def normalize(a):
    return a / np.linalg.norm(a)


def real(t):
    return np.array([[v.box().lo / U for v in z] for z in t.x])


def cell(ax, t):
    x = real(t)
    eye = normalize(np.array([-4.0, -5.0, -2.5]))
    right = normalize(np.cross([0.0, 0.0, 1.0], eye))
    up = np.cross(eye, right)
    points = x @ np.array([right, up]).T
    light = normalize(eye + 0.4 * up - 0.35 * right)
    edges = set()
    for face, r in zip(t.faces, t.r):
        n = normalize(r)
        visibility = n @ eye
        if visibility <= 0:
            continue
        a = points[face]
        brightness = 0.79 + 0.3 * max(n @ light, 0)
        rgb = np.array(to_rgb(PAINT[sq(r)]))
        fill = np.clip(brightness * rgb, 0, 1)
        ax.add_patch(Polygon(a, facecolor=fill, edgecolor=INK, lw=1.3))
        if visibility > 0.34:
            ax.text(
                *a.mean(axis=0),
                LETTER[sq(r)],
                size=12,
                weight="bold",
                color=INK,
                ha="center",
                va="center",
            )
        edges.update(tuple(sorted(k)) for k in cycle(face))
    for i, j in sorted(edges):
        length = np.linalg.norm(x[i] - x[j])
        if length < 0.7 or length > 1.1:
            color = ACCENT["short" if length < 0.7 else "long"]
            ax.plot(*points[[i, j]].T, color=color, linewidth=3.5, solid_capstyle="round")
    title = "D" if t.p == D else "T"
    counts = "12 A" if t.p == D else "4 A    8 B    2 H"
    ax.text(0, 1.71, title, color=INK, ha="center", va="center", size=18, weight="bold")
    ax.text(0, -1.69, counts, color=INK, ha="center", va="center", size=14)


def face(ax, t, kind):
    p, i, order = SEEDS[kind]
    assert p == t.p
    ids = (1, 2) if kind == "A" else (4, 3)
    x = real(t)[list(order)]
    x -= x.mean(axis=0)
    start, end = ids
    u = normalize(x[end] - x[start])
    v = (x[3] + x[4]) if kind == "B" else (x[1] + x[2])
    v = -normalize(v - u * (v @ u))
    points = x @ np.array([u, v]).T * 1.20
    points -= np.array([0.0, 0.015])
    color = ACCENT["long" if kind == "A" else "short"]
    ax.add_patch(Polygon(points, facecolor=PAINT[sq(t.r[i])], edgecolor=INK, lw=1.6))
    ax.plot(*points[list(ids)].T, color=color, lw=4, solid_capstyle="round")
    for j, a in enumerate(points):
        ax.plot(*a, "o", color=INK, markersize=4.5)
        ax.text(
            *(a + 0.23 * normalize(a)),
            str(j),
            size=13,
            color=INK,
            ha="center",
            va="center",
            weight="normal",
        )
    length = np.linalg.norm(x[end] - x[start])
    tag = "D / T" if kind == "A" else "T / T"
    ax.text(0, 1.71, kind, color=INK, ha="center", va="center", size=18, weight="bold")
    ax.text(0, 0, tag, color=INK, ha="center", va="center", size=14, weight="bold")
    ax.text(
        0,
        -1.69,
        f"ℓ{('₁₂' if kind == 'A' else '₃₄')} = {length:.4f}",
        color=color,
        ha="center",
        va="center",
        size=14,
        weight="normal",
    )


def draw(path):
    cells = build(False)
    fig, ax = plt.subplots(1, 4, figsize=(13.5, 4.2))
    fig.subplots_adjust(0.006, 0.01, 0.994, 0.99, wspace=0.016)
    for a in ax:
        a.axis("off")
        a.set(xlim=(-1.59, 1.59), ylim=(-1.95, 1.95), aspect="equal")
    cell(ax[0], cells[D])
    cell(ax[1], cells[T])
    face(ax[2], cells[D], "A")
    face(ax[3], cells[T], "B")
    fig.savefig(path, dpi=160, facecolor="white")


if __name__ == "__main__":
    draw(Path(sys.argv[1]))
