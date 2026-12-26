"""Tree of coordinate origins. Optional display, no new evidence.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import csv
from collections import Counter
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.patches import FancyBboxPatch

here = Path(__file__).resolve().parent
with (here / "data/subsets/membership.csv").open(encoding="utf-8", newline="") as fp:
    records = {r["source"]: r for r in csv.DictReader(fp)}

# Identical sibling marks can share a box. A parent is always a singleton.
layout = [
    ("E1i", 0.59, 2.60, 0.84),
    ("H7i", 1.86, 2.60, 0.86),
    ("H9i", 3.21, 2.60, 0.86),
    ("H13i", 4.60, 2.60, 0.96),
    ("H16i", 6.07, 2.60, 0.96),
    ("D4i-i", 7.57, 2.60, 1.00),
    ("D5i-i", 9.07, 2.60, 1.00),
    ("D6i-i D7i-i D8i-i", 11.55, 2.60, 2.70),
    ("H8i", 3.21, 1.65, 0.86),
    ("H15i H17i", 6.11, 1.53, 1.45),
    ("W3", 7.57, 1.68, 1.00),
    ("W1 W2", 9.07, 1.68, 1.12),
    ("W4 W5 W6 W7 W8 W9 Z4", 11.55, 1.52, 2.70),
    ("W10 Z1", 11.55, 3.63, 2.70),
    ("W11", 11.55, 4.64, 2.70),
    ("H10i", 3.21, 4.27, 0.96),
    ("D2i-i", 4.75, 3.53, 1.00),
    ("D3i-u", 4.75, 4.27, 1.00),
    ("D2i-u D3i-i", 5.12, 5.01, 1.74),
    ("H14i", 6.30, 3.53, 1.00),
    ("H14u", 6.30, 4.27, 1.00),
]
members = [k for names, *_ in layout for k in names.split()]
assert len(members) == len(set(members)) == len(records) == 33
positions = {names: (x, y, w) for names, x, y, w in layout}
ink = "#182F45"
styles = {
    (0, 0, 0): ("#E7EDF1", ink, "None"),
    (1, 0, 0): ("#FAD58A", ink, "T only"),
    (1, 1, 0): ("#08776F", "white", "T and V"),
    (1, 1, 1): ("#263F78", "white", "T, V and I"),
}


def category(name):
    return tuple(int(records[name]["hit_" + m]) for m in "TVI")


fig = Figure(figsize=(13.1, 5.6), dpi=132, facecolor="white")
FigureCanvasAgg(fig)
ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 13.1), ylim=(5.6, 0))
ax.axis("off")
ax.text(
    0.18,
    0.32,
    "Which retained candidates make ice lower in energy?",
    fontsize=15,
    weight="bold",
    color=ink,
    va="center",
)
ax.text(
    0.18,
    0.72,
    "E1i lineage   /   150 waters   /   10 connected ice molecules   /   110 fixed inputs",
    color="#425B6D",
    va="center",
    fontsize=10,
)
counts = Counter(category(k) for k in records)
for j, (kind, (color, _, name)) in enumerate(styles.items()):
    x = 8.08 + 2.40 * (j % 2)
    y = 0.30 + 0.40 * (j // 2)
    ax.plot(x, y, marker="s", ms=10, color=color)
    ax.text(x + 0.18, y, f"{name}  ({counts[kind]})", color=ink, fontsize=10, va="center")
ax.plot([0.18, 12.9], [1.00, 1.00], color="#EDF0F4", lw=0.7, zorder=-5)
for box, x, y, w in layout:
    (parent,) = {records[k]["parent"] for k in box.split()}
    if parent:
        xp, yp, wp = positions[parent]
        a, b = xp + wp / 2, x - w / 2
        assert b > a
        t = a + 0.165
        ax.plot([a, t, t, b], [yp, yp, y, y], lw=1.15, color="#90A2B2", zorder=-1)
    (kind,) = {category(k) for k in box.split()}
    bg, fg, _ = styles[kind]
    text = "   ".join(box.split())
    if len(box.split()) == 7:
        text = "W4   W5   W6   W7\nW8   W9   Z4"
    height = 0.62 if "\n" in text else 0.46
    ax.add_patch(
        FancyBboxPatch(
            (x - w / 2, y - height / 2),
            w,
            height,
            boxstyle="round,pad=.01,rounding_size=.06",
            facecolor=bg,
            edgecolor="none",
        )
    )
    ax.text(x, y, text, fontsize=10.2, weight="bold", color=fg, va="center", ha="center")
ax.text(
    7.53,
    5.19,
    "T = TIP4P      V = TIP4P/2005      I = TIP4P/Ice",
    fontsize=10,
    color="#425B6D",
    ha="left",
    va="center",
)
fig.savefig(here / "lineage.png", metadata={"Software": "OpenSciLang / dainuofei / CC BY 4.0"})
