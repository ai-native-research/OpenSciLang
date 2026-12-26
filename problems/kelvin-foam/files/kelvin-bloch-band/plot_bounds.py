"""Show two separations in the conditional proof (§§7, 8.4, 8.7–8.8).

Optional illustration. Read the displayed tables, cross-check against run.txt.
The figure is not a verification of the input bounds.
dainuofei with OpenAI Codex (GPT-6). CC BY 4.0.
"""

import re
from fractions import Fraction as F
from math import ceil, floor, pi, sqrt
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

HERE = Path(__file__).resolve().parent
proof = (HERE / "proof.md").read_text(encoding="utf8")
log = (HERE / "run.txt").read_text(encoding="utf8")


def table(first):
    lines = proof[proof.index(first) :].split("\n\n", 1)[0].splitlines()
    return [[cell.strip() for cell in row.strip("|").split("|")] for row in lines]


def radial():
    """Return |t| starts and unscaled lower bounds for the seven outer regions."""
    rows = table("| .27 | .043 |")
    data = [(F(row[0]), F(row[3])) for row in rows]
    starts = list(map(F, re.findall(r"cover r\^2 >= (\S+) slope", log)))
    values = list(map(F, re.findall(r"graph flux G, B\^2, f, d, mu_\* .*? (\S+)\n", log)[:7]))
    assert len(data) == len(starts) == len(values) == 7
    for i, (r, lower) in enumerate(data):
        right2 = starts[i + 1] if i + 1 < len(data) else 3
        assert r * r == starts[i] < right2
        assert F(3, 8) * right2 < lower < values[i]
    assert F(".16") * F("3.141") ** 2 / 4 > F(3, 8)
    assert F("3.142") * data[0][0] / 2 < F(".425")
    return [(float(r), float(v)) for r, v in data]


def separation():
    """Normalize the *bounds*, not measured frequencies, by (pi/m)^2."""
    rows = table("| 3 | .39 | .690 |")
    axial = re.findall(r"Axial k, correction, coefficient, absolute upper (.*)", log)
    assert len(rows) == 6

    # Outward labels on panel B. Machin formula with alternating remainders.
    def lower(q):
        return sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(8))

    mid = 16 * lower(5) - 4 * lower(239)
    lo = mid - F(4, 17 * 239**17)
    hi = mid + F(16, 17 * 5**17)
    assert F("3.1415926") < lo < hi < F("3.1415927")
    ends = []
    ratios = []
    for m, row in enumerate(rows, 3):
        u, ell = map(F, row[2:4])
        assert int(row[0]) == m and u < ell
        assert f"Cubic period {m} lambda {row[5]} goal {row[3]} P {row[4]}\n" in log
        assert any(
            abs(F(line.split()[0]) * m - F("3.142")) < F("1e-12") and F(line.split()[-1]) < u
            for line in axial
        )
        ratios.append(ell / u)
        u4 = ceil(10_000 * u * (m / lo) ** 2)
        l4 = floor(10_000 * ell * (m / hi) ** 2)
        assert u4 < l4
        ends.append((u4 / 10_000, l4 / 10_000))
    assert "Cubic m>=3: multiplicity 12, next >= .602 (pi/m)^2" in log
    assert r"[.301,.593)\kappa_1^2" in proof
    ratios.append(F(602, 593))
    assert min(ratios) == ratios[8 - 3] == F(929, 917) > F("1.013")
    return ends + [(0.593, 0.602)]


def draw():
    dark, gray, light = "#182F45", "#425B6D", "#DFE8EC"
    blue, teal, red = "#205E94", "#007669", "#B24C24"
    fig = Figure(figsize=(12.3, 4.75), dpi=160, facecolor="white")
    FigureCanvasAgg(fig)
    left, right = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1.1, 1]})
    fig.subplots_adjust(left=0.067, right=0.977, top=0.77, bottom=0.18, wspace=0.27)

    for ax, title, sub in (
        (left, "A    All Bloch phases", r"Lower bounds on $\lambda_1(t)/|t|^2$ for $t\ne 0$"),
        (right, "B    Cubic supercells", r"Separation of bounds in units of $(\pi/m)^2$"),
    ):
        ax.text(0, 1.24, title, fontsize=15, color=dark, weight="bold", transform=ax.transAxes)
        ax.text(0, 1.10, sub, fontsize=12, color=gray, transform=ax.transAxes)
        ax.set_axisbelow(True)
        ax.tick_params(axis="both", length=0, colors=gray, pad=6, labelsize=10)
        for name, spine in ax.spines.items():
            spine.set_visible(name in {"left", "bottom"})
            spine.set_color(light)

    data = radial()
    left.grid(axis="y", color=light)
    left.axhline(3 / 8, color=red, linestyle=(0, (4, 3)), linewidth=1.6)
    left.text(0.035, 0.355, r"$3/8$", va="center", color=red, fontsize=11, weight="bold")
    for i, (lo, mu) in enumerate([(0.0, 0.0)] + data):
        hi = data[i][0] if i < len(data) else sqrt(3)
        x = np.linspace(lo, hi, 240)
        y = mu / x**2 if i else np.full_like(x, 0.16 * pi * pi / 4)
        color = teal if i else blue
        left.fill_between(x, 3 / 8, y, color=color, alpha=0.11)
        left.plot(x, y, color=color, lw=2.2, solid_capstyle="butt")
        left.scatter(
            [lo, hi],
            [y[0], y[-1]],
            s=16,
            edgecolors=color,
            facecolors=[color if i else "white", "white" if i < 7 else color],
            zorder=4,
        )
    left.set(xlim=(-0.02, 1.755), ylim=(0.325, 0.843))
    left.set_yticks([0.4, 0.5, 0.6, 0.7, 0.8])
    left.set_xticks(
        [0, 0.27, 0.47, 0.65, 0.93, 1.31, sqrt(3)],
        ["0", ".27", ".47", ".65", ".93", "1.31", r"$\sqrt{3}$"],
    )
    left.set_xlabel(r"Reduced wave number $|t|$", labelpad=10, fontsize=11, color=dark)
    left.text(0.035, 0.628, "Near zero", color=blue, fontsize=10)
    left.text(1.083, 0.806, "Seven outer regions", color=teal, fontsize=10)
    left.annotate(
        "", (1.32, 0.673), (1.32, 0.790), arrowprops={"arrowstyle": "->", "color": teal, "lw": 1}
    )
    left.annotate(
        "", (0.125, 0.409), (0.125, 0.603), arrowprops={"arrowstyle": "->", "color": blue, "lw": 1}
    )

    ends = separation()
    right.grid(axis="x", color=light)
    for j, (u, ell) in enumerate(ends):
        right.plot([u, ell], [j, j], color="#A0ADB4", lw=3, solid_capstyle="butt")
        right.plot(u, j, marker="<", ms=7, color=blue)
        right.plot(ell, j, marker=">", ms=7, color=teal)
        right.text(u - 0.0065, j, f"{u:.4f}", va="center", ha="right", color=blue, fontsize=10)
        right.text(ell + 0.0065, j, f"{ell:.4f}", va="center", ha="left", color=teal, fontsize=10)
    right.set_yticks(range(7), [f"$m={m}$" for m in range(3, 9)] + [r"$m\geq 9$"])
    right.set(xlim=(0.552, 0.765), ylim=(6.6, -0.6))
    right.set_xticks([0.56, 0.60, 0.64, 0.68, 0.72, 0.76])
    right.text(
        0,
        -0.22,
        r"$\triangleleft$   Upper bound on $\Lambda_{12}$",
        transform=right.transAxes,
        color=blue,
        fontsize=11,
    )
    right.text(
        1,
        -0.22,
        r"Lower bound on $\Lambda_{13}$   $\triangleright$",
        ha="right",
        transform=right.transAxes,
        color=teal,
        fontsize=11,
    )
    fig.savefig(HERE / "bounds.png", metadata={"Software": "OpenSciLang / dainuofei / CC BY 4.0"})


if __name__ == "__main__":
    draw()
