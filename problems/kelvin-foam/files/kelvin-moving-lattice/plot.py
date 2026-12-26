"""Plot the outward enclosures; pure presentation (not used for inequalities).
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. Run from the repository root.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from check import Z0, Z1, brackets, lower, upper
from matplotlib import font_manager
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

HERE = Path(__file__).resolve().parent
ink = "#17354b"
muted = "#456074"
blue = "#11688a"
amber = "#964a0d"
gray = "#cedce4"
rows, _ = brackets()
labels = ["非对角剪切", "无迹对角剪切", "Voigt 平均"]
fonts = {f.name for f in font_manager.fontManager.ttflist}
for preferred in (
    "Hiragino Sans GB",
    "Noto Sans CJK SC",
    "Source Han Sans SC",
    "Microsoft YaHei",
    "SimHei",
):
    if preferred in fonts:
        plt.rcParams["font.family"] = [preferred, "DejaVu Sans"]
        if preferred == "Hiragino Sans GB":
            plt.rcParams["font.weight"] = 300
        break
else:
    raise SystemExit("Use a Chinese font listed near the top of plot.py.")
fig = plt.figure(figsize=(11.5, 5.7), facecolor="white")
ax = fig.add_axes((0.187, 0.218, 0.633, 0.542))
fig.text(0.047, 0.899, "内部调整能降低多少剪切代价？", weight=600, color=ink, size=19)
fig.text(
    0.048,
    0.822,
    "曲面韦尔–费伦泡沫  /  单泡体积为 1  /  固定拓扑，逐泡保体积",
    color=muted,
    size=11.6,
)
ax.set_ylim(-0.61, 2.63)
ax.set_xlim(0.247, 0.91)
ax.set_xticks([x / 10 for x in range(3, 10)])
ax.tick_params(length=0, colors=muted, labelsize=11, pad=6)
ax.set_yticks([])
for s in ("left", "right", "top"):
    ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(gray)
ax.grid(axis="x", color="#e7eef2", lw=0.9)
ax.set_axisbelow(True)
ax.set_xlabel(
    r"归一化二阶系数  $\eta$    （单计剪切模量为 $Z\eta/8$）", size=11, labelpad=8, color=ink
)
ax.text(
    1.145, 2.59, "降幅下界", ha="center", color=muted, size=11, transform=ax.get_yaxis_transform()
)
for y, (label, row) in enumerate(zip(labels, rows.values())):
    lo, hi, f0, f1, _, _ = row
    ypos = 2 - y
    ax.text(
        -0.03,
        ypos,
        label,
        ha="right",
        va="center",
        color=ink,
        size=12,
        transform=ax.get_yaxis_transform(),
    )
    for a, b, c in ((lo, hi, blue), (f0, f1, amber)):
        if a == b:
            ax.plot(float(a), ypos, marker="D", color=c, ms=8)
            txt = "0.800"
        else:
            ax.plot([float(a), float(b)], [ypos] * 2, lw=8, color=c, solid_capstyle="butt")
            ax.plot([float(a), float(b)], [ypos] * 2, ls="", marker="|", color=c, ms=15, mew=1.5)
            txt = lower(a, 3) + " – " + upper(b, 3)
        ax.text(float((a + b) / 2), ypos + 0.18, txt, ha="center", va="bottom", color=c, size=10.3)
    ax.text(
        1.145,
        ypos,
        lower(100 * (1 - hi / f0), 2) + "%",
        color=ink,
        size=13,
        ha="center",
        va="center",
        transform=ax.get_yaxis_transform(),
    )
    c44, cp = 0.426904, 0.445100
    estimate = (c44, cp, (3 * c44 + 2 * cp) / 5)[y] * 16 / float(Z0 + Z1)
    ax.plot(estimate, ypos, marker="o", ms=7, mfc="white", mec=ink, mew=1.3, zorder=4)
handles = [
    Line2D([], [], color=blue, lw=6, solid_capstyle="butt", label="允许内部调整"),
    Line2D([], [], color=amber, lw=6, solid_capstyle="butt", label="只作仿射变换"),
    Line2D(
        [],
        [],
        ls="",
        marker="o",
        ms=7,
        mfc="white",
        mec=ink,
        mew=1.3,
        label="Jeong 表 2 的有限应变估计",
    ),
]
fig.legend(
    handles=handles,
    ncol=3,
    frameon=False,
    loc="lower center",
    bbox_to_anchor=(0.5, 0.008),
    labelcolor=ink,
    fontsize=10.4,
)
fig.savefig(HERE / "shear.png", dpi=165, metadata={"Author": "dainuofei with OpenAI Codex (GPT-6)"})
