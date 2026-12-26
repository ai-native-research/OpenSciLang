"""Plot the radial weights and the two 1050 km examples.
Supply a Chinese font file. Reads curve.csv and modes_test.txt.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import numpy as np
from difference import CASES, EXAMPLES
from matplotlib import font_manager
from matplotlib import pyplot as plt
from tables import SOURCE

ROOT = Path(__file__).resolve().parent
INK = "#162f43"
GREY = "#4a6274"
TEAL = "#006d71"
RUST = "#be4921"
LINE = "#dce5e9"
BLUE = "#365689"
VIOLET = "#83597e"


def setup(font):
    font_manager.fontManager.addfont(font)
    family = font_manager.FontProperties(fname=font).get_name()
    mpl.rcParams.update(
        {
            "font.family": [family, "DejaVu Sans"],
            "font.weight": 300,
            "axes.titleweight": 300,
            "axes.labelweight": 300,
            "font.size": 11,
            "text.color": INK,
            "axes.labelcolor": GREY,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": LINE,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "legend.frameon": False,
            "mathtext.fontset": "dejavusans",
            "axes.titlepad": 12,
        }
    )


def panel(fig, box, heading, grid="y"):
    a = fig.add_axes(box)
    a.grid(axis=grid, color=LINE, lw=0.8)
    a.set_axisbelow(True)
    a.set_title(heading, loc="left", fontsize=13)
    return a


def mode_table():
    lines = (ROOT / "modes_test.txt").read_text().split("width 22.5 ")[-1].splitlines()
    rows = [v.split() for v in lines if v and v[0] in "123" and "S" in v.split()[0]]
    assert len(rows) == 9
    return [v[0] for v in rows], np.array([[float(x) for x in v[1:]] for v in rows])


def heading(fig, title, subtitle):
    fig.text(0.065, 0.927, title, fontsize=20)
    fig.text(0.065, 0.878, subtitle, fontsize=11.7, color=GREY)


def curves():
    fig = plt.figure(figsize=(12.3, 8.5))
    heading(
        fig,
        "地幔底部增密时，潮汐读数的变化方向取决于波速假设",
        r"球对称 PREM，海水换为地壳，含 $M_2$ 惯性。高度从核幔边界起算，核值乘以相对密度变化再按高度积分。",
    )
    q = np.genfromtxt(ROOT / "curve.csv", delimiter=",", names=True)
    x = q["height_km"]
    for index, box, title, lim in [
        (0, [0.068, 0.568, 0.405, 0.22], r"A   底部附近的核值  $10^4 K$（每 km）", 1050),
        (1, [0.552, 0.568, 0.405, 0.22], r"B   全地幔核值  $10^4 K$（每 km）", 2891),
    ]:
        ax = panel(fig, box, title)
        ax.axvspan(0, 391, color="#eaf1f2", zorder=-3)
        ax.axhline(0, color=GREY, lw=0.9)
        for col, key, ls, label in [
            (TEAL, "h", "-", r"固定波速  $h_2$"),
            (TEAL, "k", "--", r"固定波速  $k_2$"),
            (RUST, "h_moduli", "-", r"固定模量  $h_2$"),
            (RUST, "k_moduli", "--", r"固定模量  $k_2$"),
        ]:
            ax.plot(x, q[key] * 1e4, ls, c=col, label=label, lw=2.3)
        ax.set_xlim(0, lim)
        if index == 0:
            ax.set_xticks([0, 100, 200, 391, 667, 850, 1050])
            ax.set_ylim(-2.45, 2.55)
            ax.text(205, -2.08, "0–391 km", ha="center", fontsize=10, color=GREY)
            ax.legend(
                ncols=2,
                loc="upper center",
                bbox_to_anchor=(1.10, -0.235),
                columnspacing=1.8,
                handlelength=2.9,
                fontsize=11,
            )
        else:
            ax.set_xticks([0, 391, 1000, 1500, 2000, 2500, 2891])
            ax.set_ylim(-2.55, 4.5)
            ax.set_yticks([-2, 0, 2, 4])
        ax.set_xlabel("高度（km）")
    ax = panel(fig, [0.068, 0.142, 0.405, 0.225], r"C   累计权重差  $w_h(d)-w_k(d)$（百分点）")
    ax.axhline(0, color=GREY, lw=0.9)
    for depth, color, ls in [(391, BLUE, "-"), (667, VIOLET, "--")]:
        idx = x <= depth
        end = np.flatnonzero(idx)[-1]
        y = 100 * (q["int_h"] / q["int_h"][end] - q["int_k"] / q["int_k"][end])
        ax.plot(x[idx], y[idx], ls, color=color, label=f"分母 0–{depth} km", lw=2.25)
    ax.set_xlim(0, 667)
    ax.set_ylim(-0.075, 0.330)
    ax.set_xticks([0, 100, 200, 300, 391, 500, 600, 667])
    ax.set_xlabel("底层厚度 d（km）")
    ax.legend(loc="upper right", fontsize=10)
    ax.scatter([474.9036], [0], color=VIOLET, s=28, zorder=4)
    ax.annotate(
        "474.90 km",
        (474.9036, 0),
        xytext=(406, 0.085),
        fontsize=10,
        color=VIOLET,
        arrowprops={"arrowstyle": "-", "color": VIOLET},
    )
    ax = panel(fig, [0.633, 0.142, 0.323, 0.225], r"D   0–391 km 内的权重（%）", "x")
    _, m = mode_table()
    other = json.loads(SOURCE.read_text())["modes"]
    prior = np.array(
        [
            [
                z["shell_integrals_uHz_per_unit_dlnm"]["K2"]["rho_gen_mean"][f"h0_{h}"]
                / z["shell_integrals_uHz_per_unit_dlnm"]["K2"]["rho_gen_mean"]["h0_391"]
                for h in (100, 200)
            ]
            for z in other
        ]
    )
    idx = [np.flatnonzero(x == h)[0] for h in (100, 200, 391)]
    vals = [(q["int_" + key][idx[:2]] / q["int_" + key][idx[2]])[None, :] for key in ["h", "k"]] + [
        m[:, 3:5],
        prior,
    ]
    for j, arr in enumerate(vals):
        for i, color in enumerate([TEAL, RUST]):
            row = arr[:, i] * 100
            y = 3 - j + (0.116 if i == 0 else -0.116)
            if len(row) > 1:
                ax.plot([row.min(), row.max()], [y, y], c=color, lw=2)
            ax.scatter(
                row,
                np.full(len(row), y),
                s=29,
                marker="o" if i == 0 else "D",
                color=color,
                zorder=4,
                edgecolor="white",
                linewidths=0.4,
            )
    ax.set_yticks([3, 2, 1, 0], [r"潮汐 $h_2$", r"潮汐 $k_2$", r"同模型 $K_0$", r"原表 $K_2$"])
    ax.set_xticks(range(0, 71, 10))
    ax.set_xlim(0, 70)
    ax.set_ylim(-0.5, 3.5)
    ax.text(
        0.22, -0.246, "●  底部 100 km", transform=ax.transAxes, color=TEAL, ha="center", fontsize=10
    )
    ax.text(
        0.73, -0.246, "◆  底部 200 km", transform=ax.transAxes, color=RUST, ha="center", fontsize=10
    )
    fig.text(
        0.065,
        0.031,
        r"C、D 固定波速。$K_0$ 为九个模态的中心频率核，$K_2$ 为 GavinNull 原表的八个分裂核。各自归一化，仅比较高度分布。",
        color=GREY,
        fontsize=10,
    )
    return fig


def profiles():
    fig = plt.figure(figsize=(12.3, 6.7))
    heading(
        fig,
        "两个弹性潮汐读数相同，九个模态的预测频率仍有差别",
        r"示例只改变底部 1050 km 内的密度和模量。两球的总质量、轴转动惯量、$M_2$ 的 $h_2$ 与 $k_2$ 分别相等。",
    )
    ax = panel(fig, [0.075, 0.251, 0.420, 0.485], "A   相对参考密度的变化（%）")
    edges = CASES[1050][0]
    v = np.array(EXAMPLES[1050])
    ax.axhline(0, color=GREY, lw=0.8)
    for sign, color, tag, ls in [(1, TEAL, "甲  底部增密", "-"), (-1, RUST, "乙  底部减密", "--")]:
        vals = sign * v
        ax.stairs(vals, edges, color=color, lw=2.4, ls=ls, baseline=None, label=tag)
        for i in range(len(vals)):
            ax.scatter((edges[i] + edges[i + 1]) / 2, vals[i], s=28, c=color, zorder=3)
    ax.set_xticks(edges)
    ax.set_xlim(0, 1050)
    ax.set_yticks([-0.6, -0.3, 0, 0.3, 0.6])
    ax.set_ylim(-0.72, 0.72)
    ax.legend(loc="lower center", ncols=2, bbox_to_anchor=(0.5, -0.354), fontsize=10.5)
    ax.set_xlabel("核幔边界以上高度（km）")
    ax = panel(fig, [0.603, 0.251, 0.350, 0.485], "B   模态中心频率差  甲减乙（μHz）", "x")
    keys, rows = mode_table()
    d = rows[:, -1]
    x = np.arange(len(d))
    ax.axvline(0, color=GREY, lw=0.85)
    for j, val in enumerate(d):
        color = BLUE if val > 0 else VIOLET
        ax.plot([0, val], [j, j], lw=2.3, c=color)
        ax.plot(val, j, "o", c=color, markersize=6)
        ax.text(
            val + (0.22 if val > 0 else -0.22),
            j,
            f"{val:+.3f}",
            va="center",
            ha="left" if val > 0 else "right",
            color=color,
            fontsize=10.5,
        )
    ax.set_ylim(len(d) - 0.5, -0.5)
    ax.set_yticks(x, keys)
    ax.set_xticks([-6, -4, -2, 0, 2])
    ax.set_xlim(-8.02, 2.25)
    ax.set_xlabel("频率差（μHz）")
    fig.text(
        0.065,
        0.053,
        r"各向同性、无海水、无频散，固定纵横波速度。图示为球对称模型的计算差，未使用实测频率或 GPS 残差。",
        color=GREY,
        fontsize=10.5,
    )
    return fig


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("font", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--dpi", type=int, default=162)
    args = p.parse_args()
    setup(args.font)
    for fun in (curves, profiles):
        with (args.out / (fun.__name__ + ".png")).open("xb") as file:
            fun().savefig(file, dpi=args.dpi, facecolor="white", format="png")
