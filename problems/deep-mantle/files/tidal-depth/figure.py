"""Plot a liquid profile, or the volume-only M2 and station comparison.
Optional Matplotlib dependency. Supply a font with Chinese glyphs via --font.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import json
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import numpy as np
from bounds import DEGREES, HEIGHTS, ROOT, observe, problem, spectrum
from compensate import MOVE
from earth import Earth, radial
from fit import read_stations
from harmonics import footprints, synth, templates
from inputs import check_inputs, loading
from matplotlib import colors, font_manager
from matplotlib import pyplot as plt
from network import direction, rms


def data(folder):
    check_inputs(folder)
    k = radial(Earth(10), HEIGHTS, 6)
    raw, _ = footprints(folder / "S40RTS.dat")
    b = templates(raw, DEGREES)[1][2]
    mat, goal = problem(k, DEGREES, b, MOVE, ("Vs",))
    cert = json.loads(
        Path(__file__).with_name("witness.json").read_text(encoding="ascii")
    )
    correction = mat @ np.array(cert["move-shear-fixed"]["x"]).ravel()
    ids, _, z = read_stations()
    lon, lat, _ = loading(folder, ids)
    diff = 1000 * (z[:, 0, 1] - z[:, 0, 2]) * np.exp(-2j * np.deg2rad(lon))
    # longitude centred on 120 E, to show both low-velocity sectors
    u = np.linspace(-180, 180, 481)
    v = np.linspace(-90, 90, 241)
    lam, phi = np.meshgrid((u[1:] + u[:-1]) / 2 + 120, (v[1:] + v[:-1]) / 2)
    rows = []
    for vec, component in [(-goal, np.real), (correction - goal, np.imag)]:
        a = 1000 * spectrum(vec, DEGREES)
        field = component(synth(a, lam, phi))
        site = component(synth(a, lon, lat))
        glob = 1000 * np.linalg.norm(observe("fixed", DEGREES, vec)) / ROOT
        if component == np.imag:
            assert glob < 1e-6
            glob = 1000 * np.linalg.norm(vec) / ROOT
        rows.append((field, glob, rms(site), abs(direction(site, component(diff)))))
    return rows, np.deg2rad(u), np.deg2rad(v), np.deg2rad(lon - 120), np.deg2rad(lat)


def save(fig, out, dpi, baseline):
    fig.text(
        0.947,
        baseline,
        "dainuofei   ·   CC BY 4.0",
        ha="right",
        fontsize=9,
        color="#506779",
    )
    fig.savefig(
        out,
        dpi=dpi,
        metadata={
            "Author": "dainuofei with OpenAI Codex (GPT-6)",
            "Copyright": "CC BY 4.0 https://creativecommons.org/licenses/by/4.0/",
        },
    )
    plt.close(fig)


def draw(folder, out, font, dpi):
    if font:
        font_manager.fontManager.addfont(font)
        family = font_manager.FontProperties(fname=font).get_name()
    else:
        family = "Noto Sans CJK SC"
    dark = "#122e45"
    accent = "#007d77"
    orange = "#b75023"
    mpl.rcParams.update(
        {
            "font.family": [family, "DejaVu Sans"],
            "text.color": dark,
            "axes.labelcolor": dark,
            "xtick.color": dark,
            "ytick.color": dark,
        }
    )
    rows, u, v, lon, lat = data(folder)
    fig = plt.figure(figsize=(12, 7.4), facecolor="white")
    fig.text(0.055, 0.93, "体积分延拓算例中，抵消同相差后仍有正交差", fontsize=21)
    fig.text(
        0.055,
        0.881,
        "致密层从 191 km 加厚到 200 km    /    固定体积声速与参考系    /    黑点为澳洲 360 站",
        fontsize=12,
        color="#425b70",
    )
    palette = colors.LinearSegmentedColormap.from_list(
        "tide", ["#8a3219", "#eb925b", "#fcfaf3", "#5eb6ba", "#04536f"], 257
    )
    for i, (field, g, _, _) in enumerate(rows):
        x0 = 0.058 + 0.466 * i
        ax = fig.add_axes([x0, 0.488, 0.411, 0.327], projection="mollweide")
        label = ["A   只改变密度时的同相差", "B   调整横波速度后的正交差"][i]
        fig.text(x0, 0.824, label, fontsize=13.5)
        fig.text(
            x0 + 0.411,
            0.824,
            f"全球均方根  {g:.3f} μm",
            fontsize=11,
            ha="right",
            color="#425b70",
        )
        mesh = ax.pcolormesh(
            u,
            v,
            field,
            cmap=palette,
            vmin=-1.5,
            vmax=1.5,
            shading="flat",
            rasterized=True,
        )
        ax.set_xticks(np.deg2rad(np.arange(-150, 180, 30)))
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.grid(True, color="#334f60", linewidth=0.5, alpha=0.24)
        ax.spines["geo"].set(color="#728490", linewidth=0.7)
        ax.scatter(lon, lat, s=1.5, color="#101a26", alpha=0.8, linewidths=0)
    cb = fig.colorbar(
        mesh,
        cax=fig.add_axes([0.315, 0.447, 0.37, 0.016]),
        orientation="horizontal",
        ticks=np.arange(-1.5, 1.6, 0.5),
    )
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2, labelsize=9)
    fig.text(0.292, 0.449, "位移差", fontsize=10, ha="right")
    fig.text(0.704, 0.449, "μm", fontsize=10)
    fig.text(0.055, 0.339, "澳洲站网中的信号与解算差异", fontsize=15)
    fig.text(
        0.055,
        0.298,
        "横轴为微米，对数刻度。解差投影衡量处理选择的影响，两套解共用观测。",
        fontsize=10.5,
        color="#425b70",
    )
    ax = fig.add_axes([0.228, 0.101, 0.706, 0.161])
    ax.set_xscale("log")
    ax.set_xlim(0.1, 360)
    ax.set_ylim(-0.6, 1.6)
    ax.set_yticks([1, 0], ["A   同相", "B   正交"], fontsize=12)
    ax.set_xticks(
        [0.1, 0.3, 1, 3, 10, 30, 100, 300],
        ["0.1", "0.3", "1", "3", "10", "30", "100", "300"],
    )
    ax.minorticks_off()
    ax.tick_params(length=0, pad=6)
    ax.grid(True, axis="x", color="#d9e1e4", linewidth=0.7)
    ax.spines[:].set_visible(False)
    for i, (_, _, m, d) in enumerate(rows):
        y = 1 - i
        ax.plot([m, d], [y, y], color="#9cacb4", linewidth=1.4, zorder=2)
        ax.scatter(
            m, y, color=accent, s=82, zorder=3, label="预测差均方根" if not i else None
        )
        ax.scatter(
            d,
            y,
            color=orange,
            marker="D",
            s=64,
            zorder=3,
            label="ESA 减 CODE 投影绝对值" if not i else None,
        )
        ax.annotate(
            f"{m:.3f}",
            (m, y),
            (-9, 0),
            textcoords="offset points",
            color=accent,
            ha="right",
            va="center",
            fontsize=11,
        )
        ax.annotate(
            f"{d:.2f}",
            (d, y),
            (10, 0),
            textcoords="offset points",
            color=orange,
            va="center",
            fontsize=11,
        )
    ax.legend(
        frameon=False,
        ncol=2,
        loc="lower right",
        bbox_to_anchor=(1.02, 1.1),
        fontsize=10.5,
        handletextpad=0.25,
        columnspacing=1,
    )
    fig.text(
        0.055,
        0.022,
        "有限维对照，结构次数 2–6，未拟合截距。地图中央为东经 120°。数据据 Matviichuk 等（2021）重新拟合。",
        fontsize=9,
        color="#506779",
    )
    save(fig, out, dpi, 0.022)


def boundary_plot(out, font, dpi):
    """Use values of the P2 solution itself; no external inputs or smoothed fit."""
    import slip_test

    if font:
        font_manager.fontManager.addfont(font)
        family = font_manager.FontProperties(fname=font).get_name()
    else:
        family = "Noto Sans CJK SC"
    ink = "#192f46"
    grid = "#d9e3eb"
    muted = "#486074"
    orange = "#be4820"
    teal = "#007767"
    blue = "#365c9c"
    mpl.rcParams.update(
        {
            "font.family": [family, "DejaVu Sans"],
            "axes.labelcolor": muted,
            "xtick.color": muted,
            "ytick.color": muted,
            "text.color": ink,
        }
    )
    rows = []

    def collect(x, values, surface, l2, trace):
        # Evaluate every retained polynomial in its own parent coordinates.
        t = np.linspace(-1, 1, 41)
        N = np.array([t * (t - 1) / 2, 1 - t * t, t * (t + 1) / 2])
        keep = x[1:] < 8
        pts = ((x[:-1][keep, None] * (1 - t) + x[1:][keep, None] * (1 + t)) / 2).ravel()
        v = (values[keep] @ N).ravel()
        rows.append((pts, v, values[-1, -1], l2, abs(surface), trace))

    for step in (10.0, 5.0, 2.5, 1.25, 0.625):
        slip_test.solve(step, profile=collect)
    fig = plt.figure(figsize=(12, 5.45), facecolor="white")
    fig.text(
        0.055, 0.884, "表面读数几乎不变，液核顶的切向位移导数却越来越大", fontsize=20
    )
    fig.text(
        0.055,
        0.815,
        "体积分延拓   /   核幔边界上方 191–200 km 的 Y₂₀ 分数密度扰动   /   取 (2, 2) 响应",
        fontsize=11.5,
        color=muted,
    )
    left = fig.add_axes([0.080, 0.236, 0.385, 0.43])
    right = fig.add_axes([0.572, 0.236, 0.30, 0.43])
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, labelsize=10.5)
        ax.grid(axis="y", color=grid, linewidth=0.85)
        ax.set_axisbelow(True)
    fig.text(0.056, 0.710, "A    液核内的切向系数 δV", fontsize=13.5)
    fig.text(0.536, 0.710, "B    相对 10 km 网格的倍数", fontsize=13.5)
    for i, col in [(0, blue), (2, teal), (4, orange)]:
        x, v, *_ = rows[i]
        left.plot(x, v, color=col, lw=2.05, label=f"{10 / 2**i:g} km")
        left.scatter(0, v[-1], color=col, s=27, zorder=4)
    left.set_ylim(-21, 66)
    left.set_xlim(-0.1, 8)
    left.set_yticks([-15, 0, 15, 30, 45, 60])
    left.set_xticks([0, 2, 4, 6, 8])
    left.set_xlabel("从核幔边界向下的距离（km）", labelpad=8, fontsize=11)
    left.legend(
        loc="upper right",
        title="单元宽度上限",
        frameon=False,
        fontsize=10.5,
        title_fontsize=10.5,
    )
    ratios = np.array([row[2:5] for row in rows])
    ratios /= ratios[0].copy()
    right.set_yscale("log", base=2)
    right.set_ylim(0.78, 20)
    right.set_yticks([1, 2, 4, 8, 16], [1, 2, 4, 8, 16])
    right.set_xticks(np.arange(5), ["10", "5", "2.5", "1.25", "0.625"])
    right.set_xlim(-0.1, 4.15)
    right.set_xlabel("单元宽度上限（km）", labelpad=8, fontsize=11)
    for j, (label, col) in enumerate(
        [("液侧端值", orange), ("液区位移范数", teal), ("表面径向值", blue)]
    ):
        v = ratios[:, j]
        right.plot(np.arange(5), v, lw=2.2, color=col, marker="o", ms=5)
        right.annotate(
            f"{label}\n{v[-1]:.2f} 倍",
            (4, v[-1]),
            (11, 0),
            textcoords="offset points",
            va="center",
            fontsize=10.5,
            color=col,
        )
    fig.text(
        0.055,
        0.038,
        "图 A 为分片二次解。图 B 比较绝对值，位移范数按液区体积计算。所有导数均无量纲，未拟合观测。",
        color=muted,
        fontsize=10.5,
    )
    save(fig, out, dpi, 0.038)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "folder",
        type=Path,
        nargs="?",
        help="supply a model directory only for the station plot",
    )
    cli.add_argument("out", type=Path)
    cli.add_argument("--font", type=Path)
    cli.add_argument("--dpi", type=int, default=160)
    args = cli.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    if args.folder is None:
        boundary_plot(args.out, args.font, args.dpi)
    else:
        draw(args.folder, args.out, args.font, args.dpi)
