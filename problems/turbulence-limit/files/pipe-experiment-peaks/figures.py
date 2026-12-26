"""Figures made from derived estimates only. CC BY 4.0, dainuofei."""

import matplotlib

matplotlib.use("Agg")
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from physics import predict

INK = '#1b2f41'
GREY = '#536a79'
GRID = '#dbe4e8'
LOG = '#9b5320'
POW = '#5c539c'
COLORS = ['#00716a', '#10619b', '#a23357', '#00716a']


def prepare(ax):
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['bottom', 'left']].set_color('#adbec8')
    ax.tick_params(color='#adbec8', labelcolor=GREY, length=3)
    ax.set_axisbelow(True)


def panel(ax, letter, title, subtitle):
    ax.text(0, 1.19, letter, transform=ax.transAxes, fontsize=12, weight='bold', color=GREY)
    ax.text(0.075, 1.19, title, transform=ax.transAxes, fontsize=13.3, weight='bold', color=INK)
    ax.text(0, 1.065, subtitle, transform=ax.transAxes, color=GREY, fontsize=10)


def label(ax, x, y, txt, offset, c):
    ax.annotate(
        txt,
        (x, y),
        xytext=offset,
        textcoords='offset points',
        ha='center',
        va='center',
        color=c,
        size=9.3,
        weight='bold',
        bbox={"boxstyle": 'round,pad=.06', "fc": 'white', "ec": 'none', "alpha": 0.95},
        arrowprops={"arrowstyle": '-', "color": c, "lw": 0.65, "shrinkB": 5},
        zorder=6,
    )


def first(out, d):
    fig, axes = plt.subplots(2, 2, figsize=(12, 8.2))
    fig.subplots_adjust(left=0.066, right=0.977, bottom=0.117, top=0.78, hspace=0.63, wspace=0.16)
    fig.text(
        0.066,
        0.951,
        'Near-wall axial variance in smooth pipes',
        weight='bold',
        color=INK,
        fontsize=18,
    )
    fig.text(
        0.066,
        0.901,
        r'Inner maximum in $5\leq y^+\leq40$   /   labels give sensor dimensions in wall units',
        color=GREY,
        fontsize=11,
    )
    xg = np.log([a['re'] for a in d['DNS']])
    pg = [a['qP'] for a in d['DNS']]
    for i, ax in enumerate(axes.flat):
        prepare(ax)
        ax.set_xlim(6.03, 10.97)
        ax.set_ylim(7.05, 10.98)
        ax.set_yticks(np.arange(7.5, 10.51, 0.5))
        ax.set_xticks([6.5, 7, 7.5, 8, 8.5, 9, 9.5, 10, 10.5])
        ax.grid(axis='y', color=GRID, lw=0.65)
        if i != 3:
            for j, color in enumerate((LOG, POW)):
                xs = np.linspace(xg[0], 10.8, 150)
                ax.plot(
                    xs,
                    predict(d['coeff_BG'], np.exp(xs))[j],
                    ls='-' if j == 0 else (0, (5, 2.5)),
                    color=color,
                    lw=1.45,
                    zorder=1,
                )
        ax.plot(xg, pg, marker='D', ms=5.7, mec='white', mew=0.65, mfc=INK, ls='none', zorder=3)
        ax.axvline(xg[-1], ls=':', color='#99acb9', lw=0.9, zorder=0)
        if i % 2 == 0:
            ax.set_ylabel(r'$P$', fontsize=13, rotation=0, labelpad=12)
        if i > 1:
            ax.set_xlabel(r'$\ln Re_\tau$', fontsize=12, labelpad=2)
    a, b, c, e = axes.flat
    panel(
        a,
        'A',
        'CICLoPE  ·  single wire',
        r'Corrected, 250 $\mu$m probe only    /    wire length $\ell^+$',
    )
    for z, off in zip(
        [q for q in d['Fiorini'] if q['probe'] == 3],
        [(-9, -25), (-12, 22), (2, 25), (-6, -33), (6, 25)],
    ):
        x, y = np.log(z['re']), z['corr_P']
        a.scatter(x, y, color=COLORS[0], s=46, edgecolors='white', lw=0.8, zorder=5)
        label(a, x, y, f"{z['L']:.1f}", off, COLORS[0])
    panel(
        b,
        'B',
        'Princeton  ·  NSTAP',
        r'Corrected, six bracketed runs    /    wire length $\ell^+$',
    )
    for i, (z, off) in enumerate(
        zip(d['Superpipe'][:6], [(-7, 24), (0, 25), (6, -29), (3, -29), (0, -27), (1, -28)])
    ):
        x, y = np.log(z['re']), z['P']
        b.errorbar(
            x,
            y,
            yerr=z['errV'],
            fmt='s',
            ms=6,
            mec=COLORS[1],
            mfc='white' if i in (0, 4, 5) else COLORS[1],
            color=COLORS[1],
            capsize=3,
            lw=1,
            zorder=5,
        )
        label(b, x, y, f"{z['L']:.1f}", off, COLORS[1])
    panel(
        c,
        'C',
        'NMIJ Hi-Reff  ·  LDV',
        r'2022, treated as corrected   /   case 1 $L^+$ for reference',
    )
    offsets = [
        (-9, 22),
        (-14, 23),
        (6, -24),
        (-12, 20),
        (-12, 23),
        (-6, 25),
        (6, -35),
        (-4, 26),
        (8, 22),
    ]
    for z, m, off in zip(d['HiReff'][:9], d['Ono_Fig9'], offsets):
        x, y = np.log(z['re']), z['P']
        c.scatter(x, y, marker='^', s=58, color=COLORS[2], edgecolors='white', lw=0.7, zorder=5)
        length = m['L1label'] or m['L1rank']
        label(c, x, y, f"{length:.1f}" + ('*' if m['rank_only'] else ''), off, COLORS[2])
    panel(
        e,
        'D',
        'CICLoPE  ·  planar PIV',
        r'Uncorrected, Willert et al. (2017)    /    sheet depth $IW_z^+$',
    )
    for z, off in zip(d['Willert'], [(-8, 24), (-11, 22), (-7, 25), (0, -25), (5, 25)]):
        x, y = np.log(z['re']), z['P']
        e.errorbar(
            x,
            y,
            yerr=z['dP'],
            fmt='o',
            mec=COLORS[3],
            mfc='white',
            ms=4,
            color=COLORS[3],
            capsize=4,
            lw=1.3,
            zorder=4,
        )
        label(e, x, y, f"{z['Z']:.1f}", off, COLORS[3])
    # No law curves in the uncorrected panel.
    fig.legend(
        handles=[
            Line2D([], [], marker='D', color=INK, ms=5, ls='none', label='Rome B–G'),
            Line2D([], [], color=LOG, lw=1.5, label='log (A–C)'),
            Line2D([], [], color=POW, ls='--', lw=1.5, label=r'$-1/4$ (A–C)'),
        ],
        frameon=False,
        bbox_to_anchor=(0.987, 0.982),
        loc='upper right',
        ncols=3,
        handlelength=1.7,
        columnspacing=1.3,
        fontsize=10,
    )
    fig.text(
        0.066,
        0.025,
        'Dotted line at DNS G.   B: ±3.4% on V, open outside 3300–20000.   C: * by rank, probe uncertain.   D: published bars.',
        color=GREY,
        fontsize=9.4,
    )
    fig.savefig(out / 'peaks.png', dpi=180, facecolor='white')
    plt.close(fig)


def second(out, d):
    fig, (l, r) = plt.subplots(1, 2, figsize=(12, 5.7), sharey=True)
    fig.subplots_adjust(left=0.252, right=0.97, bottom=0.222, top=0.714, wspace=0.14)
    fig.text(
        0.037,
        0.925,
        'CICLoPE wire pairs at nearly matched Reynolds numbers',
        color=INK,
        fontsize=17,
        weight='bold',
    )
    fig.text(
        0.037,
        0.861,
        'Each row uses the original measured sites.  The forward model averages DNS along each wire, then selects the maximum.',
        color=GREY,
        fontsize=10.7,
    )
    for ax in (l, r):
        prepare(ax)
        ax.grid(axis='x', lw=0.65, color=GRID)
        ax.set_ylim(-0.62, 5.58)
        ax.tick_params(axis='y', length=0)
    l.set_title('Short minus long wire', loc='left', size=12, weight='bold', pad=12)
    r.set_title('Model minus observation', loc='left', size=12, weight='bold', pad=12)
    fig.text(0.037, 0.747, r'$Re_\tau$ pairs', size=11, color=INK, weight='bold')
    fig.text(0.152, 0.747, r'Lengths $\ell^+$', size=11, color=INK, weight='bold')
    l.set_yticks([])
    l.set_xlim(-0.11, 3.54)
    r.set_xlim(-0.41, 1.28)
    r.axvline(0, ls='-', lw=1, color='#7b929f')
    for y, p in zip(range(5, -1, -1), d['pairs']):
        x, m, err = p['raw_drop'], p['pred_log'], p['excess_log']
        for ax in (l, r):
            if y % 2 == 0:
                ax.axhspan(y - 0.47, y + 0.47, fc='#f0f5f6', ec='none', zorder=-2)
        for xp, t in [
            (0.037, f"{p['short']:>5} / {p['long']:>5}"),
            (0.152, f"{p['Ls']:4.1f} / {p['Ll']:4.1f}"),
        ]:
            l.annotate(
                t,
                xy=(xp, y),
                xycoords=(fig.transFigure, l.transData),
                va='center',
                ha='left',
                fontsize=9.8,
                family='DejaVu Sans Mono',
                color=INK,
            )
        l.plot([x, m], [y, y], color='#92a9b7', lw=1.8, zorder=2)
        l.scatter(x, y, s=45, c=COLORS[0], zorder=4, label='Observed' if y == 5 else '')
        l.scatter(
            m,
            y,
            s=52,
            marker='D',
            fc='white',
            ec=LOG,
            lw=1.5,
            zorder=3,
            label='Model' if y == 5 else '',
        )
        r.plot(
            [p['DNS_min'], p['DNS_max']],
            [y + 0.10, y + 0.10],
            lw=3.7,
            color=POW,
            solid_capstyle='round',
            label='B–G templates' if y == 5 else '',
        )
        r.plot(
            [p['length_min'], p['length_max']],
            [y - 0.10, y - 0.10],
            lw=2.8,
            color='#649ca6',
            solid_capstyle='round',
            label=r'$\ell^+$ scaled by 0.9 or 1.1' if y == 5 else '',
        )
        r.scatter(err, y, s=34, zorder=5, ec='white', fc=INK, lw=0.8)
        r.annotate(
            f'{err:+.2f}',
            (err, y),
            xytext=(0, 9),
            textcoords='offset points',
            va='bottom',
            ha='center',
            fontsize=9,
            color=INK,
        )
    l.set_xlabel(r'Drop in uncorrected $P$')
    r.set_xlabel(r'Excess drop in $P$')
    for ax in (l, r):
        ax.legend(
            frameon=False,
            ncols=2,
            bbox_to_anchor=(0.5, -0.185),
            loc='upper center',
            fontsize=9.7,
            columnspacing=1.2,
            handlelength=1.5,
            handletextpad=0.65,
        )
    fig.text(
        0.037,
        0.025,
        'Bars span model scenarios.   Main estimates use the log baseline and the G profile and spectrum above the DNS range.',
        color=GREY,
        fontsize=9.6,
    )
    fig.savefig(out / 'pairs.png', dpi=180, facecolor='white')
    plt.close(fig)


def overview(out, d):
    """Four selected scalar facts and two contrasts. No profile reconstruction."""
    fig, (ax, other) = plt.subplots(
        1, 2, figsize=(12, 5.7), gridspec_kw={'width_ratios': [1.32, 1]}
    )
    fig.subplots_adjust(left=0.065, right=0.97, bottom=0.20, top=0.755, wspace=0.25)
    fig.text(
        0.038, 0.918, 'Near-wall variance in three pipes', fontsize=18, weight='bold', color=INK
    )
    fig.text(
        0.038,
        0.853,
        'Four selected peaks near $Re_\\tau=20,000$ and two comparisons with the fitted gap.',
        fontsize=11,
        color=GREY,
    )
    for a in (ax, other):
        prepare(a)
        a.grid(axis='y', color=GRID, lw=0.7)
    ax.set_xlim(6.05, 10.85)
    ax.set_ylim(7.2, 10.7)
    ax.set_ylabel(r'$P$', rotation=0, labelpad=12, size=13)
    ax.set_xlabel(r'$\ln Re_\tau$', size=12)
    ax.set_title('A    Corrected sample maxima', loc='left', fontsize=12, weight='bold', pad=13)
    xx = np.log([p['re'] for p in d['DNS']])
    ax.axvspan(xx[-1], 10.85, color='#f3f5f7')
    ax.axvline(xx[-1], lw=0.8, color='#8298a9', ls=':')
    ax.plot(
        xx,
        [p['qP'] for p in d['DNS']],
        ls='none',
        marker='D',
        ms=6,
        mfc=INK,
        mec='white',
        zorder=4,
    )
    x = np.linspace(xx[0], 10.35, 160)
    log, pow_ = predict(d['coeff_BG'], np.exp(x))
    ax.plot(x, log, color=LOG, lw=1.5)
    ax.plot(x, pow_, color=POW, lw=1.5, ls='--')
    ax.text(6.25, 10.45, 'Rome B–G', fontsize=10, color=INK, weight='bold')
    ax.text(6.25, 10.15, 'Log fit', color=LOG, fontsize=10)
    ax.text(6.25, 9.9, 'Power fit', color=POW, fontsize=10)
    ax.text(10.1, 7.4, 'Extrapolation', color=GREY, fontsize=9, ha='center')
    hot = {r['re']: r for r in d['Fiorini']}
    for row, key, label_, off, color, sym in [
        (hot[23049], 'corr_P', 'CICLoPE', (-64, 6), COLORS[0], 'o'),
        (hot[22892], 'corr_P', 'CICLoPE', (5, -36), COLORS[0], 'o'),
        (d['HiReff'][8], 'P', 'Hi-Reff   LDV', (-77, -4), COLORS[2], '^'),
        (d['Superpipe'][4], 'P', 'Superpipe', (-48, -34), COLORS[1], 's'),
    ]:
        x, y = np.log(row['re']), round(row[key], 3)
        ax.scatter(x, y, s=55, marker=sym, fc=color, ec='white', lw=0.9, zorder=5)
        if 'L' in row:
            label_ += f"   {row['L']:.1f}"
        label(ax, x, y, label_, off, color)
    other.set_title(
        'B    Fit range and peak differences', loc='left', fontsize=12, weight='bold', pad=13
    )
    other.set_ylabel(r'$|\Delta P|$', rotation=0, labelpad=14)
    other.set_ylim(0, 1.0)
    other.set_xlim(-0.6, 1.6)
    other.set_xticks([0, 1], ['Wire pair\n22,892 / 23,049', 'PIV windows\n44,700'])
    span = np.ptp([r['P'] for r in d['Bellani_Fig8']])
    levels = [hot[23049]['corr_P'] - hot[22892]['corr_P'], span]
    for i, r in enumerate([22892, 44700]):
        for j, k in enumerate(['BG', 'BF', 'BE']):
            gap = abs(np.diff(predict(d['coeff_' + k], r))[0])
            x = i + 0.27 * (j - 1)
            other.bar([x], [gap], width=0.225, color=['#247e80', '#6aa5a5', '#a5c9c6'][j])
            other.text(
                x,
                0.045,
                'B–' + k[-1],
                ha='center',
                size=9,
                weight='bold',
                color='white' if not j else INK,
            )
            other.text(
                x,
                gap + (-0.062 if 0 < levels[i] - gap < 0.075 else 0.025),
                f'{gap:.3f}',
                ha='center',
                size=9,
                color=INK,
            )
        y = levels[i]
        other.hlines(y, i - 0.43, i + 0.43, color=LOG, lw=2)
        other.text(i - 0.42, y + 0.024, f'{y:.3f}', weight='bold', color=LOG, ha='left', size=10)
    fig.text(
        0.038,
        0.064,
        'A   Labels give wire length in wall units. LDV probe identity is uncertain. Diamonds show the six DNS peaks.',
        color=GREY,
        fontsize=9.6,
    )
    fig.text(
        0.038,
        0.022,
        'B   Bars give the gap between the two fits at 22,892 or 44,700. Brown lines give the measured contrasts.',
        color=GREY,
        fontsize=9.6,
    )
    fig.savefig(out / 'comparison.png', dpi=180, facecolor='white')
    plt.close(fig)


def third(out, d):
    """Signed gain divided by the allowed magnitude in that direction."""
    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(12, 5.3))
    fig.subplots_adjust(left=0.09, right=0.973, top=0.72, bottom=0.22, wspace=0.10)
    fig.text(
        0.035,
        0.908,
        'Can one variance multiplier per run reach the fitted peak?',
        size=17,
        weight='bold',
        color=INK,
    )
    fig.text(
        0.035,
        0.833,
        'CICLoPE, 250 μm wire.  A target is attainable inside the shaded band.  Each panel refits both laws to the indicated DNS cases.',
        color=GREY,
        size=10.4,
    )
    for j, (ax, k) in enumerate(zip(axes, ('BG', 'BF', 'BE'))):
        prepare(ax)
        ax.set_title('B–' + k[-1], weight='bold', pad=10)
        ax.set_xlim(-1.52, 1.52)
        ax.set_xticks([-1.5, -1, -0.5, 0, 0.5, 1, 1.5])
        ax.set_ylim(-0.55, 4.55)
        ax.set_yticks(range(5), [f"{r['re']:,}" for r in reversed(d['gains'][k + '_all'])])
        ax.tick_params(axis='x', labelsize=9)
        ax.tick_params(axis='y', length=0, pad=10)
        ax.axvspan(-1, 1, fc='#e1f2f0')
        ax.vlines([-1, 1], -0.55, 4.55, color='#599b95', lw=1.0)
        ax.axvline(0, color='#b5c2c7', lw=0.9)
        ax.grid(axis='y', color='white', lw=1.4)
        ax.spines['left'].set_visible(False)
        for i, (a, b) in enumerate(zip(d['gains'][k + '_window'], d['gains'][k + '_all'])):
            for key, col, offset, marker in [
                ('log_grid', LOG, 0.20, '^'),
                ('pow_grid', POW, -0.20, 'D'),
            ]:
                x = [q[key]['g'] / abs(q['g_min' if q[key]['g'] < 0 else 'g_max']) for q in (a, b)]
                y = 4 - i + offset
                # Separate symbols vertically when their gains nearly coincide.
                ax.plot(x, [y + 0.075, y - 0.075], color=col, alpha=0.65, lw=1.2)
                ax.scatter(
                    x[0],
                    y + 0.075,
                    s=30,
                    marker=marker,
                    facecolor='white',
                    edgecolor=col,
                    linewidth=1.2,
                    zorder=4,
                )
                ax.scatter(
                    x[1],
                    y - 0.075,
                    s=38,
                    marker=marker,
                    facecolor=col,
                    edgecolor='white',
                    linewidth=0.6,
                    zorder=5,
                )
    axes[0].text(-0.17, 1.04, r'$Re_\tau$', transform=axes[0].transAxes, color=GREY)
    fig.text(
        0.527,
        0.123,
        'Required gain / allowed magnitude in that direction',
        ha='center',
        size=11,
        color=INK,
    )
    from matplotlib.legend_handler import HandlerTuple

    def icons(full):
        return tuple(
            Line2D([], [], ls='none', marker=m, mec=c, mfc=c if full else 'white', ms=6)
            for m, c in (('^', LOG), ('D', POW))
        )

    fig.legend(
        [*icons(True), icons(False), icons(True)],
        ['Log', 'Power', r'Bars at $5\leq y^+\leq 40$', 'Bars at all measured positions'],
        handler_map={tuple: HandlerTuple(ndivide=None, pad=0.4)},
        loc='lower center',
        bbox_to_anchor=(0.524, 0.006),
        frameon=False,
        ncols=4,
    )
    fig.savefig(out / 'sensitivity.png', dpi=180, facecolor='white')
    plt.close(fig)


def fourth(out, d):
    """One physical wire for both NBS runs; increments and levels."""
    n = d['NBS']
    a, b = n['cases']
    x = np.array([r['inches'] for r in n['curve']]) * 1000
    l = np.array([r['low'] for r in n['curve']]) - a['P']
    h = np.array([r['high'] for r in n['curve']]) - b['P']
    u = n['equal_length']['max']
    root = u['inches'] * 1000
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 5.1))
    fig.subplots_adjust(left=0.07, right=0.968, top=0.698, bottom=0.231, wspace=0.23)
    fig.text(
        0.07,
        0.917,
        f"Matching the rise leaves both predicted peaks {u['residual_low']:.2f} too high",
        fontsize=18,
        color=INK,
        weight='bold',
    )
    fig.text(
        0.07,
        0.84,
        'NBS pipe   /   Assumed common wire length at both speeds   /   Rome DNS sampled at the published sites',
        color=GREY,
        fontsize=11,
    )
    for ax in left, right:
        prepare(ax)
        ax.set_xlim(9.8, 25.2)
        ax.set_xticks(np.arange(10, 26, 3))
        ax.set_xlabel('Physical wire length  (0.001 in)', fontsize=10.2)
        ax.axvline(root, color='#94a7b8', ls=':', lw=1.2, zorder=0)
        ax.grid(axis='y', color=GRID, lw=0.68)
        ax.axhline(0, color='#869bac', lw=0.9)
    t, c = COLORS[:2]
    left.set_title(
        r'A    Peak increment, high $-$ low', loc='left', fontsize=12.3, weight='bold', pad=12
    )
    left.set_ylim(-1.25, 1.02)
    left.plot(x, h - l + u['delta'], lw=2.1, color=POW)
    left.axhline(u['delta'], ls='--', lw=1.7, c=LOG)
    left.scatter(root, u['delta'], color=INK, ec='white', lw=0.9, s=53, zorder=5)
    left.text(
        24.7, u['delta'] + 0.079, f"Measured  +{u['delta']:.3f}", color=LOG, ha='right', size=10.2
    )
    left.text(24.7, -0.66, 'Filtered DNS', color=POW, ha='right', size=10)
    left.text(
        10.1,
        0.803,
        f"Same increment at {root:.2f}",
        color=INK,
        size=10,
        bbox={"facecolor": 'white', "ec": 'none', "pad": 1.3},
    )
    right.set_title(
        'B    Predicted minus observed peak', loc='left', fontsize=12.3, weight='bold', pad=12
    )
    right.set_ylim(-0.57, 1.75)
    right.plot(x, l, color=t, lw=2.1)
    right.plot(x, h, color=c, lw=2.1)
    right.text(
        24.7,
        l[-1] + 0.09,
        rf"Low   $Re_\tau \approx {a['re']:.0f}$",
        color=t,
        ha='right',
        size=10.2,
    )
    right.text(
        24.7, 0.20, rf"High   $Re_\tau \approx {b['re']:.0f}$", color=c, ha='right', size=10.2
    )
    right.scatter(root, u['residual_low'], s=53, color=INK, ec='white', lw=0.9, zorder=5)
    right.annotate(
        f"Both high by {u['residual_low']:.3f}",
        xy=(root, u['residual_low']),
        xytext=(16.0, 1.45),
        color=INK,
        size=10.2,
        arrowprops={"arrowstyle": '-', "color": GREY, "lw": 0.9, "shrinkB": 6},
    )
    fig.text(
        0.07,
        0.052,
        'The vertical guide marks a constructed example.   Laufer (1953, 1954) gives a range of wire lengths, without assigning one to each peak.',
        color=GREY,
        size=9.6,
    )
    fig.savefig(out / 'nbs.png', dpi=180, facecolor='white')
    plt.close(fig)


def charts(out, d):
    with plt.rc_context(
        {
            'font.family': 'DejaVu Sans',
            'font.size': 10,
            'text.color': INK,
            'axes.labelcolor': INK,
            'axes.titlecolor': INK,
            'mathtext.fontset': 'dejavusans',
        }
    ):
        overview(out, d)
        first(out, d)
        second(out, d)
        third(out, d)
        fourth(out, d)


if __name__ == '__main__':
    import argparse
    import json
    from pathlib import Path

    ap = argparse.ArgumentParser(
        description='Render the summary graphics without fetching inputs.'
    )
    ap.add_argument('--input', type=Path, required=True, help='local audit.json from analyse.py')
    ap.add_argument('--out', required=True, type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        ap.error('Use an empty output directory.')
    charts(args.out, json.loads(args.input.read_text(encoding='utf-8')))
