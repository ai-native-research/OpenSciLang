"""Read published symbols from the identified PDFs. No vector paths or
third-party images are exported. Coordinates are specific to the hashed files.
CC BY 4.0, dainuofei. See README.md for sources and scope.
"""

from collections import defaultdict

import ldv_marks
import numpy as np
import pymupdf as pdf


def centre(r):
    return (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2


def colored(draw):
    c = draw["color"] or draw["fill"] or (0,)
    return max(c) - min(c) > 0.23


def ticks(draws, top, bottom, left, step):
    """Fiorini log abscissa. Use actual labelled ticks, not width of box."""
    chosen = []
    for d in draws:
        b = d["rect"]
        if (
            d["type"] == 's'
            and b.width < 0.002
            and 1.2 < b.height < 2.3
            and abs(b.y1 - bottom) < 0.025
            and min(abs(b.x0 - left - i * step) for i in range(5)) < 0.04
        ):
            chosen.append(b.x0)
    assert len(chosen) == 5, chosen
    m, x = np.polyfit(np.arange(5), sorted(chosen), 1)
    assert max(abs(np.sort(chosen) - x - m * np.arange(5))) < 0.003
    assert any(
        abs(d["rect"].x0 - x) < 0.01
        and abs(d["rect"].y0 - top) < 0.01
        and abs(d["rect"].y1 - bottom) < 0.01
        for d in draws
    )
    return x, m


def diamonds(draws, x0, xstep, top, bottom, legend=None):
    # Five coloured diamonds ordered by probe-3 run (Table 2.2).
    palette = (
        (0.15, 0.32, 0.64),
        (0, 0.58, 0.79),
        (0.41, 0.74, 0.27),
        (0.84, 0.59, 0.16),
        (0.93, 0.11, 0.14),
    )
    series = [[] for _ in palette]
    for d in draws:
        b = d["rect"]
        if not (
            d["type"] == 's'
            and 4.4 < b.width < 4.6
            and 5.9 < b.height < 6.1
            and colored(d)
            and top < b.y0
            and b.y1 < bottom
        ):
            continue
        x, y = centre(b)
        if legend and abs(x - legend) < 0.03 and y < top + 37:
            continue
        dist = np.linalg.norm(np.array(palette) - d['color'], axis=1)
        assert min(dist) < 0.02
        abscissa = 10 ** ((x - x0) / xstep)
        ordinate = (bottom - y) / (bottom - top)
        series[np.argmin(dist)].append((abscissa, ordinate))
    return [np.array(sorted(s)).T for s in series]


def fiorini(path):
    """Fiorini 2017, pp.53,77–79 and 130–132. Match probe 3 explicitly."""
    with pdf.open(path) as doc:
        a, b, c, p, q, s = [doc[i - 1].get_drawings() for i in (88, 89, 90, 141, 142, 143)]
    raw_axis = (*ticks(a, 411.056, 555.093, 192.014, 48.091), 411.056, 555.093)
    corr_axis = (*ticks(b, 426.560, 571.446, 190.586, 48.375), 426.560, 571.446)
    pre = diamonds(a, *raw_axis, 330.79)
    post = diamonds(b, *corr_axis, 332.17)
    peaks = diamonds(c, *ticks(c, 147.38, 292.26, 190.586, 53.094), 147.38, 292.26)
    panels = [
        (p, 277.833, 379.362, 311.494, 34.757, 2),
        (p, 477.200, 578.730, 311.494, 34.757, 3),
        (q, 143.586, 245.229, 311.317, 34.797, 3),
        (q, 328.094, 430.086, 310.780, 34.237, 0),
        (s, 143.889, 245.420, 311.483, 32.325, 3),
    ]
    re_tau = [6699, 14768, 22892, 30969, 37558]
    result = []
    for i, (draws, top, bot, left, step, vmin) in enumerate(panels):
        x, v = pre[i]
        x1, w = post[i]
        v, w = 2 + 9 * v, 2 + 9 * w
        n = [45, 45, 45, 44, 45][i]
        assert len(x) == len(x1) == n and np.all(np.diff(x) > 0)
        assert np.max(abs(np.log(x / x1))) < 0.0002
        # Fig. 4.9 vs the tabulated Re_tau: second identification independent of colour.
        (rr,), (pp,) = peaks[i]
        assert abs(100 * rr / re_tau[i] - 1) < 0.00025
        # Global uncertainty illustrated for UNCORRECTED profiles. Two vertical
        # strokes per point meet at the measured central ordinate.
        xx, mm = ticks(draws, top, bot, left, step)
        bars = defaultdict(list)
        for draw in draws:
            r = draw['rect']
            if (
                draw['type'] == 's'
                and r.x0 > left
                and top - 1 < r.y0 < bot
                and r.width < 0.005
                and r.height > 0.3
                and 1.90 < sum(draw['color']) < 2.07
            ):
                bars[round(r.x0, 3)].append((r.y0, r.y1))
        assert len(bars) == n and all(len(z) == 2 for z in bars.values()), len(bars)
        yy = 10 ** ((np.array(sorted(bars)) - xx) / mm)
        edges = np.array([sorted(np.ravel(bars[k])) for k in sorted(bars)])
        assert np.max(abs(edges[:, 1] - edges[:, 2])) < 0.004
        var = vmin + (bot - edges[:, 1]) / (bot - top) * (11 - vmin)
        lo = (edges[:, 3] - edges[:, 1]) / (bot - top) * (11 - vmin)
        hi = (edges[:, 1] - edges[:, 0]) / (bot - top) * (11 - vmin)
        result.append(
            {
                "re": re_tau[i],
                "raw_axis": raw_axis,
                "corr_axis": corr_axis,
                "y": x,
                "v": v,
                "yc": x1,
                "vc": w,
                "fig49re": 100 * rr,
                "fig49p": 4 + 12 * pp,
                "ya": yy,
                "va": var,
                "bar_unit_per_pt": (11 - vmin) / (bot - top),
                "errlo": lo,
                "errhi": hi,
            }
        )
    return result


def willert(path):
    """Willert et al. 2017 manuscript, Fig. 7 bars. Fig. 5 zoom for a
    cross-check only: do not treat the polyline vertices as observation sites."""
    with pdf.open(path) as doc:
        d7, d5 = doc[7].get_drawings(), doc[6].get_drawings()
        import re

        # Five experiment labels are in Fig. 6, not in Fig. 7.
        labels = list(
            map(int, re.findall(r'Reτ = (\d+)', doc[7].get_text().split('Figure 6.')[0]))
        )[-5:]
        assert len(labels) == 5 and labels == sorted(labels)

    def read_bars(top, bottom, left, right, rmin, rmax, low, high):
        rows = []
        for d in d7:
            b = d['rect']
            if (
                colored(d)
                and d['type'] == 's'
                and b.width < 0.005
                and b.height > 0.1
                and top < b.y0
                and b.y1 < min(bottom, 325 if high == 11 else bottom)
                and left < b.x0 < right
            ):
                x, y = centre(b)
                rows.append(
                    (
                        rmin * (rmax / rmin) ** ((x - left) / (right - left)),
                        low + (high - low) * (bottom - y) / (bottom - top),
                        b.height / 2 * (high - low) / (bottom - top),
                    )
                )
        assert len(rows) == 5
        return sorted(rows)

    P = read_bars(254.397, 392.763, 178.058, 358.455, 1e3, 1e5, 7, 11)
    Y = read_bars(325.812, 379.373, 278.113, 353.099, 1e2, 1e5, 14.5, 17)
    curves = []
    colors = [(0, 1, 0), (0, 0.502, 0.502), (0, 0, 1), (0.502, 0, 1), (1, 0, 0)]
    for col in colors:
        (curve,) = [
            d
            for d in d5
            if d['color']
            and np.linalg.norm(np.array(d['color']) - col) < 0.005
            and d['rect'].x1 > 395
            and 70 < d['rect'].y0 < 95
            and len(d['items']) > 10
        ]
        edges = [item[1] for item in curve['items']] + [curve['items'][-1][-1]]
        x, y = np.array([(x, y) for x, y in edges if 311.24 < x < 389.70]).T
        y = 8 + (116.836 - y) / (116.836 - 73.251) * 2
        x = 10 * 2 ** ((x - 324.486) / (365.627 - 324.486))
        assert np.all(np.diff(x) > 0)
        curves.append((x[y.argmax()], y.max(), np.interp(np.log(15), np.log(x), y)))
    out = []
    for reynolds, (rx, v, dv), (ry, y, dy), (ty, tp, t15) in zip(labels, P, Y, curves):
        out.append(
            {
                "re": reynolds,
                "reP": rx,
                "reY": ry,
                "P": v,
                "y": y,
                "dP": dv,
                "dy": dy,
                "curveY": ty,
                "curveP": tp,
                "curve15": t15,
            }
        )
    return out


def fiorini_other(path):
    """Figs. 4.20–4.23. Only shaped markers are observations. Read the
    corrected profiles separately, at paired abscissae. Circle centres are offset by ~0.17 PDF pt.
    """
    with pdf.open(path) as doc:
        a, b = [doc[i - 1].get_drawings() for i in (101, 102)]
    # plot, top, bottom, left, major x spacing, marker to probe-3 & other probes
    with pdf.open(path) as doc:
        c = doc[89].get_drawings()
    l49, d49 = ticks(c, 147.38, 292.26, 190.586, 53.094)
    summary = defaultdict(list)
    for mark in c:
        r = mark['rect']
        if mark['type'] == 's' and colored(mark) and 3 < r.width < 4.6 and 3 < r.height < 6.1:
            xx, zz = centre(r)
            if l49 < xx < l49 + 4 * d49 and 147.38 < zz < 292.26:
                summary[mark['items'][0][0]].append(
                    (10 ** (2 + (xx - l49) / d49), 4 + 12 * (292.26 - zz) / (292.26 - 147.38))
                )
    assert sum(map(len, summary.values())) == 11
    panels = [
        (a, 196.186, 341.073, 190.586, 48.375, {'qu': (6699, 45), 'l': (6510, 45)}),
        (
            a,
            437.504,
            583.293,
            189.073,
            48.676,
            {'qu': (14768, 45), 'l': (14458, 45), 'c': (14369, 45)},
        ),
        (
            b,
            147.430,
            292.917,
            189.578,
            48.575,
            {'qu': (22892, 45), 'c': (22220, 45), 're': (23049, 40)},
        ),
        (b, 378.026, 523.513, 189.578, 48.575, {'qu': (30969, 44), 're': (31086, 39)}),
    ]
    result = []
    for no, (draws, top, bot, left, step, shapes) in enumerate(panels, 20):
        x0, m = ticks(draws, top, bot, left, step)
        marks = defaultdict(list)
        paths = []
        for d in draws:
            r = d['rect']
            x, y = centre(r)
            if not (top <= y <= bot and colored(d) and d['type'] == 's'):
                continue
            if 3 < r.width < 4.6 and 3 < r.height < 6.1:
                if x > 342 and y < top + 51:  # legend
                    continue
                marks[d['items'][0][0]].append((x, y))
            if r.width > 110 and len(d['items']) >= 38:
                assert all(z[0] == 'l' for z in d["items"])
                paths.append(np.array([v[1] for v in d['items']] + [d['items'][-1][2]]))
        assert len(paths) == len(shapes)
        for key, (re, n) in shapes.items():
            x, y = np.array(sorted(marks[key])).T
            assert len(x) == n, (no, key, len(x), n)
            same = [
                p
                for p in paths
                if len(p) == n and max(abs(p[:, 0] - x)) < (0.18 if key == "c" else 0.015)
            ]
            assert len(same) == 1, (no, key)
            # In Fig. 4.22, Re 23049 the last two path vertices at y+>4600
            # run backwards. Pair in increasing x as for the raw symbols.
            if np.any(np.diff(same[0][:, 0]) <= 0):
                assert re == 23049 and (same[0][-2:, 0] > x0 + 3.6 * m).all()
                same[0] = same[0][np.argsort(same[0][:, 0])]
            y1 = same[0][:, 1]
            r49, p49 = min(summary[key], key=lambda a: abs(a[0] - re))
            assert abs(r49 / re - 1) < 0.009
            result.append(
                {
                    "re": re,
                    "fig": no,
                    "sym": key,
                    "panel_height_pt": bot - top,
                    "raw_axis": (x0, m, top, bot),
                    "corr_axis": (x0, m, top, bot),
                    "fig49re": r49,
                    "fig49p": p49,
                    "y": 10 ** ((x - x0) / m),
                    "v": 2 + 9 * (bot - y) / (bot - top),
                    "yc": 10 ** ((same[0][:, 0] - x0) / m),
                    "vc": 2 + 9 * (bot - y1) / (bot - top),
                    "dx": max(abs(same[0][:, 0] - x)),
                }
            )
    return result


def bitmap(page, width):
    (ref,) = [i[0] for i in page.get_images() if i[2] == width]
    pm = pdf.Pixmap(page.parent, ref)
    if pm.colorspace.n != 3:
        pm = pdf.Pixmap(pdf.csRGB, pm)
    assert pm.n == 3
    return np.frombuffer(pm.samples, dtype=np.uint8).reshape(pm.height, pm.width, 3)


def curve_maxima(draws, x0, xstep, y0, ystep, minitems, keep=None):
    """Maximum of a displayed profile trace, never a new measurement series."""
    result = []
    for d in draws:
        if not colored(d) or d["type"] != 's' or len(d['items']) < minitems or d["rect"].y0 > y0:
            continue
        assert all(z[0] == 'l' for z in d["items"])
        xx, yy = np.array([t[1] for t in d['items']] + [d['items'][-1][-1]]).T
        x = 10 ** ((xx - x0) / xstep)
        y = (y0 - yy) / ystep
        if keep is not None:
            keep.append((x, y))
        subset = (5 <= x) & (x <= 40)
        x, y = x[subset], y[subset]
        assert len(x) >= 3 and np.all(np.diff(x) > 0)
        j = y.argmax()
        assert 0 < j < len(x) - 1
        result.append({"y": x[j], "P": y[j], "v15": np.interp(np.log(15), np.log(x), y)})
    return result


def bellani(path, hot):
    """Bellani et al. 2026, Figs. 6, 7, 8. Check re-use of the 38k HW data."""
    from scipy.ndimage import binary_closing, distance_transform_edt, maximum_filter

    with pdf.open(path) as doc:
        d6 = doc[8].get_drawings()
        b7 = bitmap(doc[9], 1084).astype(float)
        d8 = doc[11].get_drawings()
        b8 = bitmap(doc[11], 900).astype(float)
    fig6, fig8 = [], []
    c6 = curve_maxima(d6, 207.61, 50.558, 290.63, 14.183, 50, fig6)
    c8 = curve_maxima(d8, 99.2, 62.464, 247.52, 11.3637, 200, fig8)
    assert len(c6) == 8 and len(c8) == 3
    for row, label in zip(c6, [5700, 5700, 10100, 10100, 18900, 18900, 36400, 44700]):
        row['legend'] = label
    for row, label in zip(c8, ['48x6', '32x6', '32x3']):
        row['window'] = label
    z = np.linspace(np.log(11), np.log(40), 100)

    def sample(pair):
        x, y = pair
        # The far tail of two displayed polylines doubles back above x=1200.
        keep = (x >= 5) & (x <= 100)
        x, y = x[keep], y[keep]
        assert min(x) <= 11 and max(x) >= 40 and np.min(np.diff(x)) > 0
        return np.interp(z, np.log(x), y)

    for row, grid in zip(c8, fig8):
        diff = sample(fig6[-1]) - sample(grid)
        row.update(rms_diff_F6=np.sqrt(np.mean(diff**2)), max_diff_F6=max(abs(diff)))
    # Fig. 7 ticks. BOTH axes are logarithmic. Test all 7 internal y ticks.
    yp = np.array([812, 700, 594, 495, 400, 311, 226, 145, 68])
    yt = np.arange(7.5, 11.51, 0.5)
    assert np.max(abs(yp - (812 - 744 * np.log(yt / 7.5) / np.log(11.5 / 7.5)))) < 0.6
    assert np.max(abs(yp - (812 - 744 * (yt - 7.5) / 4))) > 30
    assert np.all(b7[yp, 190, 0] < 240) and np.all(b7[775, [141, 561, 980], 0] < 240)
    # Filled red disks have inradius ~14 px. Skip the X symbols, black
    # circles and prediction lines (radius < 11), even at their intersections.
    disks = []
    for threshold in (100, 200):
        red = b7[:, :, 0] - b7[:, :, 1] > threshold
        edt = distance_transform_edt(binary_closing(red, iterations=2))
        Y, X = np.where((edt == maximum_filter(edt, size=5)) & (edt >= 11))
        order = np.argsort(X)
        clusters = np.split(order, 1 + np.where(np.diff(X[order]) > 10)[0])
        assert len(clusters) == 5
        for ids in clusters:
            for j in ids:
                disks.append(
                    {
                        "cut": threshold,
                        "x": X[j],
                        "z": Y[j],
                        "radius": edt[Y[j], X[j]],
                        "re": 10 ** (3 + 2 * (X[j] - 141) / (980 - 141)),
                        "P": 7.5 * (11.5 / 7.5) ** ((812 - Y[j]) / 744),
                    }
                )
        # No such disk in the vicinity of the nominal 27,700 entry.
        assert np.max(edt[:, 725:765]) < 11
    # Right panel, Fig. 8. Project the 2017 probe-3 locations to the plot.
    # Test four diamond tips; use only the near-wall region to limit overlap.
    # This comparison does not infer centres from a fit or imply identity.
    blue = b8[:, :, 2] - b8[:, :, 0] > 70
    grey = (b8.max(axis=2) - b8.min(axis=2) < 8) & (b8[:, :, 0] < 188)

    def hit(mask, col):
        dist = distance_transform_edt(~mask)
        x = hot['yc' if col == 'vc' else 'y']
        xx = np.rint(60.3 + 178.95 * np.log10(x)).astype(int)
        yy = np.rint(711 - (hot[col] - 2) * 72.1).astype(int)
        idx = (x >= 5) & (x <= 40)
        return np.array(
            [dist[yy[idx] + dz, xx[idx] + dx] for dz, dx in ((-9, 0), (9, 0), (0, 7), (0, -7))]
        )

    check = {}
    for label, d in [
        ('raw_grey', hit(grey, 'v')),
        ('corrected_blue', hit(blue, 'vc')),
        ('raw_blue', hit(blue, 'v')),
        ('corrected_grey', hit(grey, 'vc')),
    ]:
        check[label] = {
            "n": d.shape[1],
            "hits": int(np.sum(np.sum(d <= 2, axis=0) >= 3)),
            "median": np.median(d),
            "max": np.max(d),
        }
    # A separate X template detects re-used wire measurements. Keep
    # distance-transform disks out of this comparison, even if nearby.
    from scipy.signal import fftconvolve

    u, v = np.mgrid[-12:13, -12:13]
    shape = (abs(abs(u) - abs(v)) <= 2) & (abs(u) + abs(v) <= 18)
    kernel = shape / shape.sum() - 0.5 * (~shape) / (~shape).sum()
    gray = (np.ptp(b7, axis=2) < 5) & (b7[:, :, 0] < 145) & (b7[:, :, 0] > 55)
    crosses = []
    for series, mask in [('red', b7[:, :, 0] - b7[:, :, 1] > 120), ('gray', gray)]:
        score = np.round(fftconvolve(mask, kernel, mode='same'), 8)
        hits = np.argwhere((maximum_filter(score, 17) == score) & (score > 0.67))
        for z, x in hits:
            if 150 < x < 960 and 90 < z < 780:
                crosses.append(
                    {
                        "series": series,
                        "x": x,
                        "z": z,
                        "score": score[z, x],
                        "re": 10 ** (3 + 2 * (x - 141) / 839),
                        "P": 7.5 * (11.5 / 7.5) ** ((812 - z) / 744),
                    }
                )
    return c6, disks, c8, check, crosses


def ono(path, profiles):
    """Ono et al. 2022. The coordinates below index raster pixels (x, row),
    zero-based in images extracted without rescaling. Local matching and
    two manual cap tips in ldv_marks. No curve or axes are exported.
    """
    with pdf.open(path) as doc:
        f4 = bitmap(doc[8], 1753)
        f7 = bitmap(doc[10], 1002)
        f8 = bitmap(doc[10], 1753)
        f9 = bitmap(doc[11], 927)
    assert [len(a) for a in (f4, f7, f8, f9)] == [1908, 692, 770, 717]

    def area(a, x, y, d=2):
        x, y = round(x), round(y)
        return a[y - d : y + d + 1, x - d : x + d + 1].astype(int)

    # Fig. 7: check archive against actual marker colour. Overlap hides
    # some symbols; the wrong-colour control cycles through the legend.
    colors = f7[[65, 92, 120, 148, 175, 203, 231, 258, 286], 700].astype(int)
    tests = []
    for i, p in enumerate(profiles):
        x, y = p["y"], p["v"]
        t = (5 <= x) & (x <= 1500)
        cx = 71.5 + 180.7 * np.log10(x[t])
        cy = 614.2 - 51.12 * y[t]

        def hits(c, cx=cx, cy=cy):
            return sum(
                np.any(np.max(abs(area(f7, u, v, 3) - c), axis=-1) < 20) for u, v in zip(cx, cy)
            )

        tests.append(
            {
                "re": p["re"],
                "points": len(cx),
                "hits": hits(colors[i]),
                "control": hits(colors[(i + 1) % 9]),
            }
        )

    rows, high = ldv_marks.results(f8, f9, profiles)
    return rows, high, ldv_marks.fig4(f4), tests


def cosma(path):
    """Richter et al. 2021, Fig. 5 (PDF p. 4), hollow markers only.
    Never use the solid DNS curves as experimental profiles."""
    from scipy.ndimage import map_coordinates, maximum_filter

    with pdf.open(path) as doc:
        (ref,) = [p[0] for p in doc[3].get_images() if p[2:4] == (1479, 849)]
        pm = pdf.Pixmap(doc, ref)
        f = (
            1
            - np.frombuffer(pm.samples, dtype=np.uint8).reshape(pm.height, pm.width, pm.n).mean(-1)
            / 255
        )

    def ring(x, z, rad=4.86, m=24):
        a = 2 * np.pi * np.arange(m) / m
        xy = np.broadcast_arrays(z[..., None] + rad * np.sin(a), x[..., None] + rad * np.cos(a))
        return map_coordinates(f, xy, order=1).mean(-1)

    result = []
    axes = [(80, 29, 222), (809, 29, 222), (80, 310, 502), (809, 310, 502), (80, 590, 783)]
    for (left, top, bot), count in zip(axes, [4, 2, 14, 5, 1]):
        # x = 10^(-1) .. 10^4 over ~641.5 pixels. Search to y+~53,
        # not including legends. Compare two screening thresholds.
        zz, xx = np.mgrid[top + 8 : bot - 5, left + 128 : left + 350]
        score = ring(xx, zz)
        loc = maximum_filter(score, size=7) == score
        assert np.sum(loc & (score > 0.45)) == np.sum(loc & (score > 0.53)) == count
        centers = []
        dz, dx = np.mgrid[-2:2.01:0.125, -2:2.01:0.125]
        for i, j in zip(*np.where(loc & (score > 0.45))):
            z, x = zz[i, j] + dz, xx[i, j] + dx
            a = ring(x, z, m=48)
            k = np.unravel_index(np.argmax(a), a.shape)
            assert a[k] > 0.6
            centers.append((0.1 * 10 ** ((x[k] - left) / 128.3), 10 * (bot - z[k]) / (bot - top)))
        x, v = np.array(sorted(centers)).T
        result.append((x, v))
    # Window near the solid DNS maximum, no hollow marker there.
    z, x = np.mgrid[331:336, 355:360]
    assert np.max(ring(x, z)) < 0.4
    return result


def bellani10(path):
    """Additional comparison in Fig. 10(a), not a point in Fig. 7.
    Caption rounds to 27,000. Both legend entries say 27,682."""
    with pdf.open(path) as doc:
        d = doc[12].get_drawings()
    a = [t for t in d if t['rect'].x1 < 222 and t['rect'].x0 < 95 and len(t['items']) >= 60]
    assert len(a) == 2 and a[0]['color'] == (0, 0, 1) and a[1]['color'] == (1, 0, 0)
    result = curve_maxima(a, 106.0717, 34.4822, 489.0344, 8.09449, 60)
    for item, label in zip(result, ['2D-STB', 'PIV']):
        item.update(legend=27682, method=label)
    return result


def ono3_10(path, high, avg, sp, piv):
    """Ono et al. 2022. Same LDV run, two volume definitions (Fig. 3).
    Check the identity and variation of the series in their Fig. 10.
    All pixel readings are on the embedded images, not rendered pages.
    """
    from scipy.ndimage import find_objects, label

    with pdf.open(path) as d:
        a = bitmap(d[7], 1753)
        b = bitmap(d[11], 1353)
    assert a.shape == (1669, 1753, 3) and b.shape == (680, 1353, 3)
    out = ldv_marks.fig3(a, high)
    # Fig. 10. 10² .. 10⁵ and 6.5 .. 11. Check axes and caps at
    # independent coordinates, only the black series with vertical bars.
    black = b.max(-1) < 115
    x0, dx = 78.6, 212.2
    z0, dz = 14.5, 129.0
    assert np.all(black[[14, 143, 272, 401, 530], 86])
    assert np.all(black[20, [79, 291, 503, 715]])
    caps = ldv_marks.cap_readings(b, 10, [v['re_F7'] for v in avg])
    check = []
    for (x, h, k, note), ref in zip(caps, avg):
        xx = round(x)
        for zz in (h, k):
            assert np.max(black[round(zz) - 1 : round(zz) + 2, xx - 5 : xx + 6].sum(1)) >= 10
        rr = 10 ** (2 + (x - x0) / dx)
        v = 11 - ((h + k) / 2 - z0) / dz
        half = (k - h) / (2 * dz)
        check.append(
            {
                "re": rr,
                "P": v,
                "bar": half,
                "dP9": v - ref['Pavg'],
                "dbar9": half - ref['bar'],
                "cap_pixel": [x, h, k],
                "method": note,
            }
        )
    # Symbols of secondary citations, never extra runs. Omit obscured or
    # missing points. Connected components should survive a colour change.
    repeat = []
    for name, rgb, source, count in [
        ('Superpipe', [255, 128, 0], sp, 4),
        ('Willert', [0, 128, 0], piv, 5),
    ]:
        for cut in (30, 60):
            mask = np.max(abs(b[:, :710].astype(int) - rgb), axis=-1) < cut
            lab, _ = label(mask)
            hits = []
            for j, s in enumerate(find_objects(lab), 1):
                area = np.sum(lab[s] == j)
                if area < 80:
                    continue
                assert area < 200
                z, x = [(q.start + q.stop - 1) / 2 for q in s]
                r = 10 ** (2 + (x - x0) / dx)
                P = 11 - (z - z0) / dz
                (ref,) = [p for p in source if abs(p['re'] / r - 1) < 0.04]
                row = {
                    "series": name,
                    "cut": cut,
                    "re": r,
                    "source_re": ref['re'],
                    "P": P,
                    "delta": P - ref['P'],
                }
                if name == 'Superpipe':
                    row['delta_qP'] = P - ref['qP']
                else:
                    row['delta_F5'] = P - ref['curveP']
                hits.append(row)
            assert len({p['source_re'] for p in hits}) == len(hits) == count
            repeat.extend(sorted(hits, key=lambda p: p['re']))
    return out, check, repeat


def ono23(path, profiles, avg):
    """Ono et al. 2023 manuscript. Fig. 3(a) has black error bars;
    the archive is a profile, cf. Fig. 2(a). Test their different roles."""
    with pdf.open(path) as doc:
        im = bitmap(doc[5], 2564)
        assert im.shape == (3098, 2564, 3)
        a = im[:713, :1370]
        b = bitmap(doc[7], 2272)
    # Top and left ticks of Fig. 2(a). All points at 5<=x<=1500.
    assert np.all(a[51, [215, 468, 722, 974, 1227]].max(-1) < 140)
    assert np.all(a[[101, 162, 223, 284, 345, 406, 468, 529, 590, 651], 221].max(-1) < 140)
    colors = [
        (0, 128, 255),
        (255, 128, 0),
        (0, 0, 0),
        (0, 128, 0),
        (128, 64, 0),
        (0, 128, 255),
        (255, 128, 0),
        (0, 0, 0),
        (0, 128, 0),
    ]
    dy, dx = np.mgrid[-11:12, -11:12]
    m = dx**2 + dy**2 < 11.5**2

    def count(rgb, x, z):
        patch = a[z[:, None] + dy[m], x[:, None] + dx[m], :].astype(int)
        return np.sum((np.max(abs(patch - rgb), axis=2) < 35).sum(1) >= 10)

    reg = []
    for year in [2022, 2023]:
        for i, p in enumerate(profiles[year]):
            t = (p['y'] >= 5) & (p['y'] <= 1500)
            x = np.rint(215 + 253.1 * np.log10(p['y'][t])).astype(int)
            z = np.rint(712 - 61.1 * p['v'][t]).astype(int)
            assert min(z) > 47 and max(z) < 666
            reg.append(
                {
                    "version": year,
                    "re": p['re'],
                    "points": len(x),
                    "hits": count(colors[i], x, z),
                    "wrong_color": count(colors[(i + 1) % 9], x, z),
                    "up35": count(colors[i], x, z - 35),
                    "down35": count(colors[i], x, z + 35),
                }
            )
    check = []
    caps = ldv_marks.cap_readings(b, 23, [v['re_F7'] for v in avg])
    for (x, high, low, note), q in zip(caps, avg):
        v = 11 - ((low + high) / 2 - 74) / 186
        bar = (low - high) / 372
        check.append(
            {
                "re": 1e3 * 10 ** ((x - 269.5) / 308.5),
                "P": v,
                "bar": bar,
                "cap_pixel": [x, high, low],
                "method": note,
                "dP9": v - q['Pavg'],
                "dbar9": bar - q['bar'],
            }
        )
    return reg, check, ldv_marks.ring_registration(im, profiles)


def willert_superpipe(path, archive):
    """Willert et al. Fig. 5 bottom: identify the NSTAP run at '68200'.
    Two distinct geometries are close to that nominal Reynolds number.
    Use only measured marker centres inside the plot, not clipped edges."""
    with pdf.open(path) as doc:
        d = doc[6].get_drawings()
    out = []
    for green, tag, ids in [(0.314, 5410, [3]), (1.0, 68200, [7, 8])]:
        marks = []
        for t in d:
            b = t['rect']
            if t['type'] != 'fs' or len(t['items']) != 8 or not 2.9 < b.width < 3:
                continue
            col = t['fill']
            if not col or col[0] != 0 or col[2] != 0 or abs(col[1] - green) > 0.001:
                continue
            x, z = centre(b)
            # Legend centres lie below the zero ordinate.
            if 140.53 < x < 390.036 and 271.977 < z < 414.554:
                marks.append((10 ** ((x - 155.8454) / 50.88815), (414.55371 - z) / 11.88145))
        x, v = np.array(sorted(marks)).T
        for k in ids:
            p = archive[k - 1]
            t = p['y'] <= 40000
            y, w = p['y'][t], p['v'][t]
            assert len(y) == len(x)
            a, b = abs(np.log(x / y)), abs(v - w)
            ok = (a < 1e-4) & (b < 1e-4)
            out.append(
                {
                    "legend": tag,
                    "case": k,
                    "zip_re": p['re'],
                    "n": len(y),
                    "both": sum(ok),
                    "max_log_position": max(a),
                    "max_variance": max(b),
                }
            )
    return out


def axis_budget():
    """Move a centre by 0.1 PDF point with the axes held fixed.
    A reading sensitivity, not a probability distribution."""
    panels = [
        ('Fiorini 4.7', 48.091, (555.093 - 411.056) / 9.0),
        ('Fiorini 4.8', 48.375, (571.446 - 426.560) / 9.0),
        ('Fiorini 4.20', 48.375, (341.073 - 196.186) / 9.0),
        ('Fiorini 4.21', 48.676, (583.293 - 437.504) / 9.0),
        ('Fiorini 4.22', 48.575, (292.917 - 147.430) / 9.0),
        ('Fiorini 4.23', 48.575, (523.513 - 378.026) / 9.0),
        ('Willert 7 main', (358.455 - 178.058) / 2, (392.763 - 254.397) / 4),
        ('Willert 7 inset', (353.099 - 278.113) / 3, (379.373 - 325.812) / 2.5),
        ('Bellani 6', 50.558, 14.183),
        ('Bellani 8', 62.464, 11.3637),
        ('Bellani 10', 34.4822, 8.09449),
    ]
    return [
        {"panel": k, "dx_pct": 100 * (10 ** (0.1 / x) - 1), "d_vertical": 0.1 / y}
        for k, x, y in panels
    ]


def ono_cic(src, willert_rows):
    # Ono Fig. 4f blue line vs the coloured traces on Willert Fig. 5.
    # Restrict columns by plot range, avoid the legend and axes.
    with pdf.open(src / 'ono.pdf') as f:
        img = bitmap(f[8], 1753)[1410:1680, 1268:1583].astype(int)
    with pdf.open(src / 'cic.pdf') as f:
        traces = [
            a
            for a in f[6].get_drawings()
            if a['type'] == 's' and len(a['items']) > 40 and 290 < a['rect'].y0 < 310
        ]
    assert len(traces) == 6
    xpx = np.arange(1268, 1583)
    x = (xpx - 1023) / 349.5
    assert 5 < 10 ** min(x) < 10 ** max(x) < 40
    data = []
    for threshold in (70, 120, 170):
        hits = img[:, :, 2] - img[:, :, 0] > threshold
        mid = np.array(
            [1410 + np.median(np.flatnonzero(col)) if col.any() else np.nan for col in hits.T]
        )
        valid = np.isfinite(mid)
        for name, tr in zip(['DNS'] + [str(row['re']) for row in willert_rows], traces):
            xx, zz = np.asarray([a[1] for a in tr['items']] + [tr['items'][-1][2]]).T
            assert min(np.diff(xx)) >= 0
            grid = (xx - 155.8454) / 50.88815
            assert min(grid) <= min(x) and max(grid) >= max(x)
            v = np.interp(x, grid, (414.55371 - zz) / 11.88145)
            err = abs(mid - 1299.5 - 507.7 * (1 - v / 14))
            data.append(
                {
                    "cut": threshold,
                    "source": name,
                    "n": sum(valid),
                    "columns": len(x),
                    "hits": sum(err <= 2),
                    "median_px": np.median(err[valid]),
                }
            )
    return data
