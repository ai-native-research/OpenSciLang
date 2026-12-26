"""Re-read selected Ono et al. symbols on a reader's local copies.
Native raster indices, (0,0) top left. No digitised paths or templates bundled.
Routines and calibration limits are specific to the hashes in sources.json.
CC BY 4.0, dainuofei. Source rights are listed separately in README.md.
"""

import numpy as np
from scipy.ndimage import distance_transform_edt, find_objects, label, maximum_filter
from scipy.signal import fftconvolve


def components(mask, rect, n):
    l, t, r, b = rect
    z = mask[t:b, l:r]
    a, _ = label(z, np.ones((3, 3)))
    boxes = []
    for i, (v, u) in enumerate(find_objects(a), 1):
        if (a[v, u] == i).sum() > 50:
            boxes.append((l + u.start, t + v.start, l + u.stop - 1, t + v.stop - 1))
    assert len(boxes) == n
    return sorted(boxes)


def cap_readings(image, fig, reynolds):
    """Anchor a narrow column search to approximate Reynolds numbers.
    Identify upper and lower caps by width. Check the midpoint for ink.
    In Fig. 9 two cap tips require manual identification due to occlusion."""
    scale, x0, r0, top, bottom, width, thick = {
        9: (309, 275, 1000, 125, 437, 15, 2),
        10: (212.2, 78.6, 100, 40, 490, 12, 2),
        23: (308.5, 269.5, 1000, 110, 750, 20, 3),
    }[fig]
    black = image.max(-1) < 115
    data = []
    for j, r in enumerate(reynolds):
        x0_guess = round(x0 + scale * np.log10(r / r0))
        last = 473 if fig == 9 and j == 0 else bottom  # avoid legend frame
        counts = black[top:last, x0_guess - 11 : x0_guess + 12].sum(0)
        candidates = np.flatnonzero(counts >= max(counts) * 0.90) + x0_guess - 11
        x = (min(candidates) + max(candidates)) / 2
        centre = int(x + 0.5)
        width_by_row = black[top:last, centre - width // 2 : centre + (width + 1) // 2].sum(1)
        rows = np.flatnonzero(width_by_row >= width * 0.75) + top
        assert len(rows) >= 2
        a = np.mean(rows[rows < rows[0] + thick])
        b = np.mean(rows[rows > rows[-1] - thick])
        note = 'caps'
        if fig == 9 and j == 0:
            assert black[391, 267]
            a, note = 391.0, 'top tip by hand'
        if fig == 9 and j == 4:
            assert black[290:292, 510].all()
            b, note = 290.5, 'bottom tip by hand'
        mid = round((a + b) * 0.5)
        assert b > a and black[mid - 7 : mid + 8, centre - 7 : centre + 8].sum() > 20
        data.append((x, a, b, note))
    return data


def symbols(image, rect, legend):
    """Correlate 25-pixel-square legend patches, one per symbol.
    Score = mean darkness on the template minus 0.4 times the mean
    in its three-pixel neighbourhood excluding the template itself."""
    dark = (1 - image.max(-1).astype(float) / 255) ** 1.5
    l, t, r, b = rect
    result = []
    for k, (x, z) in enumerate(legend):
        patch = dark[z - 12 : z + 13, x - 12 : x + 13]
        row, col = np.where(patch > 0.5)
        dx = (min(col) + max(col)) / 2 - 12
        # Use a triangle's centroid rather than the centre of its box.
        dz = (min(row) + max(row)) / 2 - 12 + (2 if k == 0 else 0)
        m = (patch > 0.30).astype(float)
        bg = maximum_filter(m, size=7) - m
        pattern = m / m.sum() - 0.4 * bg / bg.sum()
        score = fftconvolve(dark[t:b, l:r], pattern[::-1, ::-1], mode='same')
        # Round only for reproducible plateau selection across FFT libraries.
        score = np.round(score, 8)
        cand = np.argwhere((maximum_filter(score, 13) == score) & (score > 0.4))
        found = [
            (score[v, u], u + l + dx, v + t + dz)
            for v, u in cand
            if 10 < u < r - l - 10 and 10 < v < b - t - 10
        ]
        chosen = []
        for point in sorted(found, reverse=True):
            if all(max(abs(point[1] - q[1]), abs(point[2] - q[2])) > 3 for q in chosen):
                chosen.append(point)
        result.append(chosen)
    return result


def top_marks(image, rect, legend, solid):
    """Highest recognisable symbol of each shape within the stated ROI.
    Hiding part of a neighbouring symbol can bias the result."""
    hits = symbols(image, rect, legend)
    result = []
    for j, group in enumerate(hits):
        filtered = []
        for s, x, z in group:
            if s < (0.71 if solid else 0.51):
                continue
            if any(
                t > s and max(abs(u - x), abs(v - z)) <= 6
                for i, g in enumerate(hits)
                if i != j
                for t, u, v in g
            ):
                continue
            filtered.append((z, x, s))
        z, x, s = min(filtered)
        alt = [(x1, z1) for z1, x1, _ in filtered if z1 <= z + 6]
        result.append({'x': x, 'z': z, 'score': s, 'near': sorted(alt)})
    return result


def fig4(a):
    # Panel origins and legend anchors. L+ from the printed legends,
    # indexed by triangle (1), square (2), diamond (3). Not LDV time series.
    out = []
    for i, (r, left, top, raw_key, corr_key, L) in enumerate(
        [
            (2084, 128.5, 23.5, (487, 391), (1382, 398), (3.02, 3.21, 4.92)),
            (6075, 124.5, 662.5, (483, 1031), (1377, 1033), (6.64, 8.54, 13.3)),
            (11040, 124.5, 1292.3, (483, 1660), (1377, 1663), (10, 14.6, 18.8)),
        ]
    ):

        def read(x, z, key, solid):
            assert (a[int(z) + 14 : int(z) + 490, round(x), 0] < 170).sum() > 440
            u, v = key
            return top_marks(
                a,
                (round(x) + 230, round(z) + 15, round(x) + 575, round(z) + 268),
                [(u, v + 31 * j) for j in range(3)],
                solid,
            )

        raw = read(left, top, raw_key, True)
        corr = read(1023, top + 7.3, corr_key, False)
        for k, (ell, p, q) in enumerate(zip(L, raw, corr), 1):
            out.append(
                {
                    're_group': r,
                    'case': k,
                    'L': ell,
                    'figure': '4' + ('ab', 'cd', 'ef')[i],
                    'raw_mark': p,
                    'corr_mark': q,
                    'raw_axis': (left, 349.5, top, 507.7),
                    'corr_axis': (1023, 349.5, top + 7.3, 507.7),
                    'yraw': 10 ** ((p['x'] - left) / 349.5),
                    'Praw': 14 - (p['z'] - top) * 14 / 507.7,
                    'ycorr': 10 ** ((q['x'] - 1023) / 349.5),
                    'Pcorr': 14 - (q['z'] - top - 7.3) * 14 / 507.7,
                }
            )
    return out


def fig3(a, high):
    raw = top_marks(a, (1104, 94, 1285, 354), [(1265, y) for y in (569, 608, 646)], True)
    result = []
    for name, left, right, bot, x, y, L in [
        ('exp(-2)', 450.5, 750, 1222, 290, 1405, (10.3, 13.8, 19.4)),
        ('exp(-1.4)', 1356, 1660, 1217, 1204, 1414, (8.55, 13, 15.9)),
    ]:
        # Only the enlarged panel for x from 10 to 100. Curves do not count.
        corr = top_marks(
            a,
            (int(left) + 5, 943, int(left) + 170, 1100),
            [(x, y + 35 * j) for j in range(3)],
            False,
        )
        for j, (p, q, ell) in enumerate(zip(raw, corr, L)):
            P = 14 * (715 - p['z']) / 651
            result.append(
                {
                    're_group': 8610,
                    'case': j + 1,
                    'boundary': name,
                    'L': ell,
                    'raw_mark': p,
                    'corr_mark': q,
                    'raw_axis': (1003.8, 164.45, 64, 651),
                    'corr_axis': (left, right - left, 928, bot - 928),
                    'yraw': 10 ** ((p['x'] - 1003.8) / 164.45),
                    'Praw': P,
                    'ycorr': 10 ** (1 + (q['x'] - left) / (right - left)),
                    'Pcorr': 6 + 5 * (bot - q['z']) / (bot - 928),
                    'dP8': P - high[j]['Praw'],
                }
            )
    return result


def grey_marks(a):
    """Find the two half-filled marks in 8b. Match these locally extracted
    templates against the adjacent marks in 8a, where the contours touch."""
    gray = (a[:, :, 0] >= 134) & (a[:, :, 0] < 185)
    templates = components(gray, (1450, 525, 1630, 656), 2)
    x0, z0, x1, z1 = components(gray, (580, 400, 695, 550), 1)[0]
    result = []
    for x, z, u, v in templates:
        sample = gray[z : v + 1, x : u + 1].astype(float)
        area = gray[z0 - 5 : z1 + 6, x0 - 5 : x1 + 6]
        score = fftconvolve(area.astype(float), sample[::-1, ::-1], mode='valid') / sample.sum()
        i, j = np.unravel_index(np.argmax(score), score.shape)
        assert score[i, j] > 0.7
        result.append(
            ((x0 - 5 + j + (u - x) / 2, z0 - 5 + i + (v - z) / 2), ((x + u) / 2, (z + v) / 2))
        )
    return result


def fig8(a, re):
    """8a: filled symbols for four high groups only. 8b: sort by L+
    within shape, as a provisional assignment only. Observe the exclusion
    boundary directly rather than deducing it from an assumed fit."""
    raw = symbols(a, (480, 110, 680, 441), [(175, y) for y in (124, 154, 183)])
    filled = [sorted([(x, z) for s, x, z in group if s > 0.90]) for group in raw]
    assert all(len(g) == 4 for g in filled)
    controls = symbols(a, (1060, 158, 1527, 530), [(175, y) for y in (209, 238, 267)])
    ordered = [sorted([(x, z) for s, x, z in g if s > 0.51]) for g in controls]
    grey = grey_marks(a)
    for group, (_, point) in zip(ordered[1:], grey):
        group.append(point)
    assert all(len(g) == 9 for g in ordered)
    xright = np.mean([g[-1][0] for g in filled])
    xx = round(xright)
    circle = distance_transform_edt(a[360:467, xx - 20 : xx + 21].max(-1) < 100)
    i, j = np.unravel_index(np.argmax(circle), circle.shape)
    assert circle[i, j] > 6
    corrected = [(xx - 20 + j, 360 + i)] + [p[0] for p in grey]
    high = []
    for i, r in enumerate(re[-4:]):
        for k, group in enumerate(filled):
            x, z = group[i]
            row = {
                're_group': r,
                'case': k + 1,
                'pixel': [x, z],
                're_symbol': 1e3 * 10 ** ((x - 257) / 279),
                'Praw': 6 + (665.5 - z) / 59.5,
            }
            if i == 3:
                p, q = corrected[k]
                row.update(
                    corr_pixel=[p, q],
                    Pcorr=6 + (665.5 - q) / 59.5,
                    L=10 ** ((ordered[k][-1][0] - 1024.5) / 348.6),
                )
            high.append(row)
    return high, ordered


def results(a, b, profiles):
    re = [p['re'] for p in profiles]
    re[-2] = 14450  # 2022 Fig. 7 legend differs from the archive header
    high, controls = fig8(a, re)
    caps = cap_readings(b, 9, re)
    blue = b[:, :, 2].astype(int) - b[:, :, 0] > 150
    wada = components(blue, (180, 120, 745, 425), 9)
    known = [None, 3.02, None, 5.04, 6.64, 8.55, 10.0, None, None]
    rows = []
    for j, (r, (x, u, v, note), (x0, z0, x1, z1), length) in enumerate(zip(re, caps, wada, known)):
        points = [g[j] for g in controls]
        sizes = np.array([10 ** ((p - 1024.5) / 348.6) for p, q in points])
        rr = 1e3 * 10 ** ((x - 275) / 309)
        dev = np.array([(369 - q) / 2980 for p, q in points])
        heights = 46 * (0.25 - 0.44 * rr ** (-0.25)) * (1 + dev)
        avg = 6 + (601 - (u + v) / 2) * 6 / 584.5
        rows.append(
            {
                're_F7': r,
                're_F9': rr,
                'Pavg': avg,
                'bar': (v - u) * 3 / 584.5,
                'cap_pixel': [x, u, v],
                'method': note,
                'Wada1': 6 + (601 - (z0 + z1) / 2) * 6 / 584.5,
                'wada_pixel': [(x0 + x1) / 2, (z0 + z1) / 2],
                'L1rank': sizes[0],
                'L1label': length,
                'rank_only': int(length is None),
                'rank_pixel': points,
                'length_rank': sizes,
                'deviation': dev,
                'inferred_mean_delta': heights.mean() - avg,
            }
        )
    return rows, high


def ring_registration(image, profiles):
    """2023 Fig. 2a. Test the final green ring rather than colour alone.
    Use the same right-hand legend and tolerances for both archive versions."""
    plane = image[:745].astype(np.int16)
    legend = plane[253 - 11 : 253 + 12, 2108 - 11 : 2108 + 12]
    ink = np.argwhere(np.max(abs(legend - [0, 128, 0]), axis=2) <= 32) - 11
    assert len(ink) > 40 and np.linalg.norm(ink, axis=1).min() > 4
    shifts = np.array([(i, j) for i in range(-2, 3) for j in range(-2, 3)])
    result = []
    for year, series in profiles.items():
        p = series[-1]
        valid = (p['y'] >= 5) & (p['y'] <= 1500)
        x, v = p['y'][valid], p['v'][valid]
        c = np.rint(np.c_[712.5 - 672 * v / 11, 215.5 + 252.86 * np.log10(x)]).astype(int)

        def scores(move, c=c):
            at = c[:, None, None, :] + [move, 0] + shifts[:, None, :] + ink
            color = plane[at[:, :, :, 0], at[:, :, :, 1]]
            return (np.max(abs(color - [0, 128, 0]), axis=-1) <= 32).mean(2).max(1)

        s = scores(0)
        j = np.argmax(np.where(x <= 40, v, -np.inf))
        result.append(
            {
                'version': year,
                're': p['re'],
                'n': len(c),
                'hits': [sum(s > cut) for cut in (0.45, 0.65, 0.8)],
                'down35': sum(scores(35) > 0.65),
                'peak_score': s[j],
            }
        )
    return result
