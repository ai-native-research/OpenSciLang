"""NBS near-wall measurements: two plots and a reprint. CC BY 4.0, dainuofei."""

import numpy as np
import pymupdf as pdf
from compare import evaluate
from physics import Reference

# Hand locations of the four frame corners at 300 dpi. Order TL TR BL BR.
# Counts are grid spaces. Units per box are given separately.
FRAMES = {
    'pressure': (30, [[724, 370], [2629, 338], [744, 1861], [2648, 1829]], (9, 7), (2, 0.04)),
    'ratio': (34, [[605, 346], [2736, 335], [616, 1833], [2738, 1825]], (10, 7), (0.01, 0.4)),
    'inner': (53, [[495, 526], [2720, 502], [506, 2000], [2728, 1984]], (9, 6), (10, 0.5)),
    'reprint': (20, [[1385, 174], [2430, 174], [1390, 862], [2431, 860]], (9, 6), (10, 0.5)),
}
# Search windows on the scans (left, top, right, bottom), no per-point seeds.
# Omit the ambiguous pressure origin. For the inner plot keep a check symbol
# just beyond the main window. The short high-Re segment in Fig. 6 is only
# a registration check; exclude it once its two traces begin to overlap.
REGIONS = {
    'pressure': (820, 425, 2600, 1820),
    'ratio': (610, 394, 1540, 850),
    'inner': (602, 625, 1610, 1230),
    'reprint': (1425, 215, 1910, 510),
}


def line(mask, p0, p1, vertical):
    """Fit a printed grid line, including scan skew. Reject symbols and gaps."""
    i, j = (1, 0) if vertical else (0, 1)
    if vertical:
        mask = mask.T
    x = np.arange(round(p0[i]) + 10, round(p1[i]) - 10)
    mid = np.interp(x, [p0[i], p1[i]], [p0[j], p1[j]])
    y = np.rint(mid[:, None]).astype(int) + np.arange(-14, 15)
    ink = mask[y, x[:, None]]
    n = ink.sum(axis=1)
    valid = (n > 0) & (n <= 14)
    pt = (ink * y).sum(axis=1) / np.maximum(n, 1)
    for tol in (5, 2):
        a, b = np.polyfit(x[valid], pt[valid], 1)
        valid &= np.abs(pt - (a * x + b)) < tol
    assert valid.mean() > 0.45
    return np.polyfit(x[valid], pt[valid], 1)


def calibrate(mask, frame):
    """Grid-coordinate interpolation between the actual two local grid lines."""
    _, corners, (nx, ny), (dx, dy) = frame
    a, b, c, d = np.asarray(corners, dtype=float)
    v = np.array(
        [
            line(mask, p, q, True)
            for p, q in zip(np.linspace(a, b, nx + 1), np.linspace(c, d, nx + 1))
        ]
    )
    h = np.array(
        [
            line(mask, p, q, False)
            for p, q in zip(np.linspace(a, c, ny + 1), np.linspace(b, d, ny + 1))
        ]
    )

    def convert(x, y, outer=False):
        xs = v @ np.array([y, 1])
        ys = h @ np.array([x, 1])
        if outer:
            return np.array(
                [
                    (x - xs[0]) / (xs[-1] - xs[0]) * nx * dx,
                    (ys[-1] - y) / (ys[-1] - ys[0]) * ny * dy,
                ]
            )
        return np.array(
            [
                np.interp(x, xs, np.arange(nx + 1)) * dx,
                np.interp(y, ys, np.arange(ny, -1, -1)) * dy,
            ]
        )

    return convert


def detect(mask, key, radius, shape):
    """Search the region by normalized edge, interior and margin scores.
    The threshold for the 1953 near-wall open circles admits one crossed
    by two grid lines. A second scan serves as a check, not an extra sample."""
    from scipy.ndimage import maximum_filter
    from scipy.signal import fftconvolve

    left, top, right, bottom = REGIONS[key]
    x0, y0 = left - 20, top - 20
    ink = mask[y0 : bottom + 20, x0 : right + 20]
    r = radius + 6
    a, b = np.mgrid[-r : r + 1, -r : r + 1]
    d = np.maximum(abs(a), abs(b)) if shape == 'square' else np.hypot(a, b)
    inside = d < radius * 0.59
    edge = (d > radius * 0.87) & (d < radius * 1.09)
    ring = (d > radius + 3) & (d < radius + 5)
    kernel = (
        edge / edge.sum()
        + (0.6 if shape == 'dot' else -0.6) * inside / inside.sum()
        - 0.4 * ring / ring.sum()
    )
    score = np.round(fftconvolve(ink, kernel, mode='same'), 10)
    threshold = {
        'circle': {'pressure': 0.7, 'inner': 0.51, 'ratio': 0.67, 'reprint': 0.85}[key],
        'square': 0.91,
        'dot': 1.30,
    }[shape]
    hits = np.argwhere((maximum_filter(score, 11) == score) & (score > threshold))
    keep = []
    for i, j in hits:
        x, y = int(x0 + j), int(y0 + i)
        if not (left < x < right and top < y < bottom):
            continue
        if key == 'pressure' and x > 2130 and y > 1310:  # legend
            continue
        if key == 'ratio' and shape == 'dot' and x >= 735:
            continue
        if key == 'inner' and x > 1000 and y > 1050:  # w component
            continue
        if key == 'reprint' and x > 1520 and y > 425:
            continue
        fill = mask[y - 3 : y + 4, x - 3 : x + 4].mean()
        if fill > 0.95 if shape == 'dot' else fill < 0.70:
            keep.append((x, y))
    # A plateau belongs to one symbol. A tie between adjacent x values is
    # resolved in pixel order; y order for close pairs follows their shapes.
    chosen = []
    for x, y in sorted(keep, reverse=True):
        if all(max(abs(x - a), abs(y - b)) > 4 for a, b in chosen):
            chosen.append((x, y))
    return sorted(chosen, key=lambda p: (p[0], -p[1] if shape == 'circle' else p[1]))


def locate(mask, seed, radius, shape):
    # Independently rescore each detected local neighbourhood, also
    # testing two radii different from the one used in the FFT pass.
    x, y = seed
    r = int(np.ceil(radius + 6))
    u, w = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1))
    d = np.maximum(abs(u), abs(w)) if shape == 'square' else np.hypot(u, w)
    inside = d < radius * 0.59
    edge = (d > radius * 0.87) & (d < radius * 1.09)
    margin = (d > radius + 3) & (d < radius + 5)

    def loc(dx, dy):
        patch = mask[y + dy - r : y + dy + r + 1, x + dx - r : x + dx + r + 1]
        fill = patch[inside].mean()
        return (
            patch[edge].mean()
            + (0.6 if shape == 'dot' else -0.6) * fill
            - 0.4 * patch[margin].mean()
        )

    val, xx, yy = max((loc(i, j), i, j) for i in range(-5, 6) for j in range(-5, 6))
    return x + xx, y + yy, val


def read(src, key):
    frame = FRAMES[key]
    with pdf.open(src / ('laufer.pdf' if key == 'reprint' else 'laufer53.pdf')) as doc:
        p = doc[frame[0] - 1].get_pixmap(dpi=300, colorspace=pdf.csGRAY)
        mask = np.frombuffer(p.samples, np.uint8).reshape(p.height, p.width) < 128
    xy = calibrate(mask, frame)
    both = []
    for k in range(2):
        shape = 'circle' if k == 0 else ('square' if key == 'reprint' else 'dot')
        radius = {'pressure': 10, 'inner': 9, 'ratio': 9, 'reprint': 6}[key]
        rows = []
        group = detect(mask, key, radius, shape)
        assert len(group) == (8 if k == 0 or key == 'pressure' else (4 if key == 'ratio' else 6))
        for seed in group:
            a, b, q = locate(mask, seed, radius, shape)
            z = xy(a, b)
            delta = np.max(
                [abs(xy(a + dx, b + dy) - z) for dx in range(-3, 4) for dy in range(-3, 4)],
                axis=0,
            )
            assert q > 0.48 if k == 0 else q > (0.75 if key == 'reprint' else 1.3)
            fill = mask[b - 3 : b + 4, a - 3 : a + 4].mean()
            shifts = [
                max(abs(xx - a), abs(yy - b))
                for xx, yy, _ in (locate(mask, seed, rr, shape) for rr in (radius - 1, radius + 1))
            ]
            assert max(shifts) <= 3 and (fill > 0.95 if shape == 'dot' else fill < 0.70)
            rows.append([*z, *xy(a, b, True), q, *delta, fill, max(shifts), a, b])
        both.append(np.array(rows))
    return both


def pressure_corners(x, y, re_c):
    """Exact extrema for a fixed decimal centre and independent boxes.
    First bound the OLS slope coarsely. The partial derivatives have signs
    X_i and Y_i-2sX_i, where capital letters denote centred coordinates."""
    from fractions import Fraction as Q
    from itertools import combinations
    from math import isqrt

    n = len(x)
    x, y = [[Q(format(z, '.10f')) for z in arr] for arr in (x, y)]
    dx, dy = Q('.03'), Q('.0006')
    i_j = list(combinations(range(n), 2))
    X, Y = [[u[j] - u[i] for i, j in i_j] for u in (x, y)]
    assert min(X) > 2 * dx and min(Y) > 2 * dy
    s = [
        sum((a + 2 * e * dx) * (b + 2 * e * dy) for a, b in zip(X, Y))
        / sum((a - 2 * e * dx) ** 2 for a in X)
        for e in [-1, 1]
    ]
    sign = []
    for a, b in zip(x, y):
        A, B = a - sum(x) / n, b - sum(y) / n
        assert abs(A) > 2 * dx
        k = 1 if A > 0 else -1
        assert all(
            k * (v - 2 * t * u) < 0
            for t in s
            for u in (A - 2 * dx, A + 2 * dx)
            for v in (B - 2 * dy, B + 2 * dy)
        )
        sign.append(k)
    out = []
    for e in [-1, 1]:
        u = [a - e * k * dx for a, k in zip(x, sign)]
        v = [b + e * k * dy for b, k in zip(y, sign)]
        val = sum((u[j] - u[i]) * (v[j] - v[i]) for i, j in i_j) / sum(
            (u[j] - u[i]) ** 2 for i, j in i_j
        )
        scaled = val * re_c**2 * 10**8 / 32
        z = isqrt(scaled.numerator // scaled.denominator)
        out.append((z + (e == 1)) / 10000)
    return out


def pressure(p, re_c):
    """Slope of pressure relative to the centre dynamic pressure vs x/D.
    s=8*(u_tau/U_center)**2, Re_c is U_center*D/nu."""
    x, y, u, v, _, dx, dy = p[:, :7].T
    assert len(x) == 8 and max(dx) < 0.03 and max(dy) < 0.0006
    dx, dy = np.full_like(x, 0.03), np.full_like(y, 0.0006)
    slope, intercept = np.polyfit(x, y, 1)

    def friction(s):
        return re_c / 2 * np.sqrt(s / 8)

    omit = [friction(np.polyfit(np.delete(x, k), np.delete(y, k), 1)[0]) for k in range(len(x))]
    # All pairwise differences retain their signs in the coordinate boxes.
    i, j = np.triu_indices(len(x), 1)
    X = x[j] - x[i]
    Y = y[j] - y[i]
    ex = dx[i] + dx[j]
    ey = dy[i] + dy[j]
    assert np.all((X > ex) & (Y > ey))
    # Sum of products over pairs / sum of squared separations equals OLS.
    assert abs((X @ Y) / (X @ X) - slope) < 1e-13
    limits = [
        friction(((X + sign * ex) @ (Y + sign * ey)) / np.sum((X - sign * ex) ** 2))
        for sign in (-1, 1)
    ]
    return {
        'Re_c': re_c,
        'slope': slope,
        'intercept': intercept,
        're': friction(slope),
        're_omit': [min(omit), max(omit)],
        're_origin': friction(x @ y / (x @ x)),
        're_3px_box': limits,
        're_corners': pressure_corners(x, y, re_c),
        're_frame': friction(np.polyfit(u, v, 1)[0]),
        're_7taps': friction(np.polyfit(x[1:], y[1:], 1)[0]),
        're_24in': friction(np.polyfit(np.arange(7) * 24 / 9.72, y[1:], 1)[0]),
    }


def reconstruct(src):
    figs = {k: read(src, k) for k in FRAMES}
    runs = []
    for i, re_c in enumerate([50000, 500000]):
        m = pressure(figs['pressure'][i], re_c)
        a = figs['inner'][i]
        b = figs['reprint'][i]
        c = figs['ratio'][i]
        good = (a[:, 0] >= 5) & (a[:, 0] <= 40)
        x, u = a[good, :2].T
        v = u**2
        j = np.argmax(v)
        k = np.argmax(b[:, 1])
        assert k == j
        assert len(x) == [7, 6][i] and min(x) < x[j] < max(x)
        assert np.all(abs(a - b)[:, :2] < [0.13, 0.005])
        # Fig. 6 cannot cleanly split the high-Re pair at the top. Match
        # only the three isolated dots, excluding both possible peak values.
        ci, ai = ([0, 2, 3], [1, 4, 5]) if i else (range(8), range(8))
        rr = a[ai, 0] / c[ci, 0]
        e = m['re'] * np.array([0.01, 0.025]) / 4.86
        m.update(
            n=len(x),
            next_x=min(a[~good, 0], default=None),
            y=x[j],
            rms=u[j],
            P=v[j],
            second_P=np.sort(v)[-2],
            L=e,
            reprint_y=b[k, 0],
            reprint_P=b[k, 1] ** 2,
            reprint_delta=abs(a[:, :2] - b[:, :2]).max(axis=0),
            peak_frame=[a[j, 2], a[j, 3] ** 2],
            peak_3px=[a[j, 5], (u[j] + a[j, 6]) ** 2 - v[j]],
            ratio_y=c[c[:, 1].argmax(), 0] * m['re'],
            ratio_P=c[:, 1].max() ** 2,
            ratio_re=[min(rr), max(rr)],
            ratio_rms_error=max(abs(c[ci, 1] - a[ai, 1])),
        )
        m['max_peak_3px'] = np.max((u + a[good, 6]) ** 2)
        m['detection'] = {
            key: {
                'pixel_centres': arr[i][:, 9:11].astype(int),
                'score_min': np.min(arr[i][:, 4]),
                'fill_range': [arr[i][:, 7].min(), arr[i][:, 7].max()],
                'radius_test': arr[i][:, 8].max(),
                'coordinate_shift': arr[i][:, 5:7].max(axis=0),
            }
            for key, arr in figs.items()
        }
        if i:
            assert abs(x[2] - x[3]) < 0.02
            m.update(second_y=x[3], second_rms=u[3])
        runs.append((m, x))
    return runs


def forward(runs, pipes):
    from scipy.optimize import brentq

    def response(m, x, length, re=None):
        r = m['re'] if re is None else re
        unit = Reference(pipes, r)
        v, d = evaluate(unit, x, r * length / 4.86)
        peak = np.argmax(v - d)
        return np.array([x[peak], (v - d)[peak], (v - d)[np.argmin(abs(x - m['y']))]])

    for m, x in runs:
        for tag, l in [('point', 0.0), ('short', 0.01), ('long', 0.025)]:
            m[tag] = response(m, x, l)
            m[tag + '_re_endpoints'] = [response(m, x, l, r)[1] for r in m['re_3px_box']]
    a, b = [m for m, x in runs]
    assert all(
        m['point'][1] == m['point'][2]
        and m['short'][1] == m['short'][2]
        and m['long'][1] == m['long'][2]
        for m, x in runs
    )

    def change(l):
        return response(*runs[1], l)[1] - response(*runs[0], l)[1]

    diff = b['P'] - a['P']
    trial = {}
    for key, observed in [('max', diff), ('other', b['second_P'] - a['P']), ('zero', 0.0)]:
        # This is a conditional construction, not an estimator of the wire.
        l = brentq(
            lambda length, observed=observed: change(length) - observed, 0.01, 0.025, xtol=1e-11
        )
        preds = [response(m, x, l)[1] for m, x in runs]
        assert abs(preds[1] - preds[0] - observed) < 1e-7
        trial[key] = {
            'delta': observed,
            'inches': l,
            'pred': preds,
            'residual_low': preds[0] - a['P'],
        }
    curve = []
    for l in np.linspace(0.01, 0.025, 31):
        small, large = [response(m, x, l)[1] for m, x in runs]
        curve.append({'inches': l, 'low': small, 'high': large, 'delta': large - small})
    # Different questions: can the high peak alone be reached? At the
    # longest wire how far outside the low box does a rescaled match occur?
    high_length = brentq(lambda l: response(*runs[1], l)[1] - b['P'], 0.021, 0.0215)

    def moved(r):
        q = r / a['re']
        x = q * runs[0][1]
        assert min(x) >= 5 and max(x) <= 40 and q * a["next_x"] > 40
        m = response(a, x, 0.025, r)
        return {
            're': r,
            'q': q,
            'y': m[0],
            'obs_y': a['y'] * q,
            'pred': m[1],
            'obs': a['P'] / q**2,
            'gap': m[1] - a['P'] / q**2,
        }

    root = brentq(lambda r: moved(r)['gap'], 985, 1000)
    separate = {
        'high_inches': high_length,
        'low_at_high_length': response(*runs[0], high_length)[1],
        'at_1000': moved(1000),
        'low_cross': moved(root),
    }
    return {
        'cases': [a, b],
        'curve': curve,
        'separate': separate,
        'low_bound': low_bound(pipes, a),
        'changes': {k: b[k][1] - a[k][1] for k in ('point', 'short', 'long')},
        'equal_length': trial,
    }


def low_bound(pipes, case):
    """Uniform lower bound for the filtered DNS ordinate at one low-Re site.
    This concerns the model only. Printed inner units are held fixed.
    In this box each spline is a single cubic. Use its Bernstein coefficients
    to account for possibly negative weights between grid lines."""
    from scipy.interpolate import CubicSpline

    a, b = 16.9, 17.4
    lo, hi = 1000.0, 1100.0
    assert a <= case['y'] - case['peak_3px'][0] <= case['y'] + case['peak_3px'][0] <= b
    assert lo <= case['re_3px_box'][0] <= case['re_3px_box'][1] <= hi

    def coefficients(grid, values):
        assert grid[0] < a < b < grid[-1] and not np.any((grid > a) & (grid < b))
        f = CubicSpline(grid, values)
        knots = np.array([f(a), f(a) + (b - a) / 3 * f(a, 1), f(b) - (b - a) / 3 * f(b, 1), f(b)])
        t = np.linspace(0, 1, 17)
        bern = np.stack([(1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t**3], axis=1)
        assert np.max(abs(bern @ knots - f(a + (b - a) * t))) < 1e-11
        return knots

    Lcap = hi * 0.025 / 4.86
    bounds = {}
    for p in pipes[:2]:
        t = Lcap * p.n / (2 * (p.r - p.y[:, None]))
        cap = np.sum(p.E * np.minimum(1.0, t * t / 3), axis=1)
        C = coefficients(p.x, p.v)
        W = coefficients(p.y, np.eye(len(p.y)))
        penalty = np.maximum(W, 0) @ cap
        bounds[p.name] = {'V': C, 'loss_cap': penalty, 'lower': np.min(C - penalty)}
        for ell in (0.0, Lcap * 0.5, Lcap):
            dg = p.loss_grid(ell)
            assert np.all(dg >= -1e-12) and np.all(dg <= cap + 1e-12)
            assert np.max(abs(W @ dg - coefficients(p.y, dg))) < 1e-11
    ends = [
        sum(w * bounds[p.name]['lower'] for p, w in Reference(pipes, r).cases) for r in (lo, hi)
    ]
    assert min(ends) > case['max_peak_3px']
    return {
        'y_box': [a, b],
        're_box': [lo, hi],
        'Lcap': Lcap,
        'by_dns': bounds,
        'at_ends': ends,
        'lower': min(ends),
        'observed_upper': case['max_peak_3px'],
    }


if __name__ == '__main__':
    import argparse
    from pathlib import Path

    from fetch import verify

    ap = argparse.ArgumentParser(description='Extract the two NBS runs from the public scans.')
    ap.add_argument('--data', type=Path, required=True)
    args = ap.parse_args()
    if not __debug__:
        ap.error('Do not disable assertions.')
    verify(args.data, subset='open')
    for record, x in reconstruct(args.data):
        print(
            record['Re_c'],
            'r, P, x, r bounds',
            record['re'],
            record['P'],
            record['y'],
            record['re_corners'],
        )
