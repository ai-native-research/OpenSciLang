"""Rational certificate for one conditional NBS comparison. Standard library.
Decimal fields of the two Rome tables per case are treated as exact.
CC BY 4.0, dainuofei. See README for hypotheses and attribution.
"""

import argparse
import gzip
import itertools
import re
from bisect import bisect_right
from fractions import Fraction as Q
from functools import cache
from math import ceil, isqrt
from pathlib import Path

from fetch import verify


def atan_part(n, terms):
    return sum(Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(terms))


# Machin. The alternating remainder after an odd number of terms is negative.
PI_HI = 16 * atan_part(5, 15) - 4 * atan_part(239, 6)
UNIT = 10**18


def derivatives(x, v):
    """First derivatives, exact not-a-knot end conditions. At either
    end, eliminate the next-but-one unknown from third-derivative
    continuity using the first interior equation."""
    h = [b - a for a, b in itertools.pairwise(x)]
    assert min(h) > 0 and len(x) == len(v) >= 4
    slope = [(b - a) / d for a, b, d in zip(v, v[1:], h)]

    def end(a, b, m, t):
        return b, a + b, (b * (2 * b + 3 * a) * m + a * a * t) / (a + b)

    diag, upper, rhs = end(*h[:2], *slope[:2])
    c, f = [upper / diag], [rhs / diag]
    last, prev, right = end(*h[-1:-3:-1], *slope[-1:-3:-1])
    for i in range(1, len(x)):
        if i == len(x) - 1:
            a, b, d, y = prev, last, 0, right
        else:
            a, d = h[i], h[i - 1]
            b, y = 2 * (a + d), 3 * (a * slope[i - 1] + d * slope[i])
        denom = b - a * c[-1]
        c.append(d / denom)
        f.append((y - a * f[-1]) / denom)
    for j in range(len(x) - 2, -1, -1):
        f[j] -= c[j] * f[j + 1]
    return f


def spline(x, v):
    d = derivatives(x, v)

    @cache
    def at(z):
        i = min(bisect_right(x, z) - 1, len(x) - 2)
        assert x[0] <= z <= x[-1]
        h = x[i + 1] - x[i]
        m = (v[i + 1] - v[i]) / h
        b = (3 * m - 2 * d[i] - d[i + 1]) / h
        a = (d[i] + d[i + 1] - 2 * m) / h**2
        t = z - x[i]
        return v[i] + t * (d[i] + t * (b + t * a)), d[i] + t * (2 * b + 3 * t * a)

    def controls(l, r):
        assert l < r and not any(l < s < r for s in x)
        a, b = at(l)
        c, d = at(r)
        return a, a + (r - l) * b / 3, c - (r - l) * d / 3, c

    return controls


def prefix(stream, n):
    """Upper sums for sum_n E_n min(1, K n^2), split where K n^2 = 1."""
    a, b = [0], [0]
    for i in range(1, n + 1):
        row = next(stream).split()
        if i == 1:
            wave, y = map(Q, row[:2])
        assert Q(row[1]) == y
        raw = Q(row[4])
        assert raw >= 0
        a.append(a[-1] + ceil(raw * i * UNIT))
        b.append(b[-1] + ceil(raw * UNIT / i))

    def cap(lmax):
        assert wave > 2 * PI_HI * y
        k = (lmax * PI_HI / (wave - 2 * PI_HI * y)) ** 2 / 3
        cut = min(n, isqrt(k.denominator // k.numerator))
        assert k * cut**2 <= 1 and (cut == n or k * (cut + 1) ** 2 > 1)
        return (k * a[cut] + b[-1] - b[cut]) / UNIT

    return wave, y, cap


def model(folder, tag):
    rows = (folder / f'Pipe_profiles_Retau{tag}.dat').read_text(encoding='ascii').splitlines()
    cols = [s.split() for s in rows if s.strip() and not s.lstrip().startswith('%')]
    x = [Q(u[0]) for u in cols]
    values = spline(x, [Q(u[3]) for u in cols])
    with gzip.open(folder / f'specth_map_Retau{tag}.dat.gz', 'rt', encoding='ascii') as stream:
        assert 'w,v,u' in next(stream).replace(' ', '')
        n, m = map(int, re.findall(r'\d+', next(stream)))
        assert m == len(x)
        for _ in range(n * (m - 62)):
            next(stream)
        waves, y, caps = zip(*[prefix(stream, n) for _ in range(62)][::-1])
        assert len(set(waves)) == 1 and not stream.read().strip()
    # Validate the two endpoint equations, including on nonuniform grids.
    for abscissa in (x, y):
        for p in range(4):
            got = derivatives(abscissa, [z**p for z in abscissa])
            assert got == [p * z ** (p - 1) if p else 0 for z in abscissa]
    cardinal = [spline(y, [Q(j == k) for j in range(len(y))]) for k in range(len(y))]

    @cache
    def piece(l, r):
        weights = list(zip(*(s(l, r) for s in cardinal)))
        assert all(sum(w) == 1 for w in weights)
        return list(zip(values(l, r), weights))

    def bound(lo, hi, top):
        grid = sorted({lo, hi} | {z for z in [*x, *y] if lo < z < hi})
        caps_at_top = [c(Q(top, 1) * Q(25, 4860)) for c in caps]
        return min(
            v - sum(a * u for a, u in zip(w, caps_at_top) if a > 0)
            for l, r in itertools.pairwise(grid)
            for v, w in piece(l, r)
        )

    return bound


def show(z, upper=False):
    k = ceil(z * 10**8) if upper else z * 10**8 // 1
    return f'{k // 10**8}.{k % 10**8:08d}'


def certificate(folder):
    B, C = [model(folder, t) for t in (500, 1140)]
    # log(r/B) / log(C/B) > 0.8497 for every r considered below.
    assert 10000**10000 > 11322**8497 * 4956**1503
    w = Q(8497, 10000)
    left, right = Q(169, 10), Q(174, 10)
    obs = Q(6890, 1000)

    def check(a, b, limit):
        p, q = B(a, b, limit), C(a, b, limit)
        assert p < q
        return p, q, p + w * (q - p)

    p, q, base = check(left, right, 1100)
    print('Fixed x. B, C and mixture lower bounds:', *(show(t) for t in (p, q, base)))
    assert base > Q('7.59965')
    cuts = [1000, 1004, 1011, 1025, 1050, 1100]
    margins = []
    print('Rescaled x and V. r interval, model lower, observed upper, margin lower:')
    for l, h in itertools.pairwise(cuts):
        _, _, value = check(left * l / 1056, right * h / 1055, h)
        upper = obs * Q(1056, l) ** 2
        margins.append(value - upper)
        print(l, h, show(value), show(upper, True), show(margins[-1]))
    assert min(margins) > Q('0.0249')
    print('Both conditional inequalities verified with rational arithmetic.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', required=True, type=Path)
    args = ap.parse_args()
    if not __debug__:
        ap.error('Do not disable assertions.')
    verify(args.data, subset='proof')
    certificate(args.data)
