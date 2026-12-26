"""Exact comparisons of linear interpolants of Claret & Torres Table 1.
Input: unmodified IOP revision1 text. Standard library. See CHOICES.md.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from bisect import bisect_left
from collections import defaultdict
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path

DIGEST = "998525b4f4ecf7379e47b2221218401a723becc58cffe3da867ca29e16c1b64f"
COARSE = (624, 625, 631)
FINE = (624, 626, 627, 628, 629, 630, 631)


def read(file):
    raw = file.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    by_track = defaultdict(list)
    rows = {}
    for i, line in enumerate(raw.splitlines()[22:], 23):
        label, age, *_, beta = line.decode("ascii").split()
        t = Q(Decimal(age.replace("D", "E")))
        b = Q(Decimal(beta)) * 10**6
        assert b.denominator == 1
        rows[i] = (int(t) if t.denominator == 1 else t, int(b))
        by_track[label].append(i)
    assert len(rows) == 19510 and len(by_track) == 10
    return rows, by_track


def longest(ids, rows):
    # Fenwick tree of (maximum length, number of ways to achieve it).
    ages = sorted({rows[i][0] for i in ids})
    tree = [(0, 0)] * (len(ages) + 1)

    def combine(a, b):
        return (a[0], a[1] + b[1]) if a[0] == b[0] else max(a, b)

    def lookup(j):
        best = (0, 1)
        while j:
            best = combine(best, tree[j])
            j -= j & -j
        return best

    for i in ids:
        j = bisect_left(ages, rows[i][0])
        n, c = lookup(j)
        j += 1
        while j < len(tree):
            tree[j] = combine(tree[j], (n + 1, c))
            j += j & -j
    return lookup(len(ages))


def linear(ids, rows, t):
    a, b = rows[ids[0]]
    for i in ids[1:]:
        s, d = rows[i]
        assert s > a
        if a <= t <= s:
            return b + (d - b) * Q(t - a, s - a)
        a, b = s, d
    raise ValueError("outside interpolation range")


def check(rows, groups):
    n, c = 0, 1
    print("track, printed rows, longest strictly increasing length, number of subsequences")
    for track, ids in groups.items():
        k, count = longest(ids, rows)
        print(track, len(ids), k, count)
        n += k
        c *= count
    assert (n, c) == (19504, 32)
    print("retained and ways", n, c)

    print("equal ages: track, lines, left/right distance yr, abs beta difference in millionths")
    for track, ids in groups.items():
        by_age = defaultdict(list)
        for i in ids:
            by_age[rows[i][0]].append(i)
        ages = sorted(by_age)
        last = None
        for j, t in enumerate(ages):
            pair = by_age[t]
            if len(pair) == 1:
                continue
            assert 0 < j < len(ages) - 1
            assert last is None or j - last >= 2
            last = j
            a, b = pair
            left, right = t - ages[j - 1], ages[j + 1] - t
            gap = abs(rows[a][1] - rows[b][1])
            print(track, a, b, left, right, gap)
            if gap > 1000:
                assert a == 625 and b == 630 and gap == 2864
                print("width over .001 yr", Q((left + right) * (gap - 1000), gap))

    print("fine - coarse: line, years, printed gap, min and max in millionths")
    t0, b0 = rows[624]
    t1, b1 = rows[625]
    assert t1 == rows[630][0]
    envelopes = {}
    for i in range(626, 630):
        t, b = rows[i]
        assert t0 + 1000 < t < t1 - 1000
        center = b - linear(COARSE, rows, t)
        delta = 1 + Q((b1 - b0) * 1000, t1 - t0)
        # Independent check over all six input rounding endpoints.
        values = []
        for signs in product((-1, 1), repeat=6):
            a, z, x = [u + s * 500 for u, s in zip((t0, t1, t), signs[:3])]
            p, q, y = [Q(2 * u + s, 2) for u, s in zip((b0, b1, b), signs[3:])]
            values.append(y - p - (q - p) * Q(x - a, z - a))
        assert (min(values), max(values)) == (center - delta, center + delta)
        envelopes[i] = min(values), max(values)
        print(i, t, *[f"{float(x):.9f}" for x in (center, *envelopes[i])])

    # At either of the two freely ordered knots 625 and 630 the other
    # interpolant is no more than 1000 yr away from its corresponding knot.
    rates = []
    for pair in ((624, 625), (625, 631), (629, 630), (630, 631)):
        (a, p), (z, q) = [rows[i] for i in pair]
        assert z - a > 1000
        rates.append(Q(abs(q - p) + 1, z - a - 1000))
    end_bound = abs(b1 - rows[630][1]) + 1 + max(rates) * 1000
    lower, upper = envelopes[628]
    assert end_bound < 2866 and lower > 2 * end_bound
    assert all(0 < lo <= hi < lower for i, (lo, hi) in envelopes.items() if i != 628)
    # Full piecewise linear comparison for all 2^16 corners, without
    # assuming the two equal printed ages retain any particular order.
    ids = tuple(range(624, 632))
    lo, hi = upper, lower
    for signs in product((-1, 1), repeat=2 * len(ids)):
        shifted = {
            i: (rows[i][0] + 500 * signs[j], rows[i][1] + Q(signs[j + len(ids)], 2))
            for j, i in enumerate(ids)
        }
        gaps = {}
        for i in ids:
            t = shifted[i][0]
            gaps[i] = abs(linear(FINE, shifted, t) - linear(COARSE, shifted, t))
        assert max(gaps, key=gaps.get) == 628
        lo, hi = min(lo, gaps[628]), max(hi, gaps[628])
    assert (lo, hi) == (lower, upper)
    print("bound at 625/630 in millionths", end_bound)
    print("corners", 2 ** (2 * len(ids)), "sharp bounds on max gap", lower / 10**6, upper / 10**6)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    check(*read(parser.parse_args().table))
