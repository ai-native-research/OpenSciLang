"""Integer spin correlations and connected dimer measurements.
All 120 pairs and all 7,260 unordered pairs of pairs. dainuofei, CC BY 4.0.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

import numpy as np
from levels import Level, expand
from sectors import PAIRS, STATES, N, lift, sites, swap
from witness import rounded

BOND_PAIRS = list(combinations_with_replacement(PAIRS, 2))
BOND_NUMBER = {b: i for i, b in enumerate(PAIRS)}


def canonical(i, j):
    return (i, j) if i < j else (j, i)


def symmetries(periodic):
    # Enumerate exact site actions independently of the orbit basis.
    offsets = range(4) if periodic else (0,)
    for dx, dy, sx, sy, xy in product(offsets, offsets, (1, -1), (1, -1), (0, 1)):

        def transform(x, y, xy=xy, dx=dx, dy=dy, sx=sx, sy=sy):
            if xy:
                x, y = y, x
            return (
                dx + sx * x + (0 if periodic or sx == 1 else 3),
                dy + sy * y + (0 if periodic or sy == 1 else 3),
            )

        yield sites(transform)


def signed_rows(periodic):
    horiz = []
    for x, y in product(range(4) if periodic else range(3), range(4)):
        b = canonical(x + 4 * y, (x + 1) % 4 + 4 * y)
        horiz.append((b, (-1) ** x))
    transpose = sites(lambda x, y: (y, x))
    vert = [(canonical(transpose[i], transpose[j]), sign) for (i, j), sign in horiz]
    return horiz, vert


@dataclass
class Measurements:
    base: Level
    C: dict
    D: dict
    S: dict
    mean: F
    variance: F

    def raw(self, b, e):
        return self.D[canonical(b, e)] + self.C[b] * self.C[e]


def measure(square, g, base):
    assert base.spin == 0 and base.key == ("0+/0+/+/+" if square.periodic else "+/+/+/+")
    v, n, eta = expand(base.w), base.w.norm, base.eta
    maps = []
    for p in symmetries(square.periodic):
        assert np.array_equal(v[lift(p)], v)
        maps.append([canonical(p[i], p[j]) for i, j in PAIRS])
    assert len(maps) == (128 if square.periodic else 8)

    # P_b v and sigma^z_i sigma^z_j v, integer vectors in the bit basis.
    P, Z, C, D = {}, {}, {}, {}
    for i, j in PAIRS:
        b = i, j
        P[b] = v[swap(i, j)]
        Z[b] = (1 - 2 * (((STATES >> i) ^ (STATES >> j)) & 1)).astype(object) * v
        C[b] = F(2 * (v @ P[b]) - n, 4 * n)
        # For the exact singlet, <B_ij> = (3/4) <sigma_i^z sigma_j^z>.
        assert abs(C[b] - F(3 * (v @ Z[b]), 4 * n)) <= F(5, 2) * eta
    for i in range(N):
        C[i, i] = F(3, 4)
        assert abs(sum(C[canonical(i, j)] for j in range(N))) <= 15 * eta

    reps = 0
    for b, e in BOND_PAIRS:
        if (b, e) in D:
            continue
        reps += 1
        raw = F(4 * (P[b] @ P[e]) - 2 * (v @ (P[b] + P[e])) + n, 16 * n)
        # B_e is a spin scalar, so rotating the first factor suffices.
        alt = F(3 * (Z[b] @ (2 * P[e] - v)), 16 * n)
        assert abs(raw - alt) <= F(9, 4) * eta
        connected = raw - C[b] * C[e]
        for m in maps:
            f, h = m[BOND_NUMBER[b]], m[BOND_NUMBER[e]]
            assert C[f] == C[b] and C[h] == C[e]
            key = canonical(f, h)
            assert key not in D or D[key] == connected
            D[key] = connected
    assert len(D) == 7260
    for b, e in BOND_PAIRS:
        if b == e:
            assert D[b, e] + C[b] * C[e] == F(3, 16) - C[b] / 2
        elif set(b) & set(e):
            assert D[b, e] + C[b] * C[e] == C[tuple(sorted(set(b) ^ set(e)))] / 4

    weights = {b: F(1) for b in square.nn}
    weights.update({b: g for b in square.nnn})
    assert sum(t * C[b] for b, t in weights.items()) == base.rho
    for b in PAIRS:
        zero = sum(t * D[canonical(b, e)] for e, t in weights.items())
        assert abs(zero) <= F(3, 2) * sum(weights.values()) * eta

    S = {}
    cosine = (1, 0, -1, 0)
    for a, b in product(range(4), repeat=2):

        def phase(i, a=a, b=b):
            return a * (i % 4) + b * (i // 4)

        S[a, b] = F(3, 4) + sum(cosine[(phase(i) - phase(j)) % 4] * C[i, j] for i, j in PAIRS) / 8
    assert abs(S[0, 0]) <= 15 * eta and sum(S.values()) == 12
    x, y = signed_rows(square.periodic)
    assert sorted(b for b, _ in x + y) == square.nn

    def dimer(row):
        m = sum(t * C[b] for b, t in row) / len(row)
        var = sum(t * u * D[canonical(b, e)] for b, t in row for e, u in row) / len(row) ** 2
        return m, var

    m, var = dimer(x)
    assert (m, var) == dimer(y)
    if square.periodic:
        assert m == 0 and len({C[b] for b in square.nn}) == 1
    print(
        "D representatives",
        reps,
        "S(pi,pi)",
        rounded(S[2, 2], 13, 15 * eta),
        "D(56,9-10)",
        rounded(D[(5, 6), (9, 10)], 13, F(3, 2) * eta),
    )
    return Measurements(base, C, D, S, m, var)
