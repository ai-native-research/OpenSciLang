"""Count X directly, with two half-edge means and all eight pressures.

Independent of reflection coordinates and the moment compression of traces.py.
Uses the same local patch bound, geometry and inputs. CC BY 4.0. dainuofei
with OpenAI Codex (GPT-6). See proof.md.
"""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

import numpy as np
from audit_lower import second_inertia
from flint import fmpz_mat
from model import EM, JREL, Input, display, sqrt_up
from scipy.linalg import solve

UNIT = 1 << 34
P = 6
CX = [0, 100, 50, 150, 100, 100, 0, 0]


def winding(x, center):
    """x and center in integer labels (pitch 200). Choose the near copy."""
    k = (center + 100 - x) // 200
    assert abs(x + 200 * k - center) < 100
    return k


def sign(k):
    return -1 if k % 2 else 1


def layout(source):
    # Only the 120 base patches. Orient by base chamber number throughout.
    # Each edge has its own lift anchored at its lexicographically first end.
    occ = defaultdict(list)
    maps = []
    names = []
    for vertices, (kind, pair) in source.d["patches"]:
        k = list(map(tuple, vertices))
        a, b = sorted(pair)
        assert 0 <= a < b < 8
        anchor = k[0][0]
        ka, kb = winding(CX[a], anchor), winding(CX[b], anchor)
        cols = [[] for i in range(9)]
        cols[8] = [(592 + a, sign(ka)), (592 + b, -sign(kb))]
        for z, (i, j) in enumerate([(0, 1), (0, 2), (1, 3), (2, 3)]):
            edge = tuple(sorted((k[i], k[j])))
            m = winding(edge[0][0], anchor)
            assert ka - m == winding(CX[a], edge[0][0])
            assert kb - m == winding(CX[b], edge[0][0])
            assert winding(edge[1][0], anchor) - m == winding(edge[1][0], edge[0][0])
            first = 2 * z + int(k[i] != edge[0])
            occ[edge].append((a, b, sign(m), cols[first], cols[first ^ 1]))
        names.append(kind)
        maps.append(cols)

    assert Counter(names) == {0: 48, 1: 48, 2: 24}
    assert Counter(map(len, occ.values())) == {2: 72, 3: 112}
    start = 0
    for edge in sorted(occ):
        entries = occ[edge]
        fibers = sorted({i for a, b, *_ in entries for i in (a, b)})
        pairs = sorted((a, b) for a, b, *_ in entries)
        if len(entries) == 2:
            assert pairs == [tuple(fibers)] * 2
        else:
            assert len(fibers) == 3 and pairs == list(combinations(fibers, 2))
        # Set the smallest chamber potential to zero on each half.
        for a, b, s, first, last in entries:
            for c, factor in [(a, s), (b, -s)]:
                if c != fibers[0]:
                    j = start + 2 * (fibers.index(c) - 1)
                    first.append((j, factor))
                    last.append((j + 1, factor))
        start += 2 * (len(fibers) - 1)
    assert start == 592
    print("Direct X: 120 base charts, 72 seams, 112 triple sides, 592 traces, 8 pressures")
    return list(zip(names, maps))


def local(src, lam, f):
    K, mass, moments, knots, _ = src.base
    rank = int(f < 2)
    size = 1241 + rank
    A = defaultdict(F, K[f])
    A[1240, 1240] -= moments[f][0] / P
    for i, t in mass[f].items():
        A[i, i] -= lam * t
    # A different extraction. Half intervals [0,1/2] and [1/2,1].
    # Compute (R A^{-1} R^t)^{-1} as a proposal only.
    B = np.zeros((size, size))
    for (i, j), t in A.items():
        B[i, j] = B[j, i] = float(t)
    rows = []
    assert knots[10] == F(1, 2)
    for q in range(8):
        row = [
            (1160 + 10 * q + i, 2 * (knots[j + 1] - knots[j]))
            for i, j in enumerate(range(10 * (q % 2), 10 * (q % 2 + 1)))
        ]
        assert sum(w for i, w in row) == 1
        rows.append(row)
    rows.append([(1240, F(1))])
    R = np.zeros((9, size))
    for i, row in enumerate(rows):
        for j, w in row:
            R[i, j] = float(w)
    Z = np.linalg.inv(R @ solve(B, R.T, assume_a="sym"))
    S = [
        [round(float(t) * UNIT) - int(i == j) * (1 << 19) for j, t in enumerate(row)]
        for i, row in enumerate((Z + Z.T) / 2)
    ]
    assert S[-1][-1] < 0 and all(S[i][j] == S[j][i] for i, j in product(range(9), repeat=2))
    for i, j in product(range(9), repeat=2):
        for a, w in rows[i]:
            for b, z in rows[j]:
                if a >= b:
                    A[a, b] -= F(S[i][j], UNIT) * w * z
    second_inertia({k: x for k, x in A.items() if x}, size, rank)
    return S


def inertia(incidence, forms):
    # Remove the common factor two. Verify inertia by an exact congruence.
    A = [[0] * 600 for i in range(600)]
    for kind, cols in incidence:
        S = forms[kind]
        for i, j in product(range(9), repeat=2):
            for a, x in cols[i]:
                for b, y in cols[j]:
                    A[a][b] += S[i][j] * x * y
    assert all(row == list(col) for row, col in zip(A, zip(*A)))
    pp = [row[592:] for row in A[592:]]
    for j in range(1, 9):
        assert (-1) ** j * fmpz_mat([row[:j] for row in pp[:j]]).det() > 0
    V = np.linalg.eigh(np.array(A, dtype=float))[1]
    T = fmpz_mat([[round(float(x) * 2**36) for x in row] for row in V])
    gram = T.transpose() * fmpz_mat(A) * T
    count = 0
    for i, row in enumerate(gram.tolist()):
        assert 2 * abs(row[i]) > sum(map(abs, row))
        count += int(row[i] < 0)
    return count


def main(root):
    src = Input(root)
    src.verify(root)
    maps = layout(src)
    _, _, moments, _, k = src.base
    C = max(g / m for m, g, d in moments)
    E = max(d / m for m, g, d in moments)
    paid = 13 * P * k * C
    loss = F(13, 12) * P * ((1 + JREL) * sqrt_up(E) + JREL * sqrt_up(C)) ** 2
    assert 0 < paid < 1
    for target, bound, index in [
        (".92", ".91165", 1),
        ("1.125", "1.11653", 3),
        ("3.64", "3.62828", 5),
    ]:
        lam = F(target)
        forms = [local(src, lam, f) for f in range(3)]
        neg = inertia(maps, forms)
        assert neg == 8 + index - 1
        low = (lam / (1 + lam * k / (1 - paid)) - loss - EM) / (1 + JREL)
        assert low > F(bound)
        print(
            "X, finite threshold, dimension, negative count, index, lower",
            target,
            600,
            neg,
            index,
            display(low),
        )
    print("PASS: whole X lower counts without reflection splitting")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
