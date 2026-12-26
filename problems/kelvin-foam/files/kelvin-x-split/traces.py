"""Two moments suffice for multiplicity. Counterexample for just the mean.

CC BY 4.0. dainuofei / OpenAI Codex (GPT-6). Reuses #393 §5, #231 sector
coordinates and the integer residual engine. See README.md and proof.md.
"""

import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from fields import character
from flint import fmpz_mat
from model import EM, JREL, SIGNS, Input, display, sqrt_up, v

LAM, HIGH, P = F("1.125"), F("3.64"), F(6)
SIG = SIGNS[1]  # no pressure in this sector


def compress(src, k, high=False):
    """k=1 gives candidate lifts. k=2 verifies 8x8 or 9x9 lower forms."""
    matrices, masses, _, t, _ = src.base
    d = 4 * k + int(high)
    cols = {}
    for i in range(1160, 1240):
        q, j = divmod(i - 1160, 20)
        w = t[j + 1] - t[j]
        cols[i] = [(k * q, w)]
        if k == 2:
            cols[i].append((k * q + 1, w * (1 - t[j] - t[j + 1])))
    if high:
        cols[1240] = [(8, F(1))]
    result = []
    for f in range(3):
        r = int(f < 2)
        n = 1240 + r + int(high)
        A = defaultdict(F)
        for (i, j), x in matrices[f].items():
            if high:
                A[i, j] += x
            elif 1240 not in (i, j):
                A[i - int(i > 1240), j - int(j > 1240)] += x
        if high:
            A[1240, 1240] -= src.base[2][f][0] / P
        for i, m in masses[f].items():
            A[i, i] -= (HIGH if high else LAM) * m
        R = np.zeros((d, n))
        for i, row in cols.items():
            for z, w in row:
                R[z, i] = float(w)
        rc = tuple(zip(*A))
        L = sp.csc_matrix((list(map(float, A.values())), rc), shape=(n, n))
        K = L + sp.tril(L, -1).T
        T = sp.bmat([[K, sp.csc_matrix(R.T)], [sp.csc_matrix(R), None]], format="csc")
        rhs = np.zeros((n + d, d))
        rhs[n:] = np.eye(d)
        y = sla.splu(T).solve(rhs)
        S = -(y[n:] + y[n:].T) / 2
        S = [
            [
                F(round(float(x) * 2**34), 2**34) - (i == j) * F(1, 2**16)
                for j, x in enumerate(row)
            ]
            for i, row in enumerate(S)
        ]
        assert all(S[i][j] == S[j][i] for i, j in product(range(d), repeat=2))
        if high:
            assert S[-1][-1] < 0
        if k == 2:
            for i, left in cols.items():
                for j, right in cols.items():
                    if i >= j:
                        A[i, j] -= sum(S[a][b] * x * z for a, x in left for b, z in right)
            count, _, margin = v.inertia_bound({u: 256 * x for u, x in A.items() if x}, n, r)
            print(f"Local lower form F{f + 1}, n, negatives, margin", n, count, display(margin))
        result.append((S, y[:1240]))
    return result


def symbol(src, forms, k, sig=SIG, high=False):
    patches, links = src.topo[:2]
    _, tests, reps, coord = v.sector(src.topo, sig)
    assert high or not tests
    starts = sorted({a for (e, pair), col in coord.items() if len(e) == 2 for a, _ in col})
    if not high:
        assert len(starts) == 37
    out = defaultdict(F)
    maps = {}
    for key, mult in reps:
        f, pair = patches[key]
        S = forms[f][0]
        cols = []
        for q in range(4):
            e, rev = links[key, q]
            for j in range(k):
                cols.append(
                    [
                        (k * starts.index(i) + j, (-x if j and rev else x))
                        for i, x in coord[e, pair]
                    ]
                )
        if high:
            a, b = pair
            cols.append(
                [(len(starts) * k + i, t.get(a, 0) - t.get(b, 0)) for i, t in enumerate(tests)]
            )
        maps[key] = cols
        for i, row in enumerate(cols):
            for j, col in enumerate(cols):
                for a, x in row:
                    for b, y in col:
                        if a >= b:
                            out[a, b] += (mult * x * y) * S[i][j]
    if high:
        return out, len(starts) * k, len(tests)
    return out, maps


def check_full(src, sig, forms, A, n, r, neg):
    """Reassemble from all 240 patches. No orbit counts or floating LDL."""
    patches, links = src.topo[:2]
    _, tests, _, coord = v.sector(src.topo, sig)
    full = fmpz_mat(n + r, n + r)
    scale = 2**34
    templates = []
    for S, _ in forms:
        assert all((x * scale).denominator == 1 for row in S for x in row)
        templates.append(fmpz_mat([[int(x * scale) for x in row] for row in S]))
    starts = {i for (e, pair), col in coord.items() if len(e) == 2 for i, _ in col}
    pos = {i: 2 * j for j, i in enumerate(sorted(starts))}
    assert len(pos) * 2 == n
    for k, (kind, pair) in patches.items():
        S = templates[kind]
        J = fmpz_mat(S.nrows(), n + r)
        for q, (a, b) in enumerate(v.ENDS):
            edge = links[k, q][0]
            assert set(edge) == {k[a], k[b]}
            for base, factor in coord[edge, pair]:
                j = pos[base]
                J[2 * q, j] = factor
                J[2 * q + 1, j + 1] = factor if edge[0] == k[a] else -factor
        for i, p in enumerate(tests):
            J[8, n + i] = p.get(pair[0], 0) - p.get(pair[1], 0)
        full += J.transpose() * S * J
    for i, j in product(range(n + r), repeat=2):
        assert int(full[i, j]) == scale * A.get((max(i, j), min(i, j)), 0)
    # Integer congruence. Dominance makes this square basis invertible.
    Y = np.linalg.eigh(np.array(full.tolist(), dtype=float))[1]
    V = fmpz_mat([[round(float(x) * 2**30) for x in row] for row in Y])
    gram = V.transpose() * full * V
    signed = []
    for i, row in enumerate(gram.tolist()):
        assert 2 * abs(row[i]) > sum(map(abs, row))
        signed.append(row[i] < 0)
    assert sum(signed) == neg


def negative(src):
    """Actual negative Rayleigh test in the relaxed finite problem.

    Optimize provisionally, then enforce every whole-edge mean in integers.
    This is not a conforming trial in the original problem.
    """
    forms = compress(src, 1)
    A, maps = symbol(src, forms, 1)
    L = np.zeros((37, 37))
    for (i, j), x in A.items():
        L[i, j] = L[j, i] = float(x)
    z = [6 * round(float(x) * 2**24) for x in np.linalg.eigh(L)[1][:, 0]]
    mats, mass, _, t, _ = src.base
    widths = [t[i + 1] - t[i] for i in range(20)]
    w = [int(1000 * x) for x in widths]
    assert w == w[::-1] and w[0] == 6 and sum(w) == 1000
    assert all(1000 * x == y for x, y in zip(widths, w))
    patches, links, _, perms, acts = src.topo
    _, _, reps, _ = v.sector(src.topo, SIG)
    lifted = {}
    numerator = denominator = F(0)
    for key, mult in reps:
        f, (a, b) = patches[key]
        mean = [sum(z[i] * x for i, x in row) for row in maps[key]]
        u = [6 * round(float(x) / 6) for x in forms[f][1] @ mean]
        for q in range(4):
            j = 1160 + 20 * q
            extra, rem = divmod(
                1000 * mean[q] - sum(r * s for r, s in zip(w, u[j : j + 20])), w[0]
            )
            assert rem == 0
            u[j] += extra
        for g, perm in perms.items():
            h = acts[key, g]
            sign = character(g, SIG) * (1 if perm[a] < perm[b] else -1)
            vec = [sign * x for x in u]
            assert lifted.setdefault(h, vec) == vec
        m = mats[f]
        val = sum(x * u[i] * u[j] * (1 if i == j else 2) for (i, j), x in m.items() if i < 1240)
        if f < 2:
            val -= (
                sum(x * u[j] for (i, j), x in m.items() if i == 1241 and j < 1240) ** 2
                / m[1241, 1241]
            )
        numerator += mult * val
        denominator += mult * sum(x * u[i] ** 2 for i, x in mass[f].items())
    assert lifted.keys() == patches.keys()
    sides = defaultdict(list)
    for (key, q), (e, rev) in links.items():
        start = 1160 + 20 * q
        y = lifted[key][start : start + 20]
        sides[e].append((patches[key][1], y[::-1] if rev else y))
    bad = 0
    for values in sides.values():
        x, y, *z = [vec for _, vec in sorted(values)]
        diff = [a - b + c for a, b, c in zip(x, y, z[0] if z else [0] * 20)]
        assert not sum(r * s for r, s in zip(diff, w))
        bad += sum(s != 0 for s in diff)
    assert len(sides) == 368 and bad > 0 and denominator > 0
    assert numerator < F("1.1087") * denominator
    print(
        "Whole means: 368 exact, segment mismatches",
        bad,
        "relaxed quotient",
        display(numerator / denominator),
    )


def fifth(src):
    forms = compress(src, 2, high=True)
    for sig, num in zip(v.SIGNS[:4], [0, 1, 1, 0]):
        assert sig[0] == 1 and num == int(sig in SIGNS)
        S, n, r = symbol(src, forms, 2, sig=sig, high=True)
        neg, _, margin = v.inertia_bound(S, n + r, num + r)
        check_full(src, sig, forms, S, n, r, neg)
        print(
            "High",
            v.label(sig),
            "edges, pressure, negative pivots, margin",
            n,
            r,
            neg,
            display(margin),
        )
    # Supremum over a sector's pressure tests, with the full graph estimate
    # of #393 §6.1 (on 16 cells both numerator and denominator duplicate).
    _, _, moments, _, k = src.base
    G = max(g / m for m, g, d in moments)
    D = max(d / m for m, g, d in moments)
    B = (1 + JREL) * sqrt_up(D) + JREL * sqrt_up(G)
    debit = P * 13 * k * G
    loss = P * F(13, 12) * B**2
    assert debit < 1
    bound = (HIGH / (1 + HIGH * k / (1 - debit)) - EM - loss) / (1 + JREL)
    assert debit < F(".022") and loss < F(".006908")
    assert bound > F("3.62828")
    print("PASS: fifth, debit, loss, continuous lower", display(debit, loss, bound))


def main(src):
    negative(src)
    fifth(src)
    forms = compress(src, 2)
    S, _ = symbol(src, forms, 2)
    check_full(src, SIG, forms, S, 74, 0, 0)
    print("Five integer congruences agree with full 240-chart assembly")
    _, _, margin = v.inertia_bound(S, 74, 0)
    k = src.base[-1]
    bound = (LAM / (1 + LAM * k) - EM) / (1 + JREL)
    assert bound > F("1.12345")
    print(
        "PASS: 74 coordinates, zero negative pivots, margin, continuous lower",
        display(margin, bound),
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    src = Input(root)
    src.verify(root)
    main(src)
