"""Exact residuals at complex nodes plus an interpolation proof between nodes.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See the accompanying record.
All floating-point linear algebra is confined to proposing integer witnesses.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import ceil
from time import monotonic

import numpy as np
from arcs import ar
from flint import arb as R
from lattice import N

BITS = 28
B = 1 << BITS
SCALE = B * B


@lru_cache(None)
def trig(x):
    if x < 0:
        c, s = trig(-x)
        return c, -s
    z = R.pi() * ar(x)
    out = []
    for a in (z.cos(), z.sin()):
        t = round(float(a) * B)
        assert abs(t) <= B and abs(a * B - t) < 1
        out.append(t)
    return tuple(out)


def gram(A, C):
    return np.einsum("ik,jk->ij", A, C, dtype=np.int64, optimize=False)


def check(real, imag):
    """Return a strictly positive integer Gershgorin margin or None."""
    assert real.dtype == imag.dtype == np.int64
    assert np.array_equal(real, real.T) and np.array_equal(imag, -imag.T)
    assert all(-(2**62) < int(t.min()) <= int(t.max()) < 2**62 for t in (real, imag))
    try:
        U = np.linalg.cholesky((real + 1j * imag) / SCALE - np.eye(N) * 2.0**-15)
    except np.linalg.LinAlgError:
        return None
    assert U.shape == (N, N) and np.max(np.abs(U)) < 7
    A, C = (np.rint(t * B).astype(np.int64) for t in [U.real, U.imag])
    # Exact squared row norms first. Individual entries are below 2^31.
    # When a crude bound is inconclusive, sum with Python integers.
    # Row norms also bound every partial real/imag dot by Cauchy-Schwarz.
    assert all(-(2**31) < int(t.min()) <= int(t.max()) < 2**31 for t in (A, C))
    sq = A * A + C * C
    assert sq.min() >= 0
    # Certify the subsequent int64 sum without relying on modular overflow.
    if int(sq.max()) * N >= 2**62:
        assert max(sum(map(int, row)) for row in sq) < 2**62
    else:
        assert int(sq.sum(axis=1).max()) < 2**62
    W = gram(A, C)
    re = real - (gram(A, A) + gram(C, C))
    im = imag - (W.T - W)
    worst = max(max(abs(int(t.min())), abs(int(t.max()))) for t in (re, im))
    assert 2 * (N + 1) * worst < 1 << 63
    # Hermitian complex Gershgorin with |a+ib| <= |a|+|b|.
    diag = re.diagonal().copy()
    np.fill_diagonal(re, 0)
    m = int(np.min(diag - (np.abs(re) + np.abs(im)).sum(axis=1)))
    return m if m > 0 else None


class Symbol:
    def __init__(self, H, den, pos):
        self.H, self.den = H, den
        freq = sorted({h for i, j, h in H})
        dic = {f: i for i, f in enumerate(freq)}
        acc, loss, error = [[0] * N for _ in range(3)]
        loc, ids, nums = [], [], []
        for (i, j, h), a in H.items():
            n = round(F(a * B, den))
            assert abs(n * den - a * B) * 2 <= den
            assert H[j, i, tuple(-x for x in h)] == a
            loc.append(N * i + j)
            ids.append(dic[h])
            nums.append(n)
            acc[i] += abs(n) * B
            # Scaled row error for coefficient and phase rounding.
            error[i] += B // 2 + 2 * abs(n)
            loss[i] += abs(a) * sum(
                (400 * h[t] + pos[j][t] - pos[i][t]) ** 2 for t in range(3)
            )
        assert max(acc) < 1 << 61 and max(error) < 1 << 55
        self.freq = freq
        self.loc, self.ids, self.nums = (
            np.asarray(A, dtype=np.int64) for A in [loc, ids, nums]
        )
        self.err = np.array(error, dtype=np.int64)
        # pi^2 < 9.87
        assert R.pi() ** 2 < R("9.87")
        self.loss = [F(987 * n, 800 * 400**2 * den) for n in loss]
        print(
            "  row loss on unit cube <=",
            float(max(self.loss)),
            "rounding <=",
            max(error) / SCALE,
        )
        self.seen = {}
        self.margin = SCALE
        self.cells = Counter()
        self.leaves = set()

    def assemble(self, t):
        v = [trig(sum(a * b for a, b in zip(t, h))) for h in self.freq]
        arrays = []
        for table in zip(*v):
            arr = np.zeros((N, N), np.int64)
            cf = np.asarray(table, dtype=np.int64)[self.ids] * self.nums
            np.add.at(arr.ravel(), self.loc, cf)
            arrays.append(arr)
        return arrays

    def test(self, t, width, sub):
        # Interpolation diagonal and radial minorant. Congruence by the
        # position gauge can be undone at the nodes, even on the boundary.
        key = t, width, sub
        if key in self.seen:
            return self.seen[key]
        offset = [ceil(SCALE * (width**2 * s + sub)) for s in self.loss]
        assert max(map(abs, offset)) < 1 << 60
        A, C = self.assemble(t)
        A[np.diag_indices(N)] -= self.err + np.array(offset, dtype=np.int64)
        m = check(A, C)
        self.seen[key] = m is not None
        if m is not None:
            self.margin = min(self.margin, m)
        return self.seen[key]

    def negative(self, phase=(0, 0, 0)):
        # Try a real phase outside a successful bound. An integer Rayleigh
        # witness is for the reduced matrix, not for the physical Hessian.
        assert all(x in (0, 1) for x in phase)
        A, C = self.assemble(tuple(map(F, phase)))
        assert not np.any(C)
        vec = np.linalg.eigh(A / SCALE)[1][:, 0]
        y = [round(x * 1000000) for x in vec.tolist()]
        q = sum(
            a * y[i] * y[j] * (1 - 2 * (sum(r * s for r, s in zip(h, phase)) % 2))
            for (i, j, h), a in self.H.items()
        )
        assert q < 0
        print(
            "  negative control, phase and integer Rayleigh quotient",
            phase,
            q,
            "/",
            self.den * sum(v * v for v in y),
        )

    def box(self, idx, n, r2, slope):
        # The monotone floor rule (clamped at n-1) selects a sorted box
        # at every level, including exact dyadic boundaries.
        i, j, k = idx
        if i < j or j < k:
            return
        if sum((a + 1) ** 2 for a in idx) < n * n * r2:
            return
        h = F(1, n)
        lo = sum(a * a for a in idx) * h * h
        a = slope if lo < r2 else F(0)
        if n >= 4:
            for delta in product((0, 1), repeat=3):
                t = tuple(h * (x + y) for x, y in zip(idx, delta))
                sub = a * (sum(x * x for x in t) - r2)
                if not self.test(t, h, sub):
                    break
            else:
                assert (idx, n) not in self.leaves
                self.leaves.add((idx, n))
                self.cells[n] += 1
                return
        assert n < 128, ("uncovered box", idx, n)
        for child in product((0, 1), repeat=3):
            self.box(tuple(2 * x + y for x, y in zip(idx, child)), 2 * n, r2, slope)

    def audit(self, r2, slope):
        # Rebuild the required keys without the recursion. In particular
        # a failed test can trigger subdivision but cannot certify a leaf.
        used = set()
        for idx, n in self.leaves:
            assert 4 <= n <= 128 and n & (n - 1) == 0
            assert n > idx[0] >= idx[1] >= idx[2] >= 0
            lo = sum(i * i for i in idx)
            assert sum((i + 1) ** 2 for i in idx) >= r2 * n * n
            for vertex in product(*[(i, i + 1) for i in idx]):
                t = tuple(F(i, n) for i in vertex)
                sub = (
                    (F(sum(i * i for i in vertex), n * n) - r2) * slope
                    if lo < r2 * n * n
                    else F(0)
                )
                key = t, F(1, n), sub
                assert self.seen[key] is True
                used.add(key)
        # Independent enumeration using only the dyadic ancestors, even
        # for boxes that meet the requested radius just at their top corner.
        size = max(64, max(self.cells))
        far = ceil(size * size * r2)
        hits = 0
        for a, b, c in combinations_with_replacement(range(size), 3):
            if (a + 1) ** 2 + (b + 1) ** 2 + (c + 1) ** 2 < far:
                continue
            hits += 1
            assert (
                sum(
                    ((c * n // size, b * n // size, a * n // size), n) in self.leaves
                    for n in self.cells
                )
                == 1
            )
        counts = (
            len(self.leaves),
            len(self.seen),
            sum(self.seen.values()),
            len(used),
            len({t for t, _, _ in used}),
            size,
            hits,
        )
        print("  boxes, attempted, passed, used, phases, grid, covered", *counts)
        return counts

    def cover(self, r2, slope):
        start = monotonic()
        assert r2 > 0 and slope >= 0
        self.box((0, 0, 0), 1, r2, slope)
        assert self.cells and self.margin > 0
        print(
            "  cover r^2 >=",
            r2,
            "slope",
            slope,
            "boxes by denominator",
            sorted(self.cells.items()),
            "certified node tests",
            sum(self.seen.values()),
            "min margin",
            self.margin / SCALE,
            "seconds",
            round(monotonic() - start, 2),
            flush=True,
        )

        return self.audit(r2, slope)

    def point(self, phase, lift=0):
        assert lift in (0, 2, 4)
        t = tuple(map(F, phase))
        A, C = self.assemble(t)
        A[np.diag_indices(N)] -= self.err
        if lift:
            # Only used at isolated axial points. A rank <= lift positive
            # addition proves an upper bound on the negative index.
            V = np.linalg.eigh((A + 1j * C) / SCALE)[1][:, :lift]
            X, Y = (np.rint(T * B).astype(np.int64) for T in [V.real, V.imag])
            assert all(
                T.shape == (N, lift) and -B <= int(T.min()) <= int(T.max()) <= B
                for T in (X, Y)
            )
            # At most eight products of size B^2 per real or imag entry.
            assert 2**61 + 2**55 + 8 * B * B < 2**62
            A += gram(X, X) + gram(Y, Y)
            W = gram(X, Y)
            C += W.T - W
        margin = check(A, C)
        assert margin is not None, (t, lift)
        print(
            "  point",
            t,
            "negative index <=",
            lift,
            "margin >=",
            margin / SCALE,
        )
