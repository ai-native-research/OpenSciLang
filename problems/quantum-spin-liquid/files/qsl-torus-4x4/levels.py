"""Fixed-point spectrum, exact multiplets and a defective bond.
dainuofei, CC BY 4.0.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise
from types import SimpleNamespace

import numpy as np
from positive import positive, rank_term
from scipy.sparse.linalg import eigsh
from sectors import DIM, N, h4, lift, sites, swap
from witness import B, Witness, down, rounded, sqrt_up, trial, up

GS = (F(0), F(1, 2), F(11, 20))
# One rational cut between the 12th and 13th distinct energies of each model.
CUTS = {
    True: dict(zip(GS, map(F, ["-7.66", "-6.94", "-7.11"]))),
    False: dict(zip(GS, map(F, ["-7.10", "-6.28", "-6.257"]))),
}


def expand(w):
    q = w.block.Q.tocoo()
    v = np.zeros(DIM, dtype=object)
    v[q.row] = q.data.astype(object) * w.v[q.col]
    assert v @ v == w.norm
    return v


@dataclass
class Level:
    w: Witness
    rho: F
    err: F
    eta: F
    spin: int

    @property
    def key(self):
        return self.w.block.label

    @property
    def mult(self):
        return self.w.block.copies


def hypercube(order):
    """Permute the four Gray-code bits of a site."""

    def bits(x):
        return x ^ (x >> 1)

    p = []
    for i in range(N):
        word = bits(i % 4) + 4 * bits(i // 4)
        out = sum(((word >> j) & 1) << k for k, j in enumerate(order))
        # The 2-bit Gray map is its own inverse.
        p.append(bits(out % 4) + 4 * bits(out // 4))
    return p


def hidden(square, x, y):
    """Representatives in two distinct sectors have nonzero overlap after P."""
    a, b = expand(x.w), expand(y.w)
    assert x.spin == y.spin and max(x.eta, y.eta) < F(1, 10**18)
    order = (0, 2, 1, 3)
    p = hypercube(order)
    assert sorted(tuple(sorted((p[i], p[j]))) for i, j in square.nn) == square.nn
    lost = sum(tuple(sorted((p[i], p[j]))) not in square.nnn for i, j in square.nnn)
    assert lost == 16
    dot = a @ b[lift(p)]
    r2 = F(dot**2, x.w.norm * y.w.norm)
    assert r2 > F(1, 10)
    print(
        "hidden",
        x.key,
        y.key,
        "bits",
        "".join(map(str, order)),
        "changed diagonals",
        lost,
        "trial overlap^2 >=",
        down(r2, 8),
    )


def momentum(levels):
    """Check actual quarter-period phases, using Gaussian integers."""
    tx = np.argsort(lift(sites(lambda x, y: (x + 1, y))))
    ty = np.argsort(lift(sites(lambda x, y: (x, y + 1))))
    for e in levels:
        rx, ry, _, _ = e.key.split("/")
        v = expand(e.w)
        re, im = v, np.zeros(DIM, dtype=object)
        size = e.w.norm
        for n, op in [(rx[0], tx), (ry[0], ty)]:
            if n == "1":
                # (I - i T) maps the standing wave to T eigenvalue +i.
                re, im = re + im[op], im - re[op]
                size *= 2
        assert re @ re + im @ im == size
        for n, op in [(rx[0], tx), (ry[0], ty)]:
            a, b = {"0": (re, im), "1": (-im, re), "2": (-re, -im)}[n]
            assert np.array_equal(re[op], a) and np.array_equal(im[op], b)


def spectrum(square, g):
    t = CUTS[square.periodic][g]
    levels = []
    margins = []
    for block in square.blocks.values():
        e, V = block.eigen(1, g, count=14)
        vectors = [v for value, v in zip(e, V.T) if value < float(t)]
        margins.append(positive(block, 1, g, t, rank_term(block, vectors)))
        rows = []
        for vec in vectors:
            w = trial(block, 1, g, vec)
            rho = w.ray(1, g)
            err = sqrt_up(w.variance(1, g))
            assert err < F(1, 10**22) and rho + err < t
            rows.append((w, rho, err))
        # Distinct residual intervals supply as many eigenvalues as the rank
        # bound allows. This isolates every printed level within this block.
        for w, rho, err in rows:
            dist = min([t - rho] + [abs(r - rho) - e0 for w0, r, e0 in rows if w0 is not w])
            assert dist > err
            eta = err / dist
            assert eta < F(1, 10**18)
            levels.append(Level(w, rho, err, eta, w.identify(eta)))
    levels.sort(key=lambda x: x.rho)
    groups = []
    for x in levels:
        if not groups or max(y.rho + y.err for y in groups[-1]) < x.rho - x.err:
            groups.append([x])
        else:
            assert square.periodic and g == 0
            hidden(square, groups[-1][0], x)
            groups[-1].append(x)
    if square.periodic:
        momentum(levels)
    for left, right in pairwise(groups):
        assert max(x.rho + x.err for x in left) < min(y.rho - y.err for y in right)
    for group in groups:
        group.sort(key=lambda x: x.key)
    assert len(groups) == 12 and groups[0][0].spin == 0
    assert sum(v.mult for v in groups[0]) == 1
    if square.periodic and g == 0:
        # The lowest singlets in these two sectors coincide even after +S^2/2.
        assert {x.key for x in groups[6]} == {B, "0+/2-/0/+"}
        assert all(x.spin == 0 for x in groups[6])
        assert not any(x.key in (B, "0+/2-/0/+") for r in groups[:6] for x in r)
    assert max(x.err for x in levels) < F(1, 10**23)
    assert max(x.eta for x in levels) < F(1, 10**20)
    print(
        "periodic" if square.periodic else "open",
        rounded(g, 2),
        "cut",
        t,
        "Gram surplus",
        min(margins),
        "distinct",
        len(groups),
        "M=0",
        sum(x.mult for x in levels),
        "all",
        sum(x.mult * (2 * x.spin + 1) for x in levels),
        "max residual <=",
        up(max(x.err for x in levels), 28),
        "max sin <=",
        up(max(x.eta for x in levels), 28),
    )
    return groups


def defect(square, g, groups):
    """Add B_01 twice overall. Certify the new ground state without symmetry."""
    assert square.periodic
    edges = square.nn + [(0, 1)]
    assert len(edges) == 33 and len(set(edges)) == 32 and edges.count((0, 1)) == 2
    h = h4(edges)
    rng = np.random.default_rng(106)
    _, V = eigsh(
        (h + float(g) * square.J) * 0.25, k=1, which="SA", tol=0, v0=rng.standard_normal(DIM)
    )
    assert np.isfinite(V).all() and np.max(np.abs(V)) <= 1
    v = np.rint(V[:, 0] * 2**52).astype(np.int64)
    block = SimpleNamespace(d=np.ones(DIM, dtype=np.int64))
    w = Witness(block, tuple(x.astype(object) for x in (v, h @ v, square.J @ v, square.S @ v)))
    rho, var = w.ray(1, g), w.variance(1, g)
    assert var < F(1, 10**24)
    # Restrict to the complement of the original ground ray. The second
    # multiplet in M=0 is simple. A rank-one test gives lambda_2(H') > cut.
    cut = F(up(rho, 3)) + F(1, 100)
    assert sum(x.mult for x in groups[1]) == 1
    x, y = groups[1][0], groups[2][0]
    a, b = x.rho - x.err, y.rho - y.err
    u = expand(x.w)
    p = (1 + F(u @ u[swap(0, 1)], x.w.norm)) / 2 - x.eta
    d = b - cut - F(3, 4)
    assert d > 0 and 0 < p < 1 and b > a
    test = (b - a) * ((1 - p) / d + p / (d + 1))
    assert test < 1 and cut > rho
    err = var / (cut - rho)
    assert w.identify(sqrt_up(var) / (cut - rho)) == 0
    ground = groups[0][0]
    assert rho < ground.rho - ground.err
    result = rounded(rho, 15, err)
    delta = rounded(rho - ground.rho, 15, err + ground.err)
    print(
        "duplicate (0,1) 33+32 g",
        rounded(g, 2),
        "E0",
        result,
        "change",
        delta,
        "residual <=",
        up(sqrt_up(var), 16),
        "second >",
        cut,
        "test <=",
        up(test, 6),
    )
    return result, delta
