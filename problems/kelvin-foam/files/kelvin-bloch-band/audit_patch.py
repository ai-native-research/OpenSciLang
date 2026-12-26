"""Alternative assembly. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
Adapted from the internal review. No output files.
Compare exact assembly with the primary lower triangle, using local CR
interpolation through three midpoints, an independently indexed grid, and
dense constrained minimization after adding back the rank one term.
Reuses certified input data, budgets, and rational roundings.
"""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from pathlib import Path

import numpy as np
import patch
from flint import arb as R
from flint import ctx
from verify_band import prepare

ctx.prec = 224
assert __debug__ and ctx.threads == 1
M = 1240
S = 1 << 42
CR = F(1893, 10000)
dens = list(map(F, (".23", ".23", "0")))
radii = [((0, 0), (0, 19), (19, 19)), ((19, 0), (19, 19), (0, 19)), ((19, 0), (19, 19))]
branches = [
    (None, "a", "12", "b"),
    (None, None, "24", "2"),
    (None, None, "flat24", "flat12"),
]


def arb(x):
    return R(x.numerator) / x.denominator


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def flip(a):
    return a[1], -a[0]


def ceilroot(x):
    k = isqrt((x * (1 << 120)).numerator // (x * (1 << 120)).denominator)
    assert F(k, 1 << 60) ** 2 <= x < F(k + 1, 1 << 60) ** 2
    return F(k + 1, 1 << 60)


def corner(g, h):
    K = max(g, h) * CR**2
    U = 2 * (K + ceilroot(g * K))
    return 4 * K + 4 * ceilroot(g * U) + 2 * ceilroot(h * U)


def caps_test(caps):
    result = {}
    for f, j in [(f, j) for f, row in enumerate(caps) for j in range(len(row))]:
        a = caps[f][j][0]
        g, m = patch.bulk(f, a)
        result[f, j] = g, m
        if f == 2:
            assert g == m == 0
            continue
        a = arb(a)
        b = R(85) / 1000
        # Direct primitive of r^(p-1) and 2R log(R/r).
        p = R(32) / 25
        z = R(127) / 125
        I = a**p / p
        L = I * (
            (b * b * ((b / a).log() - R(1) / 2) + a * a / 2) / (b * b - a * a) + 1 / p
        )
        w = arb(dens[f]) ** 2 * z * 5 / 4
        x = 9 * w * L * z * z
        y = w * (R(9) / 4) * I / (b * b - a * a)
        assert 0 < arb(g) - x < R("1e-17") and 0 < arb(m) - y < R("1e-17")
    return result


def elements(args):
    d, ref, caps, rows, _ = args
    prices = caps_test(caps)
    nodes = list(map(F, d["knots"]))
    side = {(s, k): (m, F(cost, S)) for s, k, m, cost in rows}
    used = set()

    def pt(p):
        return tuple(nodes[i] for i in p)

    def mid(e):
        return tuple((x + y) / 2 for x, y in zip(*map(pt, e)))

    # Grid built separately: no v.triangles or side or endpoint calls.
    grid = {}
    brd = {}
    for j in range(20):
        for i in range(20):
            y, dy = (j + 1, -1) if {i, j} == {0, 19} else (j, 1)
            u, v0, w, z = (i, y), (i + 1, y), (i, y + dy), (i + 1, y + dy)
            grid[i, j] = [(v0, z, u), (w, u, z)]
        for k, uv in enumerate(
            (
                ((j, 0), (j + 1, 0)),
                ((0, j), (0, j + 1)),
                ((20, j), (20, j + 1)),
                ((j, 20), (j + 1, 20)),
            )
        ):
            brd[uv] = (k, j)
    freq = Counter(
        tuple(sorted(e))
        for pair in grid.values()
        for tri in pair
        for e in combinations(tri, 2)
    )
    index = {e: l for l, e in enumerate(sorted(e for e, n in freq.items() if n == 2))}
    assert index == ref[2] and len(index) == 1160
    index.update({e: 1160 + 20 * j + k for e, (j, k) in brd.items()})
    assert set(index) == set(freq) and len(index) == M
    volume = [[F(0)] * 3 for _ in range(3)]
    basis = []
    for (f, i, j), (_, lo, hi, metrics) in d["cells"]:
        low = list(map(F, lo))
        act = [k for k, x in enumerate(low) if x <= F(17, 200)]
        assert len(act) <= 1
        tip = (i, j) in radii[f]
        g = ring = old = F(0)
        if act:
            (k,) = act
            old = caps[f][k][3]
            g, ring = prices[f, k]
            if tip:
                assert F(hi[k]) < caps[f][k][0] < F(".007")
                ring = old = F(0)
        else:
            assert not tip
        for tri, ((a, b, c), l, r, s) in zip(grid[i, j], metrics, strict=True):
            a, b, c, l, r, s = map(F, (a, b, c, l, r, s))

            def inverse(xy, a=a, b=b, c=c):
                u, t = xy
                return (u / a, (t - b * u / a) / c)

            def dual(xy, a=a, b=b, c=c):
                u, t = xy
                return a * u + b * t, c * t

            def norm2(x, inverse=inverse):
                y = inverse(x)
                return dot(y, y)

            edge = sorted(tuple(sorted(e)) for e in combinations(tri, 2))
            ids = [index[e] for e in edge]
            p = list(map(mid, edge))
            grad = []
            for z in p:
                x, y = [e for e in p if e != z]
                n = flip(sub(x, y))
                h = dot(n, sub(z, y))
                grad.append(tuple(t / h for t in n))
            area = 2 * abs(h)
            assert 2 * area == (nodes[i + 1] - nodes[i]) * (nodes[j + 1] - nodes[j])
            H = max(norm2(sub(pt(x), pt(y))) for x, y in edge)
            st = [[area * l * dot(dual(x), dual(y)) for y in grad] for x in grad]
            assert all(sum(xx) == 0 for xx in st)
            _, V, _, _, hh, _, _ = map(F, d["local_bounds"][len(basis)])
            assert H == hh
            V = (V - old) * (dens[f] * 100 / 23) ** 2
            if tip:
                assert V == 0
            else:
                assert V >= 0 and V**25 * min(F(".14"), *low) ** 18 >= dens[f] ** 50
            ck = CR**2 * s * H / l
            t = CR * (1 + CR) * H / area / l
            for k, fac in enumerate(
                (r, (r + s) ** 2 / (4 * r), (s - r) ** 2 / (4 * r))
            ):
                volume[f][k] += area * fac
            curves = []
            for e in edge:
                if e not in brd:
                    continue
                bd, k = brd[e]
                name = branches[f][bd]
                if not name:
                    continue
                reverse = bd == 3 and f < 2
                if reverse:
                    k = 19 - k
                start, end = e[::-1] if reverse != (k == 19) else e
                assert (name, k) not in used
                used.add((name, k))
                ints, cost = side[name, k]
                cen = [F(x + y, 2 * S) for x, y in ints[:6]]
                rad = [F(y - x, 2 * S) for x, y in ints[:6]]
                h = t
                if k == 19 or k == 0 and name not in ("12", "flat12"):
                    assert tip and all(x % 20 == 0 for x in start)
                    (third,) = set(tri) - set(e)
                    A = max(norm2(sub(third, start)), norm2(sub(end, start))) / l
                    Y = norm2(sub(third, end)) / l
                    h = corner(A, Y)
                # Half difference of endpoint values by affine extrapolation.
                jumps = [dot(z, sub(pt(start), pt(end))) / 2 for z in grad]
                assert sorted(jumps) == [-1, 0, 1]
                u = [(int(z == e), w) for z, w in zip(edge, jumps)]
                curves.append((cen, rad, h * cost, u))
            assert len(curves) <= 1
            basis.append(
                (
                    f,
                    ids,
                    st,
                    area * s / 3,
                    area * (r + s) / 6,
                    g,
                    ring,
                    V,
                    ck,
                    t,
                    curves,
                )
            )
    assert len(basis) == 2400 and volume == ref[1] and set(side) == used
    return basis


def compare(args, basis, a, lam, price):
    lim = map(F, (".46", ".025", ".12") if a else (".19", ".007", ".22"))
    delta, eps, theta = lim
    data = patch.local(*args, a, delta, eps, theta)
    target = patch.compress(data, lam, price)
    budget = args[-1]
    K = [defaultdict(F) for _ in range(3)]
    mass = [defaultdict(F) for _ in range(3)]
    row = [defaultdict(F) for _ in range(3)]
    kap = F(0)
    n = 0
    for f, ids, st, m, q, g, ring, V, ck, t, curves in basis:
        mat = K[f]
        s = 1 - F(10624, 10**9) - g - a * (1 + F(2062, 10**9))
        debt = V / delta + ring
        rem = s - (1 + 1 / eps) * debt * ck
        for i in ids:
            mass[f][i] += m
            mat[M, i] += q
            row[f][i] += V * m
            mat[i, i] -= (1 + eps) * debt * m
        for i, j in product(range(3), repeat=2):
            mat[ids[i], ids[j]] += s * st[i][j]
        for x, r, z, b in curves:
            rem -= theta + z

            def term(i, j, x=x, t=t):
                h = i + j
                return x[h] + t * (x[i] * x[j] - x[h + 3]) / theta

            def err(i, j, x=x, t=t, r=r):
                h = i + j
                radius = (abs(x[i]) + r[i]) * (abs(x[j]) + r[j]) - abs(x[i] * x[j])
                return r[h] + t * (r[h + 3] + radius) / theta

            c = term(0, 0) - err(0, 0) - err(0, 1)
            d = term(1, 1) - err(1, 1) - err(1, 0)
            u = term(0, 1)
            for i, (pi, qi) in zip(ids, b):
                for j, (pj, qj) in zip(ids, b):
                    mat[i, j] += pi * pj * c + qi * qj * d + (pi * qj + pj * qi) * u
        assert rem > 0
        kap = max(kap, ck / rem)
    assert kap == data[-1] and data[1] == mass
    diff = 0.0
    for f, mat in enumerate(K):
        if f < 2:
            B = sum(row[f].values())
            assert 0 < budget[f] < B
            # Alternative expression for scalar pivot after minimization.
            w = (
                (1 + eps)
                * (1 - delta)
                / (delta * ((1 - delta) * B + delta * budget[f]))
            )
            for i, x in row[f].items():
                mat[M + 1, i] = x
            mat[M + 1, M + 1] = -1 / w
        y = {(i, j): z for (i, j), z in mat.items() if i >= j and z}
        assert y == {ij: z for ij, z in data[0][f].items() if z}
        n += len(y)
        # Eliminate the rank-one auxiliary exactly in algebra, then work in
        # double precision with only four constraints. Numerical cross-check.
        A = np.zeros((M + 5, M + 5))
        for (i, j), x in y.items():
            if i <= M:
                A[i, j] = A[j, i] = float(x)
        for i, m in mass[f].items():
            A[i, i] -= float(m * lam)
        if price:
            A[M, M] -= float(data[2][f][0] / price)
        if f < 2:
            r = np.array([float(row[f][i]) for i in range(M)])
            A[:M, :M] += float(w) * np.outer(r, r)
        for k in range(4):
            ix = slice(1160 + k * 20, 1180 + k * 20)
            A[M + 1 + k, ix] = A[ix, M + 1 + k] = np.diff(
                np.array(data[3], dtype=float)
            )
        rhs = np.zeros((M + 5, 5))
        rhs[M + 1 :, :4] = np.eye(4)
        rhs[:M, 4] = -A[:M, M]
        A[M, :] = 0
        A[:, M] = 0
        A[M, M] = 1
        X = np.linalg.solve(A, rhs)
        assert np.max(abs(A @ X - rhs)) < 1.0e-9
        X[M, -1] = 1
        # Evaluate minimum directly by energy, independently of multipliers.
        J = A[: M + 1, : M + 1]
        J[M, M] = -float(data[2][f][0] / price) if price else 0.0
        for i in range(M):
            J[M, i] = J[i, M] = -rhs[i, -1]
        est = X[: M + 1].T @ J @ X[: M + 1]
        est -= np.eye(5) * 2.0 ** (-18)
        diff = max(diff, np.max(abs(est - np.array(target[f], dtype=float))))
    print(
        "alpha",
        a,
        "lambda",
        lam,
        "P",
        price,
        "lower-triangle nonzero",
        n,
        "maximum Schur difference",
        diff,
    )
    assert n == 17104 and diff < 5e-10
    return data, target


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: audit_patch.py ROOT")
    args, _ = prepare(Path(sys.argv[1]))
    basis = elements(args)
    print("elements", len(basis))
    for a, l, p in [
        (".60", "1.25", None),
        (".53", "1.16", None),
        (".73", ".71", None),
        (".73", "1.25", None),
        (".73", ".78", None),
        (".66", ".735", None),
        ("0", ".09945", F("4.7")),
        ("0", ".043", 6),
        ("0", "2.61", 12),
        ("0", "3.12", None),
    ]:
        compare(args, basis, F(a), F(l), p)
    print("ASSEMBLY CHECK PASSED")
