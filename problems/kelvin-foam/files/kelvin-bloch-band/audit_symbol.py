"""Alternative symbol tests. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
Adapted and extended from this draft's internal review.
A second cover certificate. Input preparation and the certified rational
patch bounds are shared. The primary mesh serves as a comparison target.
Generate incidence from transformed seeds without nearest-image operations.
Collect the pressure response around a chamber at home and then square.
Use 26+26-bit directly rounded harmonics, alternate midpoint gauge, reverse
Cholesky, 24-bit integer factors, Frobenius norm of the shifted residual,
and a sorted finest-scale covering check in place of manuscript recursion.
Use the README wrapper to set the import path under -I -B. Output is stdout only.
"""

import contextlib
import io
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from math import ceil, isqrt, lcm
from pathlib import Path

import numpy as np
import patch
from flint import arb as R
from flint import ctx
from verify_band import prepare

assert __debug__ and ctx.threads == 1
ctx.prec = 224
L = 2000
N = 296
P = 1 << 30


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def code(a):
    # Label change between two symbolic encodings, not a metric conversion.
    keys = {0: 0, 293: 29, 408: 39, 500: 50, 640: 62, 653: 63}

    def cvt(x):
        _, z = divmod(x, L)
        ids = {
            100 * q + sign * i
            for q in (0, 1, 2)
            for sign in (1, -1)
            for j, i in keys.items()
            if z == 1000 * q + sign * j
        }
        (y,) = ids
        return y

    return tuple(cvt(x) for x in a)


def deck(a):
    return tuple(x // L for x in a)


def sets(d):
    sites = [
        (0, 0, 0),
        (1000, 1000, 1000),
        (500, 0, 1000),
        (1500, 0, 1000),
        (1000, 500, 0),
        (1000, 1500, 0),
        (0, 1000, 500),
        (0, 1000, 1500),
    ]
    A, S, U, D = (0, 293, 640), (0, 0, 653), (408, 408, 408), (0, 500, 1000)
    seeds = [
        ([(640, 0, 293), S, U, A], [sites[0], sites[2]]),
        ([(500, 500, 500), D, U, A], [sites[2], sites[6]]),
        ([(0, 0, 1000), D, S, A], [(-500, 0, 1000), sites[2]]),
    ]
    original = {tuple(map(tuple, key)): (f, list(v)) for key, (f, v) in d["patches"]}
    links = {
        (tuple(map(tuple, key)), side): (tuple(map(tuple, q)), bool(rev))
        for (key, side), (q, rev) in d["oriented_links"]
    }
    assert len(original) == 120 and len(links) == 480
    records = {}
    labels = defaultdict(set)
    center = {}
    for perm in permutations((0, 1, 2)):
        shift = 0 if (perm[1] - perm[0]) % 3 == 1 else 1000
        for signs in product([-1, 1], repeat=3):

            def op(x, shift=shift, perm=perm, signs=signs):
                return tuple(shift + sign * x[k] for k, sign in zip(perm, signs))

            for f, (pts, near) in enumerate(seeds):
                X = list(map(op, pts))
                Y = list(map(op, near))
                key = tuple(map(code, X))
                chambers = sorted(
                    (sites.index(tuple(i % L for i in x)), deck(x)) for x in Y
                )
                (a, c), (b, h) = chambers
                assert original[key] == (f, [a, b])
                sides = []
                for t, (i, j) in enumerate(
                    [(0, 1), (0, 2), (1, 3), (2, 3) if f == 2 else (3, 2)]
                ):
                    e = key[i], key[j]
                    assert links[key, t] == (e, i > j)
                    step = deck(X[i])
                    xy = sub(add(X[i], X[j]), tuple(2 * L * q for q in step))
                    assert center.setdefault(e, xy) == xy
                    labels[e].update([a, b])
                    sides.append((e, sub(step, deck(X[0]))))
                w = (f, a, b, sides, sub(c, deck(X[0])), sub(h, deck(X[0])))
                assert records.setdefault(key, w) == w
    assert set(records) == set(original)
    idx = {}
    rho = []
    for key in sorted(labels):
        for k in sorted(labels[key])[:-1]:
            idx[key, k] = len(rho)
            rho.append(center[key])
    assert len(rho) == N and Counter(map(len, labels.values())) == {2: 72, 3: 112}
    forms = []
    graph = defaultdict(set)
    for f, a, b, sides, c, h in records.values():
        graph[a].add((b, sub(h, c)))
        graph[b].add((a, sub(c, h)))
        edges = []
        for k, g in sides:
            for u, v in [(a, c), (b, h)]:
                assert center.setdefault((k, u), sub(v, g)) == sub(v, g)
            edges.append(
                [(idx[k, j], s, g) for j, s in ((a, 1), (b, -1)) if j != max(labels[k])]
            )
        forms.append((f, edges, [(a, 1, c), (b, -1, h)]))
    # Eliminate a spanning tree, look for actual fundamental cycles.
    pot = {0: (0, 0, 0)}
    while len(pot) < 8:
        x = next(((i, j, g) for i in pot for j, g in graph[i] if j not in pot), None)
        i, j, g = x
        pot[j] = add(pot[i], g)
    cycles = {sub(add(pot[i], g), pot[j]) for i, row in graph.items() for j, g in row}
    assert set(permutations((0, 0, 1))) <= cycles
    print(
        "lift",
        len(forms),
        "directed links",
        len(links),
        "edge gauges",
        len(rho),
        "cycle shifts",
        len(cycles),
    )
    return forms, rho, idx, labels, sites


def blocks(forms, S):
    vals = [[[int(x * P) for x in row] for row in s] for s in S]
    assert all(P * x == int(P * x) for s in S for row in s for x in row)
    K = defaultdict(int)
    resp = [defaultdict(int) for _ in range(8)]
    cost = Counter()
    for f, tr, ps in forms:
        A = vals[f]
        # Written in a home pressure cell: W* x uses h(edge) - h(cell).
        for a, sg, p in ps:
            cost[a] -= A[4][4]
            for i, row in enumerate(tr):
                for idx, sign, t in row:
                    resp[a][idx, sub(t, p)] += sg * sign * A[4][i]
        for i, row in enumerate(tr):
            for j, col in enumerate(tr):
                for ia, sa, g in row:
                    for ib, sb, h in col:
                        K[ia, ib, sub(h, g)] += sa * sb * A[i][j]
    D = 2 * max(cost.values())
    H = defaultdict(int, {key: D * x for key, x in K.items()})
    for w in resp:
        for (i, g), x in w.items():
            for (j, h), y in w.items():
                H[i, j, sub(h, g)] += x * y
    return {ij: x for ij, x in H.items() if x}, P * D


def projector(pack, sgn, sector):
    # Operators on oriented trace differences. Here we assemble the
    # character projector directly, with no squared penalties.
    _, _, idx, labels, sites = pack

    def transform(perm, signs, b):
        def act(x, m):
            return tuple((b * (m // 2) + s * x[k]) % m for k, s in zip(perm, signs))

        cells = [sites.index(act(x, L)) for x in sites]
        T = np.zeros((N, N), dtype=np.int64)
        for (edge, k), i in idx.items():
            other = tuple(act(x, 200) for x in edge)
            assert {cells[j] for j in labels[edge]} == labels[other]
            for j, c in ((k, 1), (max(labels[edge]), -1)):
                if (other, cells[j]) in idx:
                    T[i, idx[other, cells[j]]] += c
        return T

    identity = (0, 1, 2)
    if sector is None:
        return np.eye(N, dtype=np.int64) + sgn * transform(identity, (-1, -1, -1), 0), 2
    assert sgn == 1 and sector in ("xyz+", "xy")
    P0 = np.zeros((N, N), dtype=np.int64)
    for signs in product((-1, 1), repeat=3):
        chi = 1 if sector == "xyz+" else signs[0] * signs[1]
        P0 += chi * transform(identity, signs, 0)
        if sector == "xy":
            P0 += chi * transform((1, 0, 2), signs, 1)
    return P0, 8 if sector == "xyz+" else 16


def inertia(pack, S, sgn, ph, sector):
    # Include all eight pressures when present, also for inversion.
    # Multiplying all rows by a common positive integer clears denominators.
    proj, order = projector(pack, sgn, sector)
    n = N + (8 if ph else 0)
    M0 = np.zeros((n, n), dtype=object)
    D = lcm(P, ph.numerator if ph else 1)
    for f, tr, ps in pack[0]:
        rows = tr + ([[(i + N, z, h) for i, z, h in ps]] if ph else [])
        for a, u in enumerate(rows):
            for b, v in enumerate(rows):
                x = D * S[f][a][b]
                assert x.denominator == 1
                for i, c, _ in u:
                    for j, d, _ in v:
                        M0[i, j] += x.numerator * c * d
    if ph:
        assert (D / ph).denominator == 1
        for i in range(N, n):
            M0[i, i] -= int(D / ph)
    assert np.array_equal(M0, M0.T)
    # P0^2 = order P0. Its trace gives the exact dimension, without
    # requiring this projector to be orthogonal in the stored coordinates.
    K = np.eye(n, dtype=np.int64) * order
    K[:N, :N] = proj
    assert -16 <= int(K.min()) <= int(K.max()) <= 16 and n <= 304
    assert np.array_equal(K @ K, order * K)
    count, rem = divmod(int(K.trace()), order)
    assert rem == 0 and count > 0
    # Floating-point orthonormalization only chooses candidate vectors.
    X = np.linalg.svd(K.astype(float))[0][:, :count]
    Y = np.linalg.eigh(X.T @ np.array(M0, dtype=float) @ X / D)[1]
    W = np.array(
        [[round(t * 2**30 / order) for t in row] for row in (X @ Y).tolist()],
        dtype=object,
    )
    V = K.astype(object) @ W
    assert all(type(x) is int for x in V.flat)
    Z = V.T @ M0 @ V
    assert np.array_equal(Z, Z.T) and all(type(x) is int for x in Z.flat)
    gap = min(2 * abs(Z[i, i]) - sum(map(abs, Z[i])) for i in range(count))
    # Strict dominance proves nonsingularity, hence V spans the image.
    # Scaling off-diagonals continuously to zero preserves the signs.
    assert gap > 0
    neg = sum(Z[i, i] < 0 for i in range(count))
    pcount = n - N
    assert neg == pcount + (3 if sgn < 0 else 0)
    print(
        "direct Gamma",
        sgn,
        sector or "all",
        "traces, pressures, negatives",
        count - pcount,
        pcount,
        neg,
        "dominance",
        float(Q(gap, D * 2**60)),
    )


Q0 = 1 << 26
T0 = Q0**2
Z0 = 1 << 24


@lru_cache(None)
def turn(k, den):
    # radial nodes use rational k/den, possibly den=3
    x = R(k) * R.pi() / den
    out = []
    for f in (x.cos(), x.sin()):
        j = round(float(f) * Q0)
        assert abs(f * Q0 - j) < R(".51") and abs(j) <= Q0
        out.append(j)
    return out


def gram(a, b):
    # Integer contraction in column blocks, exploit reverse factor order.
    y = np.zeros((N, N), dtype=np.int64)
    for start in range(0, N, 48):
        kr = slice(start, min(start + 48, N))
        y[start:, start:] += np.einsum(
            "ac,bc->ab", a[start:, kr], b[start:, kr], optimize=False, dtype=np.int64
        )
    return y


def residual(a, b):
    # Propose a factor after reversing the ordering; use Frobenius norm,
    # no diagonal-dominance test. Integer entries of target <= 2^59.
    a, b = a[::-1, ::-1], b[::-1, ::-1]
    assert np.array_equal(a, a.T) and np.array_equal(b, -b.T)
    shift = 1 << 37
    E = a.copy()
    E[np.diag_indices(N)] -= shift
    try:
        L = np.linalg.cholesky((E + 1j * b) / T0)
    except np.linalg.LinAlgError:
        return None
    assert np.max(abs(L)) < 8.0
    u, v = [np.rint(h * Z0).astype(np.int64) for h in (L.real, L.imag)]
    assert all(
        -(2**27) < int(x.min()) <= int(x.max()) < 2**27 and not np.any(np.triu(x, 1))
        for x in (u, v)
    )
    # Single products <2^54, one 296-term sum of two products could
    # exceed 2^63, first check using a divided sum per row.
    q = u * u + v * v
    assert int(((q >> 2) + 1).sum(axis=1).max()) < 2**53
    # All partial dot products with absolute values <2^55. Shift to 2^52.
    r = E - 16 * (gram(u, u) + gram(v, v))
    m = gram(v, u)
    s = b - 16 * (m - m.T)
    # Frobenius error rounded upward entrywise in units 2^17.
    K = 1 << 17
    rb, sb = [(np.abs(d) + (K - 1)) >> 17 for d in (r, s)]
    assert 2 * N * N * max(int(rb.max()), int(sb.max())) ** 2 < 2**62
    y = int((rb * rb + sb * sb).sum())
    if y * K * K >= shift * shift:
        return None
    return (shift - K * (isqrt(y) + 1)) / T0


class Audit:
    def __init__(self, H, den, rho):
        self.H, self.den = H, den
        freq = sorted({h for i, j, h in H})
        ids = {h: i for i, h in enumerate(freq)}
        self.freq = np.array(freq, dtype=np.int64)
        metadata = []
        mag = [0] * N
        guards = [0] * N
        weight = [0] * N
        for (i, j, h), z in H.items():
            m = round(Q(z * Q0, den))
            assert 2 * abs(m * den - z * Q0) <= den
            mag[i] += abs(m) * Q0
            # |Delta phase|<.51*sqrt(2)/Q0 < 3/(4Q0).
            guards[i] += Q0 // 2 + (3 * abs(m) + 3) // 4
            v = [2 * L * a + b - c for a, b, c in zip(h, rho[j], rho[i])]
            weight[i] += abs(z) * sum(x * x for x in v)
            metadata.append((N * i + j, m, ids[h]))
        assert max(mag) < 2**58 and max(guards) < 1 << 42 and R.pi() ** 2 < R(79) / 8
        self.idx, self.coef, self.sel = np.array(metadata, dtype=np.int64).T.copy()
        self.err = np.array(guards, dtype=np.int64)
        self.loss = [Q(79 * u, 64 * den * (2 * L) ** 2) for u in weight]
        self.status = {}
        self.start = time.monotonic()
        self.worst = 1.0
        self.accept = Counter()
        self.offsets = {}
        self.points = set()
        self.used = set()

    def mat(self, t, n):
        phases = np.array(
            [turn(int(k), n) for k in (self.freq @ t) % (2 * n)], dtype=np.int64
        )
        z = self.coef[:, None] * phases[self.sel]
        # No two entries with the same index are dropped.
        A = np.zeros((N * N, 2), dtype=np.int64)
        np.add.at(A, self.idx, z)
        return [np.ascontiguousarray(x.reshape(N, N)) for x in A.T]

    def test(self, x, n, small, rad, price, point=False, lift=0):
        key = x, n, small, lift
        if key not in self.status:
            if point:
                h = Q(0)
            else:
                h = Q(1, n) ** 2
            if n not in self.offsets:
                self.offsets[n] = np.array(
                    [ceil(T0 * h * t) for t in self.loss], dtype=np.int64
                )
            d = 0 if not small else ceil(price * T0 * (h * sum(a * a for a in x) - rad))
            assert abs(d) < 2**55 and int(self.offsets[n].max()) < 2**54
            a, b = self.mat(x, n)
            a[np.diag_indices(N)] -= self.err + self.offsets[n] + d
            if lift:
                assert point and lift in (2, 4)
                assert 2**58 + 2**42 + 2**54 + 2**55 + 8 * Q0 * Q0 < 2**59
                V = np.linalg.eigh((a + 1j * b) / T0)[1][:, :lift]
                X, Y = [np.rint(t * Q0).astype(np.int64) for t in (V.real, V.imag)]
                assert all(
                    t.shape == (N, lift) and -Q0 <= int(t.min()) <= int(t.max()) <= Q0
                    for t in (X, Y)
                )
                a += X @ X.T + Y @ Y.T
                b += Y @ X.T - X @ Y.T
            assert all(-(2**59) < int(t.min()) <= int(t.max()) < 2**59 for t in (a, b))
            margin = residual(a, b)
            self.status[key] = margin is not None
            if margin is not None:
                self.worst = min(self.worst, margin)
                self.points.add(tuple(Q(t, n) for t in x))
        return self.status[key]

    def control(self, t):
        a, b = self.mat(t, 1)
        assert not b.any()
        test = np.linalg.eigh(a / T0)[1][:, 0]
        x = [round(v * 10**5) for v in test.tolist()]
        numerator = sum(
            z * x[i] * x[j] * (-1) ** (sum(k * g for k, g in zip(h, t)) % 2)
            for (i, j, h), z in self.H.items()
        )
        assert numerator < 0
        print("independent negative", t, numerator / (self.den * sum(u * u for u in x)))

    def cover(self, rad, price):
        # Every finest ordered cube reaching the sphere or the exterior
        # is accounted for. Work from the finest indices to candidate parents.
        finest = 128 if rad <= Q(".27") ** 2 else 64
        required = [
            tuple(reversed(p))
            for p in combinations_with_replacement(range(finest), 3)
            if sum((x + 1) ** 2 for x in p) * rad.denominator
            >= rad.numerator * finest**2
        ]
        assert (
            len(list(combinations_with_replacement(range(finest), 3)))
            == finest * (finest + 1) * (finest + 2) // 6
        )
        todo = set(required)
        for n in (4, 8, 16, 32, 64, 128):
            if n > finest:
                break
            scale = finest // n
            groups = defaultdict(set)
            for x in todo:
                groups[tuple(i // scale for i in x)].add(x)
            for p, group in sorted(groups.items()):
                small = sum(i * i for i in p) < n * n * rad
                nodes = [
                    tuple(x + y for x, y in zip(p, e))
                    for e in product(range(2), repeat=3)
                ]
                if all(self.test(x, n, small, rad, price) for x in nodes):
                    todo -= group
                    self.used.update((x, n, small, False) for x in nodes)
                    self.accept[n] += 1
            if not todo:
                break
        print(
            "cover r2",
            float(rad),
            "required",
            len(required),
            "not covered",
            len(todo),
            "accepted",
            sorted(self.accept.items()),
            "tried/pass/used/unique pass",
            len(self.status),
            sum(self.status.values()),
            len(self.used),
            len(self.points),
            "worst",
            self.worst,
            "loss",
            float(max(self.loss)),
            "err",
            int(max(self.err)) / T0,
            "seconds",
            round(time.monotonic() - self.start, 1),
            flush=True,
        )
        assert all(self.status[k] for k in self.used)
        assert self.worst > 0 and not todo, sorted(todo)[:8]


def quiet(fn, *args):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*args)


def main():
    if len(sys.argv) not in (2, 3) or (
        len(sys.argv) == 3 and sys.argv[-1] != "--points"
    ):
        raise SystemExit("usage: audit_symbol.py ROOT [--points]")
    args, mesh = quiet(prepare, Path(sys.argv[1]))
    pack = sets(args[0])
    forms, rho, idx, _, _ = pack
    assert mesh.idx == idx
    for a, l, sgn, p, sector in [
        (".60", "1.25", 1, ".36", None),
        (".53", "1.16", -1, ".36", None),
        (".73", ".71", 1, ".30", None),
        (".73", "1.25", 1, ".36", "xyz+"),
        (".73", ".78", 1, None, "xy"),
        (".66", ".735", -1, ".22", None),
    ]:
        data = quiet(patch.local, *args, Q(a), Q(".46"), Q(".025"), Q(".12"))
        S = quiet(patch.compress, data, Q(l), None)
        inertia(pack, S, sgn, Q(p) if p else None, sector)
    data = quiet(patch.local, *args)
    S = quiet(patch.compress, data, Q("3.12"), None)
    for sign in (1, -1):
        inertia(pack, S, sign, Q(1), None)

    def load(l, P):
        S = quiet(patch.compress, data, Q(l), P)
        H, den = blocks(forms, S)
        assert (H, den) == quiet(mesh.polynomial, S) and len(H) == 73840
        return Audit(H, den, rho)

    count = 0
    for n, q in [(1, ".87"), (3, ".41")]:
        for k in range(1, 4):
            a = load(Q(q) * k, 12)
            t = (1 if n == 1 else 2,) * k + (0,) * (3 - k)
            assert a.test(t, n, False, 0, 0, point=True)
            print("point", t, n, a.worst)
            count += 1
    load("1", 12).control((1, 0, 0))
    count += 1
    for m, l, p, ranks in [
        (2, "1.75", 12, [None, 0]),
        (2, "2.35", 12, [4]),
        (3, ".816", 12, [2, 0, 0]),
        (4, ".426", 12, [2, 0, 0]),
        (5, ".266", 12, [2, 0, 0]),
        (6, ".186", 12, [2, 0, 0]),
        (7, ".131", "4.7", [None, 0, 0]),
        (8, ".09945", "4.7", [None, 0, 0]),
        (5, ".115", 12, [0]),
        (6, ".084", 12, [0]),
        (10, ".070", "4.7", [None, None, 0]),
        (12, ".049", "4.7", [None, None, 0]),
    ]:
        a = load(l, Q(p))
        count += 1
        for k, r in enumerate(ranks, 1):
            if r is None:
                continue
            t = (2,) * k + (0,) * (3 - k)
            assert a.test(t, m, False, 0, 0, point=True, lift=r)
            print("point", t, m, "lift", r, "worst", a.worst)
    if "--points" in sys.argv:
        print("PASS: Gamma, isolated points")
        return
    bands = [
        (".27", ".043", ".075"),
        (".30", ".059", ".075"),
        (".36", ".092", ".070"),
        (".47", ".168", ".067"),
        (".65", ".340", ".060"),
        (".93", ".680", ".050"),
        ("1.31", "1.15", ".040"),
    ]
    for r, l, p in bands:
        a = load(l, 6)
        if count == 19:
            a.control((0, 0, 0))
        a.cover(Q(r) ** 2, Q(p))
        count += 1

    print(
        "Laurent arrays compared entrywise",
        count,
        "integer coefficients",
        count * 73840,
    )
    print("PASS: alternative assembly, Gamma, points and continuous cover")


if __name__ == "__main__":
    main()
