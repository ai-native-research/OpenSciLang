"""A genuine 16-cell deformation. See gluing.md for the existence argument.
Original attachment by dainuofei, CC BY 4.0. Python 3.9+ standard library.
"""

from itertools import combinations
from math import isqrt

from a15 import (
    GROUP,
    SITES,
    D,
    W,
    act,
    add,
    build,
    c,
    cross,
    cycle,
    determinant,
    dot,
    image,
    mod4,
    mul,
    sq,
    sub,
    vsum,
)
from exact import I, U, sqrt_int

BOX = (8, 4, 4)
S = sorted(add(s, (a, 0, 0)) for a in (0, 4) for s in SITES)
assert len(S) == 16 and SITES[mod4(S[-1])] != D
AMPLITUDE = 28  # thousandths of a length unit
SHEAR = 3  # thousandths
assert 0 < AMPLITUDE < 50 and SHEAR > 0


def shift_x(s):
    m = (1 if s[0] % 8 == 0 else -1) if mod4(s) == D else 0
    return m * AMPLITUDE


def shift(s):
    return (I(shift_x(s)) / 1000, I(0), I(0))


def root(x):
    assert x.lo >= 0
    return I(isqrt(x.lo * U), isqrt(x.hi * U) + 1)


def best_distance(C, total):
    """Squared Procrustes residual from the sum of the singular values.
    total = ||X||^2 + ||Y||^2 for centered positions.
    """
    trace = sum(sq(v) for v in C)
    e2 = sum(sq(cross(x, y)) for x, y in combinations(C, 2))
    product = determinant(*C)
    assert product.lo > 0

    def poly(z):
        w = z * z - trace
        return w * w - 4 * e2 - 8 * z * product

    a = root(trace).hi
    b = 2 * a
    assert poly(I(a, a)).hi < 0 < poly(I(b, b)).lo
    for _ in range(90):
        mid = (a + b) // 2
        y = poly(I(mid, mid))
        if y.hi < 0:
            a = mid
        elif y.lo > 0:
            b = mid
        else:
            break
    assert (b - a) * 10**22 < U
    return total - 2 * I(a, b)


def shear(v):
    a, b, z = v
    return a + b * SHEAR / 1000, b, z


def shear_area(v):
    a, b, z = v
    return a, b - a * SHEAR / 1000, z


def center(x):
    y = (x.lo + x.hi) // 2
    return I(y, y)


class Data:
    def __init__(self, s, t):
        g = next(g for g in GROUP if mod4(act(g, t.p)) == mod4(s))
        self.s = s
        self.i = S.index(s)
        self.q = [add(s, image(g, d)) for d in t.r]
        self.adj = [S.index(tuple(a % b for a, b in zip(q, BOX))) for q in self.q]
        self.r = [add(sub(q, s), sub(shift(q), shift(s))) for q in self.q]
        self.x = [tuple(v.box() for v in image(g, z)) for z in t.x]
        self.triples = t.triples
        self.faces = t.faces
        self.columns = []
        for tri in t.triples:
            r = [self.r[j] for j in tri]
            dinv = 1 / determinant(*r)
            self.columns.append([mul(dinv, cross(r[j - 2], r[j - 1])) for j in range(3)])

    def vertex_key(self, t, offset=D):
        return tuple(sorted(sub(q, offset) for q in [self.s] + [self.q[j] for j in t]))

    def match(self, cells):
        for i, j in enumerate(self.adj):
            other = cells[j]
            off = sub(self.q[i], other.s)
            f = other.q.index(sub(self.s, off))
            left = [self.vertex_key(self.triples[a], off) for a in self.faces[i]]
            right = [other.vertex_key(other.triples[a]) for a in other.faces[f]]
            assert {frozenset(e) for e in cycle(left)} == {frozenset(e) for e in cycle(right)}

    def evaluate(self, w, verify=False):
        h = [(sq(r) + w[self.i] - w[j]) / 2 for r, j in zip(self.r, self.adj)]
        y = [
            vsum(mul(h[i], a) for i, a in zip(t, cols))
            for t, cols in zip(self.triples, self.columns)
        ]
        if verify:
            assert all(z.lo > 0 for z in h)
            for v, tri in zip(y, self.triples):
                assert (I(155) * 155 / 10000 - sq(v)).lo > 0
                for i, r in enumerate(self.r):
                    if i not in tri:
                        assert (h[i] - dot(r, v)).lo > 0
        V, A, plain = I(0), I(0), I(0)
        grad = [I(0)] * 16
        for face, r, j in zip(self.faces, self.r, self.adj):
            B = mul(I(1) / 2, vsum(cross(y[a], y[b]) for a, b in cycle(face)))
            if dot(B, r).hi < 0:
                B = mul(-1, B)
                face = face[::-1]
            V += dot(B, y[face[0]]) / 3
            weight = dot(B, r) / (2 * sq(r))
            grad[self.i] += weight
            grad[j] -= weight
            if verify:
                assert (weight - I(1) / 10).lo > 0
                for a, b in cycle(face):
                    assert all(
                        determinant(sub(y[b], y[a]), sub(y[k], y[a]), B).lo > 0
                        for k in face
                        if k != a and k != b
                    )
                plain += root(sq(B))
                A += root(sq(shear_area(B)))
        if not verify:
            return V - 8, grad
        n = len(y)
        y = [shear(v) for v in y]
        u = [sub(v, x) for v, x in zip(y, self.x)]
        mid = mul(I(1) / n, vsum(u))
        upper = sum(sq(sub(v, mid)) for v in u)
        # X has zero mean. Maximize <R,C> over orthogonal R for the best fit.
        C = [[sum(a[i] * b[j] for a, b in zip(y, self.x)) for j in range(3)] for i in range(3)]
        skew2 = I(0)
        for i in range(3):
            margin = C[i][i].lo
            for j in range(3):
                if i != j:
                    v = (C[i][j] + C[j][i]) / 2
                    margin -= max(-v.lo, v.hi)
                    w = (C[i][j] - C[j][i]) / 2
                    skew2 += w * w
            assert margin > 12 * U
        total = sum(sq(x) + sq(sub(v, mid)) for x, v in zip(self.x, y))
        optimal = best_distance(C, total)
        lower = upper - skew2 / 12
        assert optimal.lo > 0 and optimal.hi >= lower.lo and optimal.lo <= upper.hi
        return plain, A, lower, upper, optimal


def improve(cells, w):
    """Find a center for the final proof. No claim of Newton convergence needed."""
    a = []
    for t in cells[:-1]:
        val, row = t.evaluate(w)
        a.append(row[:-1] + [-val])
    for i in range(15):
        inv = 1 / a[i][i]
        a[i] = [x * inv for x in a[i]]
        for j in range(15):
            if i != j:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i])]
    return [center(x + row[-1]) for x, row in zip(w, a)] + [I(0)]


def run():
    prototypes = build(False)
    cells = [Data(s, prototypes[SITES[mod4(s)]]) for s in S]
    reached = {15}
    for t in cells:
        t.match(cells)
    # A directed D face, unique modulo BOX: positive multiple of (243,0,500).
    found = []
    for t in cells:
        if SITES[mod4(t.s)] == D:
            for q in t.q:
                r = add(mul(1000, sub(q, t.s)), (shift_x(q) - shift_x(t.s), 0, 0))
                if cross(r, (243, 0, 500)) == D and r[2] > 0:
                    found.append((t.s, q))
    assert found == [(D, (1, 0, 2))]
    print("unique oriented D face (before shear)", found[0])
    for _ in range(15):
        reached |= {j for i in reached for j in cells[i].adj}
    assert len(reached) == 16
    w = [center(W.box()) if SITES[mod4(s)] == D else I(0) for s in S]
    for _ in range(5):
        w = improve(cells, w)
    for t in cells:
        residual, _ = t.evaluate(w)
        assert max(-residual.lo, residual.hi) * 10**40 < U
    r = U // 10**30 + 1
    full = [x + I(-r, r) for x in w[:-1]] + [I(0)]
    assert all(max(-v.lo, v.hi) * 10 < U for v in full)
    plain, area, lo, hi, optimal = zip(*(t.evaluate(full, True) for t in cells))
    S0 = (
        24 * sqrt_int(5) * (c * c / 2).box()
        + 24 * sqrt_int(6) * (1 - c * c / 3).box()
        + 6 * (4 - c * c).box()
    ) / 16
    raw, value = sum(plain) / 64, sum(area) / 64
    assert (value - raw).lo > 0 and (raw - S0).lo > 0
    dmin = max(q.lo for q in lo)
    dmax = max(q.hi for q in hi)
    print("16 cells, volume residual at center < 1e-40, root radius 1e-30")
    assert dmin * 10**8 > 482**2 * U and dmax * 10**8 < 491**2 * U
    print("0.0482 < max d < 0.0491")
    maximum = root(I(max(v.lo for v in optimal), max(v.hi for v in optimal)))
    q = 4840920496808
    assert q * U < maximum.lo * 10**14 <= maximum.hi * 10**14 < (q + 1) * U
    print("max d", maximum.digits(16))
    print("3 sum of optimal squared distances / 32000", (3 * sum(optimal) / 32000).digits(19))
    print("S before shear", raw.digits(25))
    print("S after shear", value.digits(25), "gain", (value - S0).digits(25))
    print("sum of upper squared distances / 16000", (sum(hi) / 16000).digits(20))
    a = 52970267302430361787294837
    assert (value * 10**25 - a).lo > 0 and (value * 10**25 - a - 1).hi < 0
    assert 400 * dmax < U
    assert (value - S0 - sum(hi) / 16000).lo > 0
    bound = 3 * sum(hi) / 32000
    assert (value - S0 - bound).lo > 0 and (bound * 10**8 - 218).hi < 0
    print("3 sum of upper squared distances / 32000", bound.digits(20))


if __name__ == "__main__":
    run()
