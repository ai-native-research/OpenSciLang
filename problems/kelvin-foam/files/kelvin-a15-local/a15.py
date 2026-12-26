"""Rebuild the flat A15 cells and their gluings, using exact.py.
Original attachment by dainuofei, CC BY 4.0. No input files or third-party packages.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

from exact import K, c, sqrt_int

D, T = (0, 0, 0), (1, 0, 2)
W = 4 * c - 5
AXES = range(3)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mul(k, a):
    return tuple(k * x for x in a)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sq(a):
    return dot(a, a)


def cross(a, b):
    return tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in AXES)


def determinant(a, b, d):
    return dot(cross(a, b), d)


def vsum(vectors):
    return tuple(map(sum, zip(*vectors)))


def mean(vectors):
    return mul(K(1) / len(vectors), vsum(vectors))


def cycle(s):
    return zip(s, s[1:] + s[:1])


def vector_area(s):
    return mul(K(1) / 2, vsum(cross(x, y) for x, y in cycle(s)))


def mod4(p):
    return tuple(x % 4 for x in p)


def image(g, p):
    return tuple(p[abs(i) - 1] * (1 if i > 0 else -1) for i in g)


def perm_even(g):
    return (abs(g[1]) - abs(g[0])) % 3 == 1


def act(g, p):
    return add(image(g, p), D if perm_even(g) else (2, 2, 2))


GROUP = [
    tuple(x * s for x, s in zip(perm, signs))
    for perm in permutations((1, 2, 3))
    for signs in product((1, -1), repeat=3)
]
SITES = {mod4(act(g, p)): p for g in GROUP for p in (D, T)}
assert len(SITES) == 8 and Counter(SITES.values()) == {D: 2, T: 6}
for g in GROUP:
    assert all(SITES[mod4(act(g, p))] == t for p, t in SITES.items())


def representative(p):
    return SITES[mod4(p)]


def bounds(f):
    # M >= norm of the first area-vector differential
    # mu <= least positive eigenvalue of the centered scatter matrix
    return {5: (185, 158), 6: (151, 97), 4: (208, 219)}[f]


def projection(x, r):
    """Project off restrictions of affine functions to this plane."""
    m = len(x)
    z = [sub(a, mean(x)) for a in x]
    a, b = [j for j in AXES if j != next(i for i in AXES if r[i])]
    u, v = [p[a] for p in z], [p[b] for p in z]
    h, k, l = sq(u), dot(u, v), sq(v)
    d = h * l - k * k
    assert d.sign() == 1
    P = [
        [
            K(int(i == j))
            - K(1) / m
            - (l * u[i] * u[j] - k * (u[i] * v[j] + v[i] * u[j]) + h * v[i] * v[j]) / d
            for j in range(m)
        ]
        for i in range(m)
    ]
    assert all(sum(row) == 0 and dot(row, u) == dot(row, v) == 0 for row in P)
    assert all(dot(row, col) == row[j] for i, row in enumerate(P) for j, col in enumerate(P))
    return P


def xyz(a, h):
    den = determinant(*a)
    if not den:
        return None
    return mul(K(1) / den, vsum(mul(h[i], cross(a[i - 2], a[i - 1])) for i in AXES))


class Cell:
    def __init__(self, p, weight=W):
        self.p = p
        self.gname = "D" if p == D else "T"
        # The cube includes every integer vector of squared norm <= 12.
        q = [
            v
            for v in product(range(-3, 4), repeat=3)
            if 0 < sq(v) <= 12 and mod4(add(p, v)) in SITES
        ]
        assert all(sq(v) <= 6 or sq(v) >= 12 for v in q)
        self.r = r = [v for v in q if sq(v) <= 6]

        def rhs(v):
            diff = int(p == D) - int(representative(add(p, v)) == D)
            return (K(sq(v)) + weight * diff) / 2

        self.h = h = [rhs(v) for v in r]
        assert len(r) == (12 if p == D else 14)
        assert vsum(r) == D and all(a.sign() == 1 for a in h)
        assert any(determinant(*a) for a in combinations(r, 3))
        self.triples = ids = []
        self.x = x = []
        for t in combinations(range(len(r)), 3):
            z = xyz([r[i] for i in t], [h[i] for i in t])
            if z is None:
                continue
            if any((dot(r[i], z) - a).sign() > 0 for i, a in enumerate(h)):
                continue
            eq = [v for v in q if dot(v, z) == rhs(v)]
            assert eq == [r[i] for i in t]
            gaps = [2 * (rhs(v) - dot(v, z)) for v in q if v not in eq]
            assert all(a.sign() == 1 for a in gaps)
            assert (K(146 * 146) / 10000 - sq(z)).sign() == 1
            if weight == W:
                assert all((a - (12 - 8 * c)).sign() >= 0 for a in gaps)
            ids.append(t)
            x.append(z)
        assert len(x) == len(set(x)) == (20 if p == D else 24)
        assert vsum(x) == D
        self.faces = []
        self.edges = {}
        self.B, self.P = [], []
        for i, v in enumerate(r):
            keys = [a for a, t in enumerate(ids) if i in t]
            adj = {a: [b for b in keys if len(set(ids[a]) & set(ids[b])) == 2] for a in keys}
            assert all(len(row) == 2 for row in adj.values())
            face = [keys[0]]
            while len(face) < len(keys):
                face.append(next(a for a in adj[face[-1]] if a not in face))
            assert face[0] in adj[face[-1]]
            if dot(v, vector_area([x[a] for a in face])).sign() < 0:
                face.reverse()
            assert len(face) == (6 if sq(v) == 4 else 5)
            B = vector_area([x[a] for a in face])
            assert cross(B, v) == D and dot(B, v).sign() == 1
            self.B.append(B)
            self.faces.append(face)
            for a, b in cycle(face):
                assert all(
                    determinant(sub(x[b], x[a]), sub(x[j], x[a]), v).sign() == 1
                    for j in face
                    if j not in (a, b)
                )
                self.edges.setdefault(tuple(sorted((a, b))), []).append(i)
            self.P.append(projection([x[a] for a in face], v))
        assert all(len(f) == 2 for f in self.edges.values())
        assert len(self.edges) == (30 if p == D else 36)
        self.V = sum(dot(x[face[0]], B) for B, face in zip(self.B, self.faces)) / 3
        self.maps = []
        for g in GROUP:
            if mod4(act(g, p)) == p:
                F = [r.index(image(g, v)) for v in r]
                V = [x.index(image(g, z)) for z in x]
                assert all(
                    {V[a] for a in self.faces[i]} == set(self.faces[F[i]]) for i in range(len(r))
                )
                self.maps.append((F, V))
        assert len(self.maps) == (24 if p == D else 8)
        if weight == W:
            self.local_checks()
            assert any(dot(v, z) == rhs(v) - (6 - 4 * c) for v in q for z in x)

    def partner(self, cells, i, order=None):
        """Translate the opposite cell, then carry it to its representative."""
        v = self.r[i]
        q = add(self.p, v)
        t = cells[representative(q)]
        g = next(g for g in GROUP if mod4(act(g, q)) == t.p)
        j = t.r.index(image(g, mul(-1, v)))
        src = self.faces[i] if order is None else order
        dst = [t.x.index(image(g, sub(self.x[a], v))) for a in src]
        assert set(dst) == set(t.faces[j]) and len(dst) == len(set(dst))
        assert all(tuple(sorted(e)) in t.edges for e in cycle(dst))
        return t, j, dst

    def local_checks(self):
        assert self.V == 8
        assert all((sq(sub(a, b)) - K(1) / 4).sign() == 1 for a, b in combinations(self.x, 2))
        cones = Counter()
        for tri in self.triples:
            # Three incident unit normals have smallest singular value > 0.57.
            r = [self.r[i] for i in tri]
            S = [
                [
                    sum(K(v[i] * v[j]) / sq(v) for v in r) - K(3249 * int(i == j)) / 10000
                    for j in AXES
                ]
                for i in AXES
            ]
            assert S[0][0].sign() == 1
            assert (S[0][0] * S[1][1] - S[1][0] * S[0][1]).sign() == 1
            assert determinant(*S).sign() == 1
            # Projection of one unit normal onto the span of the other two.
            det2 = determinant(*r) ** 2
            cones[
                max(1 - Fraction(det2, sq(r[i]) * sq(cross(r[i - 1], r[i - 2]))) for i in AXES)
            ] += 1
        expected = (
            {Fraction(41, 105): 12, Fraction(8, 35): 8}
            if self.p == D
            else {Fraction(9, 25): 8, Fraction(2, 5): 8, Fraction(7, 15): 4, Fraction(31, 63): 4}
        )
        assert cones == expected
        assert max(cones) < Fraction(71, 100) ** 2
        assert sum(n for x, n in cones.items() if x > Fraction(64, 100) ** 2) <= 8
        factors = {4: (4 - c * c) / 2, 5: c * c / 2, 6: 1 - c * c / 3}
        for r, h, B, face in zip(self.r, self.h, self.B, self.faces):
            f = sq(r)
            assert B == mul(factors[f], r)
            assert (sq(B) - 1).sign() == 1
            # Every cell contains the unit ball around its site.
            assert (h * h - f).sign() >= 0
            x = [self.x[a] for a in face]
            M, mu = bounds(f)
            M, mu = K(M) / 100, K(mu) / 100
            assert (
                M * M - sum(sq(sub(x[j - 1], x[(j + 1) % len(x)])) for j in range(len(x))) / 4
            ).sign() == 1
            z = [sub(v, mean(x)) for v in x]
            # For the two positive eigenvalues, trace and product.
            t = sum(sq(v) for v in z)
            d = sum(sq(cross(u, v)) for u, v in combinations(z, 2))
            assert (t - 2 * mu).sign() == 1 and (d - mu * t + mu * mu).sign() == 1
            # Bands remain separated after each edge changes by < 0.071.
            kinds = []
            for a, b in cycle(x):
                q = sq(sub(a, b)) * 10**6
                if (q - 629**2).sign() < 0:
                    kinds.append("short")
                elif (q - 771**2).sign() > 0 and (q - 1029**2).sign() < 0:
                    assert (q - 10**6).sign() < 0
                    kinds.append("medium")
                else:
                    assert (q - 1171**2).sign() > 0
                    kinds.append("long")
            ns, nl = kinds.count("short"), kinds.count("long")
            assert (ns, nl) == {4: (0, 2), 5: (0, 1), 6: (1, 0)}[f]
            if f == 4:
                j = kinds.index("long")
                assert kinds[(j + 3) % 6] == "long"
        # Stabilizers on a face and the face types on its boundary edges.
        for i, r in enumerate(self.r):
            f = sq(r)
            s = self.faces[i]
            orbit = {F[i] for F, V in self.maps}
            assert orbit == {j for j, q in enumerate(self.r) if sq(q) == f}
            acts = {tuple(V[a] for a in s) for F, V in self.maps if F[i] == i}
            assert len(acts) == {4: 4, 5: 2, 6: 1}[f]
        # On D, a middle edge touches the long edge in exactly one of its
        # two incident pentagons. On T, adjacent A-A and H-H are impossible.
        if self.p == D:
            ends = []
            for face in self.faces:
                (long_edge,) = [
                    (v, w)
                    for v, w in cycle(face)
                    if (sq(sub(self.x[v], self.x[w])) - 1).sign() > 0
                ]
                ends.append(set(long_edge))
        for (a, b), (i, j) in self.edges.items():
            r, s = self.r[i], self.r[j]
            q = dot(r, s)
            assert q > 0 and 25 * q * q >= 4 * sq(r) * sq(s)
            ell = sq(sub(self.x[a], self.x[b]))
            if self.p == D and (ell - 1).sign() < 0:
                assert sum(bool({a, b} & ends[h]) for h in (i, j)) == 1
            if self.p == T:
                assert not (sq(r) == sq(s) == 5)
            if self.p == T and (ell - 1).sign() > 0:
                assert {sq(r), sq(s)} == {4, 5}
            if self.p == T and 5 in (sq(r), sq(s)) and (ell - 1).sign() < 0:
                assert {sq(r), sq(s)} == {5, 6}
            if 4 in (sq(r), sq(s)) and (ell - 1).sign() <= 0:
                assert {sq(r), sq(s)} == {4, 6}
            assert not (sq(r) == sq(s) == 4)
            if self.p == D and (ell - 1).sign() > 0:
                assert q == 3 and sq(r) == sq(s) == 5
            if sq(r) == sq(s) == 6 and (ell - K(49) / 100).sign() > 0:
                assert q == 4

        if self.p == T:
            order = [6, 0, 1, 7, 8]
            assert set(order) == set(self.faces[1])
            labels = []
            for a, b in cycle(order):
                i, j = self.edges[tuple(sorted((a, b)))]
                labels.append(sq(self.r[j if i == 1 else i]))
            assert labels == [6, 4, 5, 6, 5]
            assert (sq(sub(self.x[7], self.x[8])) - K(49) / 100).sign() < 0


def face_maps(cells):
    # The other side's numbering on each canonical pentagon.
    for p, i, order in ((D, 0, [3, 1, 0, 2, 4]), (T, 1, [6, 0, 1, 7, 8])):
        t = cells[p]
        u, j, opp = t.partner(cells, i, order)
        assert u.p == T
        if p == D:
            assert sq(u.r[j]) == 5
            assert (sq(sub(t.x[1], t.x[0])) - 1).sign() > 0
        else:
            perms = [tuple(opp.index(V[a]) for a in order) for F, V in u.maps if F[i] == j]
            assert perms == [(2, 1, 0, 4, 3)]


def build(verbose=True):
    cells = {p: Cell(p) for p in (D, T)}
    face_maps(cells)
    n = Counter()
    for t in cells.values():
        for i, r in enumerate(t.r):
            t.partner(cells, i)
            n[sq(r)] += 2 if t.p == D else 6
        if verbose:
            print(
                t.gname, "vertices/edges/faces", len(t.x), len(t.edges), len(t.faces), "V", t.V.a
            )
    assert n == {4: 12, 5: 48, 6: 48}
    assert c * c * c == 2 and W.sign() > 0 and (W - K(4) / 100).sign() < 0
    A = {
        4: (4 - c * c).box(),
        5: (c * c / 2).box() * sqrt_int(5),
        6: (1 - c * c / 3).box() * sqrt_int(6),
    }
    S = sum(n[f] * A[f] for f in n) / 32
    a = 5296950417263704482241053484290277567687
    assert (S * 10**39 - a).lo > 0 and (S * 10**39 - a - 1).hi < 0
    if verbose:
        print("S", S.digits(39), "power gap", (12 - 8 * c).box().digits(15))
    return cells


if __name__ == "__main__":
    build()
