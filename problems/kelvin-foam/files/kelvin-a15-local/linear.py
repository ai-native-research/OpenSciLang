"""Four-direction obstruction for transfers linear in squared distances.
See linear.md. Original attachment by dainuofei, CC BY 4.0.
Uses only the geometry and exact arithmetic, not certificate.py.
"""

from collections import Counter
from itertools import combinations

from a15 import D, T, add, build, cross, cycle, dot, mean, mul, sq, sub, vsum, xyz
from exact import K, U, solve, sqrt_int

# Faces are in lexicographic order of r. Each triple is (offset, slope1, slope2).
DIRECTIONS = (
    (
        D,
        [
            (0, 3, 0),
            (-5, 7, 0),
            (5, -3, 6),
            (5, -3, -6),
            (-1, 2, 3),
            (-1, 2, -3),
            (1, 2, -3),
            (1, 2, 3),
            (-5, -3, -6),
            (-5, -3, 6),
            (5, 7, 0),
            (0, 3, 0),
        ],
    ),
    (
        T,
        [
            (0, 0, 0),
            (0, -2, 1),
            (0, -3, -1),
            (0, 0, 0),
            (0, 0, 0),
            (0, -3, -1),
            (0, -2, 1),
            (6, 4, 0),
            (-6, -2, -7),
            (-6, -2, 7),
            (6, -2, 7),
            (6, -2, -7),
            (-6, 4, 0),
            (0, 0, 0),
        ],
    ),
    (
        D,
        [
            (0, 0, -7),
            (0, 0, 7),
            (0, 2, 0),
            (0, -2, 0),
            (0, 5, 0),
            (0, -5, 0),
            (0, -5, 0),
            (0, 5, 0),
            (0, -2, 0),
            (0, 2, 0),
            (0, 0, 7),
            (0, 0, -7),
        ],
    ),
    (
        T,
        [
            (0, 0, 0),
            (0, 2, 0),
            (0, 2, 0),
            (0, -2, 0),
            (0, -2, 0),
            (0, 2, 0),
            (0, 2, 0),
            (-7, -5, 0),
            (7, 3, 7),
            (7, 3, -7),
            (-7, 3, -7),
            (-7, 3, 7),
            (7, -5, 0),
            (0, 0, 0),
        ],
    ),
)
PAIRS = tuple(combinations(range(5), 2))
NAMES = ["pD", "pT"] + [f"{kind}{i}{j}" for kind in "AB" for i, j in PAIRS]
N = len(NAMES)
assert N == 22


def images(cells):
    """All signed images of the two ordered seeds, with multiplicity."""
    out = {D: [], T: []}
    for name, p, face, order in (("A", D, 0, (3, 1, 0, 2, 4)), ("B", T, 1, (6, 0, 1, 7, 8))):
        t = cells[p]
        other, _, opposite = t.partner(cells, face, order)
        for v, seq, sign in ((t, order, 1), (other, opposite, -1)):
            for _, perm in v.maps:
                out[v.p].append((name, tuple(perm[i] for i in seq), sign))
    for p, t in cells.items():
        assert len(out[p]) == 24
        for r, face in zip(t.r, t.faces):
            local = [(k, sign) for k, seq, sign in out[p] if set(seq) == set(face)]
            if sq(r) == 4:
                # Reflection across x=0 or 2 fixes this H pointwise.
                assert not local and p == T and r in ((-2, 0, 0), (2, 0, 0))
                assert all(2 * t.x[j][0] == r[0] for j in face)
            elif sq(r) == 5:
                assert local == [("A", 1 if p == D else -1)] * 2
            else:
                assert sorted(local) == [("B", -1), ("B", 1)]
        # Optional identity, not needed for the elimination: A01-A04-B04=0.
        counts = Counter()
        for kind, seq, sign in out[p]:
            counts[tuple(sorted((seq[0], seq[4])))] -= sign
            if kind == "A":
                counts[tuple(sorted((seq[0], seq[1])))] += sign
        assert not any(counts.values())
    return out


def plane_path(t, direction):
    """X(s)=X+s*u+s^2*z+O(s^3), (r-s*d).X(s)=h+s*l."""
    assert len(direction) == len(t.r)
    planes = []
    for r, (l, a, b) in zip(t.r, direction):
        d = [a, b]
        d.insert(next(j for j in range(3) if r[j]), 0)
        planes.append((l, d))
    u, z = [], []
    for tri, x in zip(t.triples, t.x):
        normals = [t.r[j] for j in tri]
        v = xyz(normals, [planes[j][0] + dot(planes[j][1], x) for j in tri])
        u.append(v)
        z.append(xyz(normals, [dot(planes[j][1], v) for j in tri]))
    for r, face, (l, d) in zip(t.r, t.faces, planes):
        for i in face:
            assert dot(r, u[i]) == l + dot(d, t.x[i])
            assert dot(r, z[i]) == dot(d, u[i])
    return u, z


def taylor(t, signed, direction):
    """Two pressures, 20 free transfers, then 3 area columns /sqrt(4..6)."""
    x = t.x
    u, z = plane_path(t, direction)
    first, second = [K()] * (N + 3), [K()] * (N + 3)
    pressure = int(t.p == T)
    for face, r, b0 in zip(t.faces, t.r, t.B):

        def area(y, w, face=face):
            return mul(K(1) / 2, vsum(cross(y[i], w[j]) for i, j in cycle(face)))

        m = sq(r)
        sigma = dot(r, b0) / m
        assert b0 == mul(sigma, r)
        b1 = add(area(u, x), area(x, u))
        b2 = vsum((area(z, x), area(x, z), area(u, u)))
        proj = dot(r, b1)
        first[N + m - 4] += proj / 2
        second[N + m - 4] += dot(r, b2) / 2 + (sq(b1) - proj * proj / m) / (4 * sigma)
        a, v, w = [mean([y[i] for i in face]) for y in (x, u, z)]
        first[pressure] += (dot(b0, v) + dot(b1, a)) / 3
        second[pressure] += (dot(b0, w) + dot(b1, v) + dot(b2, a)) / 3
    for name, seq, sign in signed:
        for a, b in PAIRS:
            i, j = seq[a], seq[b]
            k = NAMES.index(f"{name}{a}{b}")
            dx, du, dz = (sub(y[i], y[j]) for y in (x, u, z))
            first[k] += sign * dot(dx, du) / 2
            second[k] += sign * (dot(dx, dz) + sq(du) / 2) / 2
    return first, second, sum(sq(v) for v in u)


def eliminate(rows):
    """Pivot only in unknown columns. Carry the three known columns along."""
    pivots = []
    for j in range(N):
        i = len(pivots)
        k = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        inv = rows[i][j].inv()
        rows[i] = mul(inv, rows[i])
        for k, row in enumerate(rows):
            if k != i and row[j]:
                rows[k] = sub(row, mul(row[j], rows[i]))
        pivots.append(j)
    assert [NAMES[j] for j in pivots] == ["pD", "pT", "A01", "A02", "A03", "A04", "B01", "B03"]
    assert all(not any(row) for row in rows[len(pivots) :])
    return list(zip(pivots, rows))


def constant(row):
    return sum(x.box() / sqrt_int(m) for m, x in enumerate(row[N:], 4))


def bare_descent(t, row):
    """Half-area derivative after rescaling a single cell to volume eight."""
    area = sum(dot(r, b).box() / sqrt_int(sq(r)) for r, b in zip(t.r, t.B))
    d_volume = row[int(t.p == T)].box()
    slope = constant(row) - area * d_volume / 24
    lower = -20 if t.p == D else -138
    assert lower * U < 1000 * slope.lo <= 1000 * slope.hi < (lower + 1) * U
    print(t.gname, "rescaled half-area derivative", slope.digits(12))


def run():
    cells = build(False)
    signed = images(cells)
    rows = []
    for p, t in cells.items():
        m = len(t.r)
        for j in range(3 * m):
            unit = [tuple(int(j == 3 * k + i) for i in range(3)) for k in range(m)]
            first, _, _ = taylor(t, signed[p], unit)
            # Face 0: tilt its y component for D, increase the offset for T.
            if j == (1 if p == D else 0):
                bare_descent(t, first)
            rows.append(first)
    assert len(rows) == 78
    basis = eliminate(rows)
    print("78 stationarity rows, rank", len(basis), "pivots", [NAMES[j] for j, _ in basis])

    tests, norms = [], []
    for p, data in DIRECTIONS:
        first, second, norm = taylor(cells[p], signed[p], data)
        assert first[0] == first[1] == 0 and norm.sign() == 1
        for j, pivot in basis:
            second = sub(second, mul(second[j], pivot))
        tests.append(mul(norm.inv(), second))
        norms.append(norm)
    cols = [NAMES.index(k) for k in ("A12", "A14", "B13")]
    A = [[K(1)] * 4] + [[row[j] for row in tests] for j in cols]
    weights = [v[0] for v in solve(A, [[K(1)], [K()], [K()], [K()]])]
    assert sum(weights) == 1 and all(w.sign() == 1 for w in weights)
    combined = [dot(v, weights) for v in zip(*tests)]
    assert not any(combined[:N])
    for (p, _), w, n, row in zip(DIRECTIONS, weights, norms, tests):
        print(
            cells[p].gname,
            "norm2",
            n.box().digits(10),
            "weight",
            w.box().digits(12),
            "A12 A14 B13",
            *(row[j].box().digits(9) for j in cols),
            "constant",
            constant(row).digits(9),
        )
    x = constant(combined)
    assert -1165035203926420 * U < 10**18 * x.lo <= 10**18 * x.hi < -1165035203926419 * U
    print("All 22 unknown columns vanish exactly.")
    print("-0.001165035203926420 < weighted Taylor coefficient < -0.001165035203926419")


if __name__ == "__main__":
    run()
