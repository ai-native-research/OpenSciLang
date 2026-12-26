"""Ideal eight-cell A15 in the mixed norm of Ephemeral6, OpenSciLang #384.
See mixed.md for sources, lifts, the idealization and the scaling. This code
builds the constraint Jacobian directly. No external input or optimizer.
Original attachment by dainuofei, CC BY 4.0. Python 3.9+ standard library.
"""

from collections import defaultdict
from fractions import Fraction

from a15 import (
    AXES,
    GROUP,
    SITES,
    D,
    act,
    add,
    build,
    cross,
    dot,
    image,
    mod4,
    mul,
    sq,
    sub,
)
from certificate import NAMES, matrix, stationary, volume_linear
from exact import I, K, positive

# Ideal positions in length-4 units. Exchange axes 1 and 2 and the matching
# lattice vectors of Ephemeral6's n20_Phys27-free.json. Keep the nominal
# origin offset in length-2 units. Do not use the rounded optimized geometry.
SITES_IN_ORDER = ((1, 0, 2), (2, 1, 0), (3, 0, 2), (2, 3, 0), (0, 2, 1), (0, 2, 3), D, (2, 2, 2))
SHIFT = (K(1) / 500000, K(), K(1) / 500000)
UNIT = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
NV = 3 * 46
NP = NV + 9
SIZE = NP + 4 * 54


def order(p):
    return SITES_IN_ORDER.index(mod4(p))


def lift(p, neighbors):
    """Smallest label at shift zero. Return the orbit key and the offset."""
    active = [p] + neighbors
    assert len(set(map(order, active))) == 4
    a = min(active, key=order)
    delta = sub(a, mod4(a))
    return tuple(sorted(sub(q, delta) for q in active)), tuple(x // 4 for x in delta)


def velocity(row, v, h, value):
    """Add value * (du_v + offset . dL)[h] to a sparse row."""
    index, offset = v
    row[3 * index + h] += value
    for j in AXES:
        row[NV + 3 * j + h] += offset[j] * value


def system(cells, deviation):
    """Variables: vertices, lattice rows, then (b,d)=|r|*(unit normal,offset).
    The last four variables on each face thus carry norm weight 1/|r|^2.
    """
    ids, positions, local, faces = {}, {}, [], []
    incidence, volumes = [], []
    weights = [K(1)] * NP
    tilted = 0
    for p in SITES_IN_ORDER:
        t = cells[SITES[p]]
        g = next(g for g in GROUP if mod4(act(g, t.p)) == p)
        directions = [image(g, v) for v in t.r]
        x = [add(mul(K(1) / 2, add(p, image(g, z))), SHIFT) for z in t.x]
        vertices = []
        for a, tri in enumerate(t.triples):
            key, off = lift(p, [add(p, directions[i]) for i in tri])
            v = ids.setdefault(key, len(ids))
            pos = sub(x[a], mul(2, off))
            assert pos == positions.setdefault(v, pos)
            vertices.append((v, off))

        # A row for each component in the canonical prototype frame.
        inverse = [
            next((j, 1 if k > 0 else -1) for j, k in enumerate(g) if abs(k) == i + 1)
            for i in AXES
        ]
        rows = []
        for v in vertices:
            for j, sign in inverse:
                row = defaultdict(K)
                velocity(row, v, j, sign)
                rows.append(row)
        local.append((t, rows))
        vol = defaultdict(K)
        for i, (r, face) in enumerate(zip(directions, t.faces)):
            # In the length-2 coordinates this row is 4 times dV.
            for a, w in volume_linear(t, i).items():
                for j, b in rows[a].items():
                    vol[j] += w * b
            q = add(p, r)
            if order(q) < order(p):
                continue
            assert order(p) < order(q)
            b = r
            if p == (1, 0, 2) and q == D:
                s = deviation
                assert r == (-1, 0, -2)
                b = mul(1 / (1 + s * s), add(mul(1 - s * s, r), mul(2 * s, (2, 0, -1))))
                tilted += 1
            assert sq(b) == sq(r)
            base = NP + 4 * len(faces)
            faces.append((base, r))
            weights.extend([K(1) / sq(r)] * 4)
            incidence.append({base + j: K(1) * b[j] for j in AXES})
            for a in face:
                row = defaultdict(K)
                for j in AXES:
                    velocity(row, vertices[a], j, b[j])
                    row[base + j] += x[a][j]
                row[base + 3] -= 1
                incidence.append(row)
        volumes.append(vol)
    # d(det L) / 4 at L = 2 I. Row operations replace V_i-det L/8 by V_i.
    volumes.append({NV + 4 * j: K(1) for j in AXES})
    assert tilted == 1 and len(ids) == 46 and len(faces) == 54
    assert len(incidence) == 330 and len(volumes) == 9 and len(weights) == SIZE

    rigid = []
    for rot in (False, True):
        for e in UNIT:
            u = []
            for a in range(46):
                u.extend(cross(e, positions[a]) if rot else e)
            for v in UNIT:
                u.extend(cross(e, mul(2, v)) if rot else D)
            for _, r in faces:
                u.extend(cross(e, r) if rot else D)
                u.append(0 if rot else dot(e, r))
            assert len(u) == SIZE
            rigid.append(u)
    return incidence, volumes, local, weights, rigid


def priority(j):
    # Eliminate the 216 plane parameters before vertices and lattice.
    return (j < NP, j)


def reduce_rows(basis, rows):
    """Exact sparse row echelon form in the cubic field."""
    for source in rows:
        row = {j: w for j, w in source.items() if w}
        while row:
            j = min(row, key=priority)
            if j not in basis:
                inv = row[j].inv()
                basis[j] = {k: v * inv for k, v in row.items()}
                break
            factor = row[j]
            for k, v in basis[j].items():
                value = row.get(k, K()) - factor * v
                if value:
                    row[k] = value
                else:
                    row.pop(k, None)


def kernel(basis, rows):
    """Back-substitute for every free coordinate and check original rows."""
    free = [j for j in range(SIZE) if j not in basis]
    assert len(free) == 31
    out = [None] * SIZE
    for j in free:
        out[j] = [K(int(i == j)) for i in free]
    for j in sorted(basis, key=priority, reverse=True):
        assert basis[j][j] == 1
        terms = [(x, out[k]) for k, x in basis[j].items() if k != j]
        out[j] = [-sum((x * v[i] for x, v in terms), K()) for i in range(len(free))]
    for row in rows:
        for i in range(len(free)):
            assert not sum(w * out[j][i] for j, w in row.items() if w)
    return out


def constraints(cells, s):
    """Reduce the Jacobian at the ideal point or at the tilted face."""
    planes, volumes, local, weights, rigid = system(cells, s)
    basis = {}
    reduce_rows(basis, planes)
    rank = len(basis)
    reduce_rows(basis, volumes)
    print("s =", s, "plane and total ranks", rank, len(basis))
    expected = (320, 328) if s else (318, 326)
    assert (rank, len(basis)) == expected
    return basis, planes + volumes, local, weights, rigid


def tangent(cells):
    # Only the untilted point satisfies all constraints.
    constraints(cells, K(1) / 1000)
    basis, rows, local, weights, rigid = constraints(cells, K())
    gauge = []
    for v in rigid:
        assert all(not sum(x * v[j] for j, x in row.items()) for row in rows)
        gauge.append({j: w * x for j, (w, x) in enumerate(zip(weights, v)) if x})
    reduce_rows(basis, gauge)
    assert len(basis) == SIZE - 31
    return kernel(basis, rows + gauge), weights, local


def gram(chart, weights):
    """Gram matrix in the mixed norm. The reported norm uses unit normals."""
    n = len(chart[0])
    out = [[I(0)] * (i + 1) for i in range(n)]
    for row, w in zip(chart, weights):
        v = [(j, x.box()) for j, x in enumerate(row) if x]
        for i, x in v:
            a = w.box() * x
            for j, y in v:
                if j <= i:
                    out[i][j] += a * y
    positive(out, "mixed Gram")
    return out


def accumulate(H, block, transform):
    """Add 2 T^t block T. Factor 2 converts Taylor coefficients to Hessians.
    Velocities here use length-2 units: scaling coordinates and area cancels.
    """
    n = len(H)
    for i, row in enumerate(transform):
        # Row i of block T. Only one triangle of block is stored.
        r = [I(0)] * n
        for j, terms in enumerate(transform):
            c = block[max(i, j)][min(i, j)]
            if c.lo or c.hi:
                for k, v in terms:
                    r[k] += c * v
        for a, x in row:
            for b in range(a + 1):
                H[a][b] += 2 * x * r[b]


def energies(cells, chart, local):
    zero = [I(0)] * 4
    values = stationary(cells, False)
    blank = {k: I(0) for k in NAMES}
    blocks = {}
    for p, t in cells.items():
        blocks[p] = (
            matrix(cells, t, values, *zero, gauge=False),
            matrix(cells, t, blank, *zero, gauge=False, with_products=False),
        )
    n = len(chart[0])
    out = [[[I(0)] * (i + 1) for i in range(n)] for _ in range(2)]
    for t, rows in local:
        transform = []
        for row in rows:
            v = [sum(w * chart[j][i] for j, w in row.items() if w) for i in range(n)]
            transform.append([(i, x.box()) for i, x in enumerate(v) if x])
        for H, block in zip(out, blocks[t.p]):
            accumulate(H, block, transform)
    return out


def negatives(H, G, s):
    """Count negative eigenvalues of H-sG by interval congruences."""
    A = [[x - s * y for x, y in zip(u, v)] for u, v in zip(H, G)]
    count = 0
    left = list(range(len(A)))
    while left:
        k = max(left, key=lambda i: max(A[i][i].lo, -A[i][i].hi))
        pivot = A[k][k]
        assert pivot.lo * pivot.hi > 0
        count += int(pivot.hi < 0)
        left.remove(k)
        column = {i: A[max(i, k)][min(i, k)] for i in left}
        inv = pivot.inv()
        for i in left:
            a = column[i] * inv
            for j in left:
                if j <= i:
                    A[i][j] -= a * column[j]
    return count


def frozen_metric():
    """Only here use the decimals from Ephemeral6, n20_Phys27-free.json,
    field G (lines 25-41, CC BY 4.0). See mixed.md for the record link.
    This test does not use the positions or assume a stationary point.
    """
    q = Fraction
    G = [
        (q(1), q(0), q(0)),
        (q("-3.0876210034519914e-09"), q("0.9999999972953859"), q(0)),
        (q("-5.363873703082984e-10"), q("4.2745091467691096e-11"), q("0.9999999998385434")),
    ]
    # Characteristic polynomial of G^T G is x^3-a*x^2+b*x-d.
    a = sum(sq(row) for row in G)
    b = sum(sq(cross(G[j - 1], G[j - 2])) for j in AXES)
    d = dot(G[0], cross(G[1], G[2])) ** 2
    disc = a * a * b * b - 4 * b**3 - 4 * a**3 * d - 27 * d * d + 18 * a * b * d
    assert q("1.12") < disc * 10**50 < q("1.13")
    print("Decimal G: discriminant of G^T G in (1.12, 1.13) * 1e-50")


def run():
    frozen_metric()
    cells = build(False)
    chart, weights, local = tangent(cells)
    G = gram(chart, weights)
    H, bare = energies(cells, chart, local)
    assert negatives(H, G, I(0)) == 0 and negatives(bare, G, I(0)) == 5
    print("Negative counts (constrained, bare): 0 5")
    scale = 10**13
    for matrix_, label, index, lower in (
        (H, "constrained", 1, 895457628911),
        (H, "constrained", 2, 922427076680),
        (H, "constrained", 3, 1168253677449),
        (H, "constrained", 4, 1206017720643),
        (H, "constrained", 5, 1251711878283),
        (H, "constrained", 31, 4772141093739),
        (bare, "bare", 1, -3740992933092),
    ):
        assert negatives(matrix_, G, I(lower) / scale) == index - 1
        assert negatives(matrix_, G, I(lower + 1) / scale) == index
        print(label, "eigenvalue", index, "in", (lower, lower + 1), "/ 10^13")


if __name__ == "__main__":
    run()
