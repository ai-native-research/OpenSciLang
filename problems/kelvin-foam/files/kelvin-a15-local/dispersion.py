"""Stronger all-wavelength bounds in dispersion.md.
Original attachment by dainuofei, CC BY 4.0. Python 3.9+ standard library.
"""

from itertools import combinations

from a15 import (
    AXES,
    D,
    T,
    add,
    build,
    cross,
    cycle,
    determinant,
    dot,
    mean,
    representative,
    sq,
    sub,
    xyz,
)
from certificate import matrix, stationary
from exact import I, K, positive
from waves import unit


# Directed face weights, before multiplying by m_f/2.
def price(squared_length, p):
    if squared_length == 5:
        return K(1510 if p == D else 585) / 100000
    return K({4: 800, 6: 1100}[squared_length]) / 100000


def primal(t):
    """Integrals using nodal basis functions: K, J and the mass correction."""
    n = len(t.x)
    e = [unit(n, i) for i in range(n)]
    M = [[K() for _ in range(n)] for _ in range(n)]
    H = [[K() for _ in range(a + 1)] for a in range(n)]
    # Three off-diagonal entries of the antisymmetric block for each pair.
    J = [[(K(), K(), K()) for _ in range(a + 1)] for a in range(n)]
    for face in t.faces:
        for a, b in cycle(face):
            B = [mean(e), mean([e[i] for i in face]), e[a], e[b]]
            Y = [sub(row, B[0]) for row in B[1:]]
            R = [[dot(row, col) for col in zip(*t.x)] for row in Y]
            vol = determinant(*R) / 6
            assert vol.sign() > 0
            g = [xyz(R, rhs) for rhs in zip(*Y)]
            for r in range(n):
                assert all(dot(h, g[r]) == d[r] for h, d in zip(R, Y))
            nodes = list(zip(*B))
            m = list(map(sum, nodes))
            for i in range(n):
                for j in range(i + 1):
                    M[i][j] = M[j][i] = (
                        M[i][j] + vol * (dot(nodes[i], nodes[j]) + m[i] * m[j]) / 20
                    )
                    H[i][j] += vol * dot(g[i], g[j])
                    q = cross(g[j], g[i])
                    J[i][j] = tuple(x + vol * y for x, y in zip(J[i][j], q))
    w = list(map(sum, M))
    assert sum(w) == 8
    return H, J, M, w


def slopes(t):
    L = [[K()] * (a + 1) for a in range(3 * len(t.x))]
    for f, r in zip(t.faces, t.r):
        center = mean([t.x[i] for i in f])
        Z = {i: sub(t.x[i], center) for i in f}
        R = [[r[i] * r[j] + sum(z[i] * z[j] for z in Z.values()) for j in AXES] for i in AXES]
        h = {a: xyz(R, z) for a, z in Z.items()}
        for a in f:
            for b in f:
                if b > a:
                    continue
                w = price(sq(r), t.p) * len(f) * dot(h[a], h[b]) / 2
                for i in AXES:
                    for j in AXES:
                        if (a, i) >= (b, j):
                            L[3 * a + i][3 * b + j] += w * r[i] * r[j]
    return L


def local(cells, t, values):
    H, J, M, w = primal(t)
    L = slopes(t)
    Q = matrix(cells, t, values, I(0), I(30), I(2), I(0), gauge=False)
    for s, gain, weight in [(0, 370, 372), (30, 268, 465), (None, 0, 950)]:
        rows = []
        for i, row in enumerate(Q):
            a, k = divmod(i, 3)
            out = []
            for j, value in enumerate(row):
                b, l = divmod(j, 3)
                # J_ak,bl = integral (g_a[l] g_b[k] - g_a[k] g_b[l]).
                z = J[a][b]
                h = z[3 - k - l] * (1 if (l - k) % 3 == 1 else -1) if k != l else K()
                penalty = K(weight) * h / 10000
                if s is None:
                    penalty += L[i][j]
                elif k == l:
                    B = (w[a] if a == b else K()) - M[a][b]
                    penalty += K(gain) * (H[a][b] + s * B / 16) / 10000
                if k == l:
                    penalty -= K(1) / len(t.x)
                out.append(2 * value - penalty.box())
            rows.append(out)
        tag = "slopes" if s is None else f"vertices s={s}"
        positive(rows, t.gname + " " + tag)
    return w


def vertex_mass(cells, weights):
    # Reconstruct each star from both sides of the three incident faces.
    vals = set()
    for t in cells.values():
        for v, triple in enumerate(t.triples):
            total = weights[t.p][v]
            for i in triple:
                u, _, dst = t.partner(cells, i)
                total += weights[u.p][dst[t.faces[i].index(v)]]
            vals.add(total)
    print("Vertex weights:", sorted(x.box().digits(10) for x in vals))
    assert len(vals) == 3 and all((x - K(1307) / 1000).sign() > 0 for x in vals)


def dual(cells):
    for s, gain, weight in [(0, 2190, 1104), (30, 1160, 1228)]:
        margins = []
        for t in cells.values():
            total = K()
            for tri in t.triples:
                axes = [t.r[j] for j in tri]
                v = K(abs(determinant(*axes))) / 6
                total += v
                edges = [sub(x, y) for x, y in combinations([D] + axes, 2)]
                for x, y in combinations([D] + axes, 2):
                    ends = {representative(add(t.p, a)) for a in (x, y)}
                    assert ends == ({D, T} if sq(sub(x, y)) == 5 else {T})
                prices = [(price(sq(d), D) + price(sq(d), T)) / 2 for d in edges]
                rows = []
                for a in range(9):
                    i, j = divmod(a, 3)
                    row = []
                    for b in range(a + 1):
                        k, l = divmod(b, 3)
                        slopes = sum(
                            c * d[j] * d[l] * (int(i == k) - K(d[i] * d[k]) / sq(d))
                            for d, c in zip(edges, prices)
                        )
                        err = K(sum(d[j] * d[l] for d in edges) * int(i == k)) / 20
                        null = int(i == l and j == k) - int(i == j and k == l)
                        cost = gain * (int(a == b) + s * err / 16) + weight * null
                        row.append((slopes - v * cost / 100000).box())
                    rows.append(row)
                margins.append(positive(rows, "dual", False))
            assert (total - 28).sign() >= 0
        assert len(margins) == 44
        print("Sites s=", s, len(margins), "matrices, pivots >=", min(margins), "* 1e-8")


if __name__ == "__main__":
    prototypes = build(False)
    multipliers = stationary(prototypes, False)
    vertex_mass(prototypes, {p: local(prototypes, t, multipliers) for p, t in prototypes.items()})
    dual(prototypes)
    # Outward rounding of the two straight lines for reciprocal constants.
    assert 331 * 1307 * 370 > 16 * 1000 * 10000
    assert 457 * 1307 * 268 > 16 * 1000 * 10000
    assert 105 * 7 * 219 > 16 * 10000
    assert 198 * 7 * 116 > 16 * 10000
