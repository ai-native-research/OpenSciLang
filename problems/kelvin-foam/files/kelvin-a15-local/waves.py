"""Volume, mass and stiffness bounds for the interpolation in periods.md.
Original attachment by dainuofei, CC BY 4.0. Python 3.9+ standard library.
"""

from itertools import combinations

from a15 import (
    AXES,
    GROUP,
    SITES,
    act,
    build,
    cross,
    cycle,
    determinant,
    dot,
    image,
    mean,
    mod4,
    mul,
    sq,
    sub,
    vector_area,
    vsum,
    xyz,
)
from exact import K, positive


def unit(n, i):
    return tuple(K(int(j == i)) for j in range(n))


def moments(cells):
    """Check the first volume moments and the constant-mode denominator."""
    total = [[K() for _ in AXES] for _ in AXES]
    for p, example in SITES.items():
        t = cells[example]
        g = next(g for g in GROUP if mod4(act(g, example)) == p)
        first = [[K() for _ in AXES] for _ in AXES]
        for face, r, b in zip(t.faces, t.r, t.B):
            # gamma = area / |r|. Integrate the first moment by a triangular
            # fan, with the same division by |r|. This is not a vertex mean.
            gamma = dot(b, r) / sq(r)
            masses, terms = [], []
            for a, h in zip(face[1:-1], face[2:]):
                triangle = [t.x[v] for v in (face[0], a, h)]
                mass = dot(vector_area(triangle), r) / sq(r)
                assert mass.sign() > 0
                masses.append(mass)
                terms.append(mul(mass, mean(triangle)))
            assert sum(masses) == gamma
            z = image(g, vsum(terms))
            d = image(g, r)
            for i in AXES:
                for j in AXES:
                    first[i][j] += d[i] * z[j]
                    total[i][j] += gamma * d[i] * d[j]
        assert all(first[i][j] == 8 * int(i == j) for i in AXES for j in AXES)
    assert all(total[i][j] == 128 * int(i == j) for i in AXES for j in AXES)
    print("Volume moments: 8 I per cell, directed sum 128 I")


def dual_checks(t, stiff):
    """Transfer a gradient bound to the site coordinates, without weights."""
    n = len(t.x)
    # 19*stiffness + translation penalty - sum_f (m_f/2) |L_f(u)|^2
    M = [
        [(19 * stiff[i // 3][j // 3] + 1 if i % 3 == j % 3 else K()) for j in range(i + 1)]
        for i in range(3 * n)
    ]
    for face, r in zip(t.faces, t.r):
        m = len(face)
        z = mean([t.x[a] for a in face])
        X = [sub(t.x[a], z) for a in face]
        S = [[r[i] * r[j] + sum(x[i] * x[j] for x in X) for j in AXES] for i in AXES]
        h = {a: xyz(S, x) for a, x in zip(face, X)}
        for a in face:
            for b in face:
                if b <= a:
                    c = m * dot(h[a], h[b]) / 2
                    for i in AXES:
                        for j in AXES:
                            if (a, i) >= (b, j):
                                M[3 * a + i][3 * b + j] -= c * r[i] * r[j]
    positive([[a.box() for a in row] for row in M], t.gname + " face slopes")
    # All dual tetrahedra incident on this site. Check
    # 0.34 sum_e |P_e G d_e|^2 >= vol |G - (tr G) I/3|^2.
    total = K()
    margins = []
    for tri in t.triples:
        R = [t.r[i] for i in tri]
        v = K(abs(determinant(*R))) / 6
        total += v
        edges = [sub(a, b) for a, b in combinations([(0, 0, 0)] + R, 2)]
        H = []
        for a in range(9):
            i, j = divmod(a, 3)
            row = []
            for b in range(a + 1):
                k, l = divmod(b, 3)
                s = sum(d[j] * d[l] * (int(i == k) - K(d[i] * d[k]) / sq(d)) for d in edges)
                # Add (tr G)^2 to remove the exact scalar nullspace.
                w = K(int(i == j and k == l))
                row.append((K(34) * s / 100 - v * (int(a == b) - w / 3) + w).box())
            H.append(row)
        margins.append(positive(H, "dual", False))
    assert (total - K(28)).sign() >= 0
    print(t.gname, "dual star", total, "all 9x9 pivots >=", min(margins), "* 1e-8")


def check(t):
    n, x = len(t.x), t.x
    e = [unit(n, i) for i in range(n)]
    y, w = mean(x), mean(e)
    mass = [[K() for i in range(j + 1)] for j in range(n)]
    stiff = [[K() for i in range(j + 1)] for j in range(n)]
    total = K()
    count = 0
    for face in t.faces:
        z = mean([x[i] for i in face])
        h = mean([e[i] for i in face])
        for a, b in cycle(face):
            # rows are the three edges from the cell center
            R = [sub(q, y) for q in (z, x[a], x[b])]
            d = determinant(*R)
            vol = d / 6
            assert (vol - K(72) / 1000).sign() == 1
            total += vol
            count += 1
            B = [w, h, e[a], e[b]]
            Y = [sub(row, w) for row in B[1:]]
            # rows of the gradient of all scalar nodal basis functions
            # If R has rows r_i then R^{-1} has columns r_j cross r_k / d.
            cof = [cross(R[i - 2], R[i - 1]) for i in AXES]
            G = [mul(1 / d, [dot(row, col) for col in zip(*Y)]) for row in zip(*cof)]
            assert all(
                tuple(dot(row, col) for col in zip(*G)) == target for row, target in zip(R, Y)
            )
            gradients = list(zip(*G))
            nodal = list(zip(*B))
            means4 = list(map(sum, nodal))
            for i in range(n):
                for j in range(i + 1):
                    stiff[i][j] += vol * dot(gradients[i], gradients[j])
                    mass[i][j] += vol * (dot(nodal[i], nodal[j]) + means4[i] * means4[j]) / 20
    assert total == 8
    dual_checks(t, stiff)
    print(t.gname, count, "tetrahedra, volume > 0.072 each")
    for i in range(n):
        stiff[i][i] -= K(9) / 5
        mass[i][i] -= K(1) / 25
    positive([[-a.box() for a in row] for row in stiff], t.gname + " 1.8 I - stiffness")
    positive([[a.box() for a in row] for row in mass], t.gname + " mass - 0.04 I")


if __name__ == "__main__":
    prototypes = build(False)
    moments(prototypes)
    for prototype in prototypes.values():
        check(prototype)
