"""Separate controls for geometry, quotient ranks and second derivatives.
Uses the local coordinates and certificate constants. No third-party packages.
Original attachment by dainuofei, CC BY 4.0.
"""

from argparse import ArgumentParser
from itertools import combinations_with_replacement, product
from math import isqrt

from a15 import (
    AXES,
    GROUP,
    SITES,
    Cell,
    D,
    T,
    act,
    add,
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
from certificate import LINEAR, PRODUCT, SEEDS, copies, marks, matrix, stationary
from exact import I, K, U, sqrt_int

PRIME = 1000000007
assert all(PRIME % i for i in range(2, isqrt(PRIME) + 1))
ROOT = pow(2, (2 * PRIME - 1) // 3, PRIME)
assert pow(ROOT, 3, PRIME) == 2


def residue(z):
    a, b, d, e = z.data()
    return (a + ROOT * (b + ROOT * d)) * pow(e, -1, PRIME) % PRIME


def rank(rows, columns):
    echelon = {}
    for row in rows:
        v = {i: residue(x) for i, x in row.items() if i < columns and x}
        v = {i: a for i, a in v.items() if a}
        while v:
            k = min(v)
            if k not in echelon:
                inv = pow(v[k], -1, PRIME)
                echelon[k] = {i: x * inv % PRIME for i, x in v.items()}
                break
            a = v[k]
            for i, x in echelon[k].items():
                t = (v.get(i, 0) - a * x) % PRIME
                if t:
                    v[i] = t
                else:
                    v.pop(i, None)
    return len(echelon)


def ranks(cells, period):
    # Derivatives of vertex determinants, with no face normals as variables.
    size = period[0] * period[1] * period[2]
    box = mul(4, period)
    n = 138 * size
    vertices = {}
    planes, volumes = [], []

    def localize(x):
        lift = tuple(a.box().lo // (U * b) for a, b in zip(x, box))
        rem = sub(x, tuple(a * b for a, b in zip(lift, box)))
        assert all(a.sign() >= 0 and (b - a).sign() > 0 for a, b in zip(rem, box))
        return vertices.setdefault(rem, len(vertices)), lift

    def append(row, v, coef):
        k, lift = v
        for i, a in enumerate(coef):
            j = 3 * k + i
            row[j] = row.get(j, K()) + a
            for l, w in enumerate(lift):
                h = n + 3 * i + l
                row[h] = row.get(h, K()) + w * a

    for shift in product(*(range(a) for a in period)):
        for p0, center in SITES.items():
            t = cells[center]
            p = add(p0, mul(4, shift))
            g = next(g for g in GROUP if mod4(act(g, center)) == p0)
            # Local axes, transported to physical space. A global orientation
            # reversal of an individual volume row does not affect the rank.
            x = [image(g, z) for z in t.x]
            v = [localize(add(p, a)) for a in x]
            vol = {}
            for f, face in enumerate(t.faces):
                q = add(p, image(g, t.r[f]))
                q = tuple(a % b for a, b in zip(q, box))
                assert p != q
                a, b, d = face[:3]
                if p < q:
                    for j in face[3:]:
                        y, z, h = [sub(x[i], x[a]) for i in (b, d, j)]
                        normals = [cross(z, h), cross(h, y), cross(y, z)]
                        eq = {}
                        for i, w in zip((b, d, j), normals):
                            append(eq, v[i], w)
                        append(eq, v[a], mul(-1, vsum(normals)))
                        planes.append(eq)
                for i, j in zip(face[1:-1], face[2:]):
                    # 6 times the signed volume by a fan triangulation
                    for k, l, m in ((a, i, j), (i, j, a), (j, a, i)):
                        append(vol, v[k], cross(x[l], x[m]))
            volumes.append(vol)
    assert len(vertices) == 46 * size and len(planes) == 114 * size
    a = rank(planes, n + 9)
    b = rank(planes + volumes, n + 9)
    f = rank(planes + volumes, n)
    assert (a, b, f) == (106 * size - 4, 114 * size - 4, 114 * size - 5)
    print(
        "Rank mod",
        PRIME,
        period,
        "plane/free/fixed",
        a,
        b,
        f,
        "free after rigid quotient",
        n + 9 - b - 6,
    )


def evaluate(H, u):
    v = [z.box() for row in u for z in row]
    return sum(v[i] * (h[i] * v[i] + 2 * dot(h[:i], v[:i])) for i, h in enumerate(H))


def sample(cells, t, values, y):
    """Evaluate the extended local potential, retaining squared face areas."""
    areas2 = []
    e = I(0)
    for i, marked in enumerate(marks(t)):
        face = t.faces[i]
        a = [y[j] for j in face]
        b = vector_area(a)
        areas2.append(sq(b))
        e += values["p" + t.gname] * dot(b, mean(a)).box() / 3
        for name, row in marked.items():
            e += values[name] * dot(b, vsum(mul(w, q) for w, q in zip(row, a))).box()
    for name, seq, sign in copies(cells, t):

        def delta(key, seq=seq):
            a, b = [seq[int(j)] for j in key]
            return (sq(sub(y[a], y[b])) - sq(sub(t.x[a], t.x[b]))) / 2

        r = sum(values[name + key] * delta(key).box() for key in LINEAR[name])
        q = sum(a * delta(key[:2]) * delta(key[2:]) for key, a in PRODUCT[name].items())
        e += sign * (r + q.box() / 10000) / 2
    return areas2, e


def interpolation(cells, t, values, H, full):
    """Exact degree-4 interpolation, including directions outside planarity."""
    center = sample(cells, t, values, t.x)
    areas = [dot(r, b).box() / sqrt_int(sq(r)) for r, b in zip(t.r, t.B)]

    def compare(u):
        data = [
            sample(cells, t, values, [add(x, mul(s, v)) for x, v in zip(t.x, u)]) if s else center
            for s in (-2, -1, 0, 1, 2)
        ]

        def coeff(y):
            z, b, h, d, e = y
            return ((z - 8 * b + 8 * d - e) / 12, (-z + 16 * b - 30 * h + 16 * d - e) / 24)

        g, q = coeff([z[1] for z in data])
        for A, y in zip(areas, zip(*(z[0] for z in data))):
            a1, a2 = coeff(y)
            g += a1.box() / (4 * A)
            q += a2.box() / (4 * A) - (a1 * a1).box() / (16 * A * A * A)
        for err in (g, q - evaluate(H, u)):
            assert err.lo <= 0 <= err.hi and (err.hi - err.lo) * 10**45 < U

    for seed in (1, 2, 3):
        compare(
            [
                tuple(
                    K(((j ** (seed + 1) + 7 * a + 3 * j) % 13) - 6) / 6
                    for j in range(3 * a, 3 * a + 3)
                )
                for a in range(len(t.x))
            ]
        )
    print(t.gname, "3 off-constraint checks, enclosures of differences < 1e-45")
    if full:
        count = 0
        for i, j in combinations_with_replacement(range(len(H)), 2):
            # The diagonal tests use e_i, the rest use e_i + e_j.
            u = [[K(0), K(0), K(0)] for a in t.x]
            u[i // 3][i % 3] = u[j // 3][j % 3] = K(1)
            compare(u)
            count += 1
        print(t.gname, count, "coordinate tests, all differences enclosed within 1e-45")


def scalar_checks():
    """Check the numerical weakenings in local.md, gluing.md and periods.md.

    Decimal strings are exact rationals. Take 3 < pi < 22/7.
    """
    from fractions import Fraction as q

    from exact import c

    def above(x, y):
        assert x > y, (x, y)

    lo, hi = q(3), q(22, 7)
    s = q("1.733")
    above(s * s, 3)
    gap = (12 - 8 * c).box()
    assert (gap - 2 * sqrt_int(6) * 39 / 100).lo > 0
    assert (13 - 292 * sqrt_int(13) / 100 - I(4) / 100 - gap).lo > 0
    r = q("0.05")
    # (1.46/2 + (2.08 + r/2)/sqrt(5)) < 2 for the volume remainder
    above(5 * (2 - q("0.73")) ** 2, (q("2.08") + r / 2) ** 2)
    # Improved |V_1| <= ||u||^2, and cyclic-difference bounds.
    above(4 * 5 * (1 - q("0.73")), (q("2.08") + r / 2) ** 2)
    z = 16 * q(119, 125) ** 2 - 10
    above(z, 0)
    above(z * z, 20)
    above(4 * q(87, 100) ** 2, 3)

    # sin(theta)^2 <= z with positive cosine implies chord < d.
    def chord(z, d):
        above(1 - z, (1 - d * d / 2) ** 2)

    for mu, d in (("0.97", "0.052"), ("1.58", "0.041")):
        chord(r * r / q(mu), q(d))
    above(q("0.39"), q("0.052") * q("2.92") + 2 * r)
    above(q("0.57"), s * q("0.052"))
    above(q("0.071") ** 2, 2 * r * r)
    above(q("0.6") - 2 * q("0.041"), q(1, 2))
    above(q(2, 3) - 2 * q("0.052"), q(1, 2))
    # Labeled cells (gluing.md, §3).
    eps = q(1, 500)
    R = q("1.46")
    chord(6 * (R * eps) ** 2 / q("0.97"), q("0.008"))
    assert R * (eps + q("0.008")) == q("0.0146")
    above(q("1.5"), R * q("1.0146") / (1 - R * q("0.008")))
    above(q("0.0092"), s * R * eps / (q("0.57") - s * q("0.008")))
    above(q("0.39"), R * q("0.008") + q("0.0146") + q("0.0092"))
    above(q("0.01"), q("0.0092") + q("1.5") / 2000)
    above(r * r, 24 * q("0.01") ** 2)
    above(4 * lo * eps**3 / 3, q("0.00000003"))
    # Independently aligned cells (gluing.md, §4).
    f = q("1.01")
    above(1 - q("0.11") ** 2, (2 / f**2 - 1) ** 2)
    above(q("0.4") - f * 4 * eps / q("0.39"), q(3, 8))
    for w, d in (("0.8", "0.013"), ("0.1", "0.104")):
        above(q(d), f * 2 * eps / (q(w) * q("0.39")))
    above(q("1.2"), (q("0.3") + 6 * q("0.013")) * hi)
    above(q("0.8"), (4 * q("0.104") - q("0.2")) * hi)
    a, b = q("0.72"), q("0.87")
    above(a, 1 - 2 * q(3, 8) ** 2)
    above(b * b * (1 + q(3, 8)) / 2, a * a)
    above(a, 2 * b * b - 1)
    d = q("0.018")
    above(d, f * 2 * eps / q("0.234"))
    above(q("0.6"), (a + d) ** 2)
    den = q("0.57") - s * d
    above(q("0.084"), s * 13 * eps / den)
    above(q("0.39"), 2 * R * d + 13 * eps + q("0.084"))
    above(q("0.0065"), s * eps / den)
    above(r * r, 24 * q("0.0065") ** 2)
    # Use the full normal cones to enter the smaller radius.
    t2 = d * d / q("0.6")
    above(q("0.11") ** 2, t2)
    above(q("0.024") ** 2, f * f * t2)
    above(1 - q("0.71") ** 2, q("0.70") ** 2)
    above(1 - q("0.024") / q("0.70"), q("0.965"))
    bound = (32 / q("0.36") + 16 / q("0.29")) * (eps / q("0.965")) ** 2
    assert bound == q(6016, 9721989) < q("0.02488") ** 2 < q("0.025") ** 2
    above(lo / 6, q(1, 5))
    above(lo / (12 * (R + eps) ** 2), q(1, 10))
    # Fourier and finite-strain bounds (periods.md).
    assert q(4, 25) / (16 * 90) == q(1, 9000)
    above(q(28, 20) / (16 * 90 * q("1.5") * q("0.34") * 19), q(1, 10000))
    assert q("1.8") / q("0.072") * r * r == q(1, 16)
    above(5, (2 + q(1, 4) / q("1.7")) ** 2)
    assert q("0.002") / (5 * q("1.8")) == q(1, 4500)
    assert q("0.003") / (5 * q("1.8")) == q(1, 3000)
    print("Scalar bounds: geometry, remainders, cones, Fourier and finite strain")


def wrong_gluing(t, values):
    """Pair two B seeds with identical order, against the edge constraint."""
    order = SEEDS["B"][2]
    reflected = tuple(order[i] for i in (2, 1, 0, 4, 3))

    def first(seq, key):
        i, j = (seq[int(a)] for a in key)
        # Move vertex 1 along the x axis. Its tangential projection gives
        # the same derivative, since all reference differences are tangential.
        return (t.x[i][0] - t.x[j][0]) * (int(i == 1) - int(j == 1))

    error = sum(
        values["B" + k] * (first(order, k) - first(reflected, k)).box() for k in LINEAR["B"]
    )
    assert (error + I(161) / 1000).lo > 0 and (error + I(16) / 100).hi < 0
    print("Wrong B pairing, first derivative", error.digits(12))


def finite_control(cells, values):
    """Tilt the same two planes as the infinitesimal T control.
    Enclose an actual volume-8 root, independently of the Taylor estimate.
    """
    t = cells[T]
    assert t.r[9] == (1, -1, 2) and t.r[11] == (1, 1, 2)
    assert t.h[9] == t.h[11] == 3
    slope = [int(i == 9) - int(i == 11) for i in range(len(t.r))]
    r = [add(d, mul(K(j) / 100, (1, 0, -1))) for d, j in zip(t.r, slope)]
    assert vsum(r) == D
    # Every vertex has the form base + lambda * coeff.
    base, coeff = [], []
    for tri in t.triples:
        rows = [r[j] for j in tri]
        assert determinant(*rows)
        base.append(xyz(rows, [t.h[j] for j in tri]))
        coeff.append(xyz(rows, [K(abs(slope[j])) for j in tri]))

    def vertices(offset):
        return [add(x, mul(offset, z)) for x, z in zip(base, coeff)]

    def volume(offset):
        y = vertices(offset)
        return sum(dot(y[f[0]], vector_area([y[j] for j in f])) for f in t.faces) / 3

    a, b = -K(1) / 1000, K(1) / 1000
    # Affine slack in the offset, so endpoint tests cover the entire box.
    for offset in (a, b):
        y = vertices(offset)
        for i, face in enumerate(t.faces):
            h = t.h[i] + offset * abs(slope[i])
            assert h.sign() == 1
            for j, x in enumerate(y):
                assert (h - dot(r[i], x)).sign() == int(j not in face)
            assert dot(r[i], vector_area([y[j] for j in face])).sign() == 1
    assert (volume(a) - 8).sign() < 0 < (volume(b) - 8).sign()
    for _ in range(135):
        mid = (a + b) / 2
        if (volume(mid) - 8).sign() < 0:
            a = mid
        else:
            b = mid
    assert (volume(a) - 8).sign() < 0 < (volume(b) - 8).sign()
    offset = I(a.box().lo, b.box().hi)
    assert (offset.hi - offset.lo) * 10**42 < U
    y = [tuple(v.box() + offset * w.box() for v, w in zip(x, z)) for x, z in zip(base, coeff)]
    dist2 = sum(sq(sub(v, [z.box() for z in x])) for v, x in zip(y, t.x))
    assert (dist2 * 10**12 - 15634**2).hi < 0
    # Plane normals are constant in lambda, so |B| = B.r / |r|.
    area = I(0)
    for f, n, old, d in zip(t.faces, r, t.B, t.r):
        B = mul(I(1) / 2, vsum(cross(y[i], y[j]) for i, j in cycle(f)))
        length = I(isqrt(sq(n).box().lo * U), isqrt(sq(n).box().hi * U) + 1)
        oriented = dot(B, [v.box() for v in n])
        assert oriented.lo > 0
        area += (oriented / length - dot(old, d).box() / sqrt_int(sq(d))) / 2

    linear, products = I(0), I(0)
    for name, seq, sign in copies(cells, t):

        def delta(key, seq=seq):
            i, j = (seq[int(k)] for k in key)
            return (sq(sub(y[i], y[j])) - sq(sub(t.x[i], t.x[j])).box()) / 2

        linear += sign * sum(values[name + k] * delta(k) for k in LINEAR[name]) / 2
        products += (
            sign * sum(v * delta(k[:2]) * delta(k[2:]) for k, v in PRODUCT[name].items()) / 20000
        )
    drop = area + linear
    keep = drop + products
    assert area.lo > 0 and drop.hi < 0 and (keep - 3 * dist2 / 250).lo > 0
    print("T, two planes at 0.01, offset", offset.digits(22), "raw norm < 0.015634")
    print("half area, linear, products", *(z.digits(20) for z in (area, linear, products)))
    print("T, finite drop/keep", drop.digits(20), keep.digits(20))


def controls(full=False):
    scalar_checks()
    cells = build(False)
    for w in (K(), K(1) / 20):
        test = {p: Cell(p, w) for p in (D, T)}
        assert test[D].V == (5 + w) * (5 + w) * (5 + w) / 16
        assert 2 * test[D].V + 6 * test[T].V == 64
        assert test[D].V != 8 and test[T].V != 8
        for t in test.values():
            for i in range(len(t.faces)):
                t.partner(test, i)
        print("unequal volumes", w, test[D].V, test[T].V)
    values = stationary(cells, False)
    wrong_gluing(cells[T], values)
    finite_control(cells, values)
    zero = [I(0)] * 4
    raw = {p: matrix(cells, t, values, *zero, gauge=False) for p, t in cells.items()}
    for p, t in cells.items():
        interpolation(cells, t, values, raw[p], full)

    # Simple shear Id + s e_x e_y^T. Its cofactor acts exactly on all area vectors.
    lhs = rhs = I(0)
    for p0, p in SITES.items():
        t = cells[p]
        g = next(g for g in GROUP if mod4(act(g, p)) == p0)
        axis = tuple(int(g[0] == k + 1) - int(g[0] == -k - 1) for k in AXES)
        u = [mul(image(g, x)[1], axis) for x in t.x]
        lhs += 2 * evaluate(raw[p], u)
        for r, B in zip(t.r, t.B):
            m, h = sq(r), image(g, r)
            A = dot(r, B).box() / sqrt_int(m)
            rhs += A * h[0] ** 2 * (m - h[1] ** 2) / (2 * m * m)
    err = lhs - rhs
    assert lhs.lo > 0 and err.lo <= 0 <= err.hi and (err.hi - err.lo) * 10**45 < U
    print("affine shear F''", lhs.digits(12))

    # A single-cell tangent. Opposite signs on faces 9 and 11, zero flux.
    t = cells[T]
    u = []
    for tri, x in zip(t.triples, t.x):
        rhs = [(x[2] - x[0]) * (int(i == 9) - int(i == 11)) for i in tri]
        u.append(xyz([t.r[i] for i in tri], rhs))
    flux = K()
    for i, face in enumerate(t.faces):
        for a in face:
            x = t.x[a]
            assert dot(t.r[i], u[a]) == (x[2] - x[0]) * (int(i == 9) - int(i == 11))
        for a, b in zip(face[1:-1], face[2:]):
            tri = (face[0], a, b)
            area = vector_area([t.x[k] for k in tri])
            flux += dot(area, mean([u[k] for k in tri]))
    # Reflection in y=0 interchanges the two moving faces.
    mirror = (1, -2, 3)
    assert {image(mirror, t.x[j]) for j in t.faces[9]} == {t.x[j] for j in t.faces[11]}
    assert not flux
    bad = matrix(cells, t, values, *zero, with_products=False, gauge=False)
    a, b = evaluate(bad, u), evaluate(raw[T], u)
    assert a.hi < 0 < b.lo
    print("T, drop/keep products", a.digits(12), b.digits(12))

    for period in ((1, 1, 1), (2, 1, 1), (3, 1, 1), (2, 2, 2)):
        ranks(cells, period)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument(
        "--full",
        action="store_true",
        help="cross-check all directions e_i, e_i+e_j by interpolation",
    )
    controls(parser.parse_args().full)
