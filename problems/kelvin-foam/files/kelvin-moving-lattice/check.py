"""Rational checks for moving-lattice, by dainuofei with OpenAI Codex (GPT-6).
CC BY 4.0. Python >=3.9. No third-party packages or network.
The fixed-cell estimates are inputs. These checks do not validate the PDE.
"""

import json
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Please omit -O, the checks use assert statements.")


def numbers(s):
    return tuple(F(x) for x in s.split())


def lower(x, digits=6):
    q = x * (10**digits)
    n = q.numerator // q.denominator
    assert n >= 0
    return f"{n // 10**digits}.{n % 10**digits:0{digits}d}"


def upper(x, digits=6):
    q = x * (10**digits)
    n = -((-q.numerator) // q.denominator)
    return lower(F(n, 10**digits), digits)


def pair(lo, hi, digits=6):
    assert lo <= hi
    return "[" + lower(lo, digits) + ", " + upper(hi, digits) + "]"


Z0, Z1, M0, M1 = numbers("7.05111 7.05113 .59746 .72789")
TRACE = F("1.101") / Z0
DELTA = Z1 * F("3.025") ** 2 / 64 - 1


def trial(k, diagonal):
    """Return the trial coefficient independent of tau/Z and the scale."""
    if diagonal:
        assert k > F(".83")
        rho, b, m = numbers(".75 .02628 .02364")
        b = k * b / (k - F(".83"))
    else:
        assert k > 0
        rho, b, m = numbers(".875 .0228 .0271")
    a = (1 + DELTA) * rho**2 / 2 + b + k * m
    scale = rho / (2 * a)
    base = 1 - rho**2 / (4 * a)
    assert scale > 0 and a > 0
    assert (
        base
        == F(1, 2)
        + ((1 - rho * scale) ** 2 + DELTA * (rho * scale) ** 2) / 2
        + (b + k * m) * scale**2
    )
    return base, scale


def brackets():
    assert 4 * F("5.2883376287") / 3 > Z0
    assert 4 * F("5.2883403575") / 3 < Z1
    a, b, q = numbers(".776 1.19 27/73")
    oo, dd, vv = numbers(".975 2.061 1.522")
    o, xo = trial(oo, False)
    d, xd = trial(dd, True)
    vo, xvo = trial(vv, False)
    vd, xvd = trial(vv, True)
    assert 3 / (6 * vv) == 2 / (4 * vv)
    assert 3 / (6 * a) > 2 / (4 * b)
    half = F(1, 2)
    # eta lower/upper, affine lower/upper, minimum and maximum reduction.
    rows = {
        "off": (
            half - q * M1 / 2 - TRACE / (6 * a),
            o + TRACE / (6 * oo),
            half + M0 / 2,
            half + M1 / 2,
            F(".265"),
            F(".616"),
        ),
        "diagonal": (
            half - q * 3 * (1 - M0) / 4 - TRACE / (4 * b),
            d + TRACE / (4 * dd),
            half + 3 * (1 - M1) / 4,
            half + 3 * (1 - M0) / 4,
            F(".083"),
            F(".557"),
        ),
        "Voigt": (
            half - q * F(3, 10) - TRACE / (10 * a),
            (3 * vo + 2 * vd + TRACE / (2 * vv)) / 5,
            F(".8"),
            F(".8"),
            F(".242"),
            F(".539"),
        ),
    }
    for m in (M0, M1):
        assert 3 * (half + m / 2) + 2 * (half + 3 * (1 - m) / 4) == 4
    for lo, hi, f0, f1, min_drop, max_drop in rows.values():
        assert 0 < lo < hi < f0 <= f1 < 1
        assert min_drop < 1 - hi / f0 < 1 - lo / f1 < max_drop
    assert rows["Voigt"][0] > F(".3689")
    assert rows["Voigt"][1] < F(".6060")
    return rows, (xo, xd, xvo, xvd)


def report():
    rows, scales = brackets()
    print("Trial scales (floors at 8 places):", *(lower(s, 8) for s in scales))
    for name, (lo, hi, f0, f1, _, _) in rows.items():
        print(name)
        print("  eta =", pair(lo, hi), " affine =", pair(f0, f1))
        print("  reduction (%) =", pair(100 * (1 - hi / f0), 100 * (1 - lo / f1), 4))
        print(
            "  single C =",
            pair(lo * Z0 / 8, hi * Z1 / 8),
            " double 2C =",
            pair(lo * Z0 / 4, hi * Z1 / 4),
            " H =",
            pair(lo * Z0 / 2, hi * Z1 / 2),
        )
    for name, c44, cp in [
        ("Jeong Table 2 (curved, eps=.002)", F(".426904"), F(".445100")),
        ("GavinNull (Bloch, n=24, pi/16)", F(".42686031"), F(".44507198")),
    ]:
        v = (3 * c44 + 2 * cp) / 5
        print(name, "2*Voigt", pair(2 * v, 2 * v, 9))
        for key, c in zip(rows, (c44, cp, v)):
            lo, hi = rows[key][:2]
            assert lo * Z0 / 8 < c < hi * Z1 / 8
    assert rows["Voigt"][0] * Z0 / 4 < F(".8684") < rows["Voigt"][1] * Z1 / 4


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def norm2(x):
    return dot(x, x)


def cross(a, b):
    return tuple(a[i] * b[j] - a[j] * b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def matvec(m, v):
    return tuple(dot(r, v) for r in m)


def arms():
    """Use rays scaled by sqrt(3); compute normal squares with no square roots."""
    t = [v for v in product((-1, 1), repeat=3) if prod(v) == 1]
    assert all(dot(a, b) == -1 for a, b in combinations(t, 2))
    pairs = list(combinations(range(4), 2))

    def values(y):
        left = right = 0
        for i, j in pairs:
            diff = sub(y[i], y[j])
            w = cross(t[i], t[j])
            left += norm2(diff)
            right += F(dot(diff, w) ** 2, norm2(w))
        return left, right

    # e_i and e_i+e_j determine an arbitrary symmetric form on R^5.
    samples = [tuple(int(i == j) for i in range(5)) for j in range(5)]
    samples += [tuple(a + b for a, b in zip(x, y)) for x, y in combinations(samples, 2)]
    for a, b, r, s, h in samples:
        m = ((a, -h, s), (h, b, -r), (-s, r, -a - b))
        diag = a * a + b * b + (a + b) ** 2
        skew = 2 * (r * r + s * s + h * h)
        y = [matvec(m, x) for x in t]
        assert all(dot(p, q) == 0 for p, q in zip(y, t))
        assert tuple(sum(p[i] for p in y) for i in range(3)) == (0, 0, 0)
        left, right = values(y)
        assert (left, right) == (16 * (diag + skew), 12 * diag + 8 * skew)
        assert (left == 2 * right) == (diag == 0)
        assert values([sub(p, (7, -5, 13)) for p in y]) == (left, right)
    # Independently obtain each example ratio from the four displaced arms.
    # The formula in claim.json is neither evaluated nor used to form these sums.
    claim = json.loads(Path(__file__).with_name("claim.json").read_text(encoding="utf-8"))
    diag_reps = {0: (0, 0, 0), 2: (1, -1, 0), 6: (1, 1, -2)}
    axial_reps = {0: (0, 0, 0), F(1, 2): (F(1, 2), 0, 0), 2: (1, 0, 0), 6: (1, 1, 1)}
    for case in claim["cases"]:
        d, k, q = (F(case["inputs"][x]) for x in ("d", "k", "q"))
        if case["kind"] == "invalid":
            assert min(d, k, q) < 0 or d == k == 0
            continue
        diag, axial = diag_reps[d], axial_reps[k]
        assert norm2(diag) == d and sum(diag) == 0 and 2 * norm2(axial) == k
        y = []
        for v in t:
            spin = cross(axial, v)
            y.append(tuple(v[i] * diag[i] + spin[i] for i in range(3)))
        left, right = values(y)
        assert right > 0 and (left <= q * right) == case["expected"]
    print("Cases checked by direct coordinates:", len(claim["cases"]))
    loose = values([t[0], (0, 0, 0), (0, 0, 0), (0, 0, 0)])
    assert loose == (9, 0)
    print("Tetrahedral arms: 15 polarizations; sharp factor 2; free longitudinal motion", loose)


def transpose(m):
    return tuple(zip(*m))


def multiply(a, b):
    return tuple(matvec(transpose(b), row) for row in a)


def trace(m):
    return sum(m[i][i] for i in range(3))


def det(m):
    return dot(m[0], cross(m[1], m[2]))


def cofactor(m):
    return tuple(cross(m[i], m[j]) for i, j in ((1, 2), (2, 0), (0, 1)))


def stress():
    """Compare a polynomial cofactor calculation to the exponential formula."""
    I = tuple(tuple(int(i == j) for i in range(3)) for j in range(3))

    # Exact quadratic interpolation of det and cof even parts on a straight path.
    # Norm Hessian at a unit vector n: |v'|^2 + n.v'' - (n.v')^2.
    def line(m, z):
        return tuple(tuple(p + z * q for p, q in zip(u, v)) for u, v in zip(I, m))

    def case(m, n):
        assert norm2(n) == 1 and trace(m) == 0
        U, V = line(m, 1), line(m, -1)
        high, low = (matvec(cofactor(j), n) for j in (U, V))
        dv = tuple(F(x, 2) for x in sub(high, low))
        d2v = tuple(x + y - 2 * z for x, y, z in zip(high, low, n))
        det2 = det(U) + det(V) - 2
        assert det2 == -trace(multiply(m, m))
        assert dv == tuple(-x for x in matvec(transpose(m), n))
        straight = norm2(dv) + dot(n, d2v) - dot(n, dv) ** 2
        accel = multiply(m, m)
        exp = norm2(dv) + dot(n, matvec(accel, n)) - dot(n, matvec(m, n)) ** 2
        assert straight + trace(accel) - dot(n, matvec(accel, n)) == exp
        return straight, det2, exp

    # Eight trace-free generators and their pairwise sums.
    basis = [((1, 0, 0), (0, 0, 0), (0, 0, -1)), ((0, 0, 0), (0, 1, 0), (0, 0, -1))]
    for i, j in product(range(3), repeat=2):
        if i != j:
            basis.append(tuple(tuple(int((a, b) == (i, j)) for b in range(3)) for a in range(3)))
    mats = basis + [
        tuple(tuple(a + b for a, b in zip(u, v)) for u, v in zip(x, y))
        for x, y in combinations(basis, 2)
    ]
    rot = ((0, -1, 0), (1, 0, 0), (0, 0, 0))
    # Every frame has sum n n^T = I, so here Z = 1.
    oblique = tuple(tuple(F(a, 3) for a in row) for row in ((1, 2, 2), (2, 1, -2), (-2, 2, -1)))
    for frame in (I, oblique):
        assert multiply(transpose(frame), frame) == I
        for m in mats + [rot]:
            rows = [case(m, n) for n in frame]
            s2 = sum(F((m[i][j] + m[j][i]) ** 2, 4) for i, j in product(range(3), repeat=2))
            h = sum(z for _, _, z in rows)
            assert h == 2 * s2 - sum(dot(n, matvec(m, n)) ** 2 for n in frame)
            raw = sum(r[0] for r in rows)
            assert raw - 2 * rows[0][1] == h
            if m == rot:
                assert raw == 4 and h == 0
    print(
        "Cell stress: two frames, each with 36 polarizations plus a rotation; raw 4 -> constrained 0"
    )


if __name__ == "__main__":
    arms()
    stress()
    report()
