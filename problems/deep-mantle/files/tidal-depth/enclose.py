"""Finite-energy nonresonance and limiting layer constants for l=2.

Exact input decimals from earth.py. No numerical fields or reference
answers are read. See stability.md for equations and tail bounds.
dainuofei with OpenAI Codex (GPT-6). CC BY 4.0.
"""

import argparse
import itertools
from fractions import Fraction

from earth import D0, M2, PREM, G, R
from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_mat, fmpq_poly


def rational(x):
    return fmpq(str(Fraction(str(x))))


RADIUS = rational(R)
DENSITY = rational(D0)
GNEWTON = rational(G)
LOAD = rational(M2)
D = 4 * GNEWTON * DENSITY * RADIUS**2 / 3  # pi*D = 1/modulus scale
W = 3 * (LOAD / 86400) ** 2 / (GNEWTON * DENSITY)  # pi*W = omega^2
SCALE = 100
X = fmpq_poly([0, 1])
LOW, HIGH = (fmpq(h) / RADIUS for h in (3671, 3680))


def materials():
    mass = start = fmpq(0)
    rows = []
    for high, den, vp, vs in PREM:
        end = rational(high) / RADIUS
        rho, p, s = [fmpq_poly(list(map(rational, line))) for line in (den, vp, vs)]
        rho = rho * 1000 / DENSITY
        primitive = (3 * X**2 * rho).integral()
        m = primitive + mass - primitive(start)
        rows.append((start, end, rho, p, s, m))
        mass = m(end)
        start = end
    return rows


def solid(r, rho, vp, vs, m, pi, center=False):
    # dot y = A y / B row by row; g/r = num/den.
    # y = (U, P/r, pi*D*t/SCALE, f/r, V, pi*D*s_t/SCALE)
    one, z = r * 0 + 1, r * 0
    num, den = (m, one) if center else (m, r**3)
    h = rho * vp**2
    mu = rho * vs**2
    lam = h - 2 * mu
    a = SCALE
    t = h * D * pi * rho * r**2
    omg = pi * W
    b = 4 * lam * mu + 2 * mu * h
    return [
        (h, [-2 * lam, z, one * a, z, 6 * lam, z]),
        (one, [-3 * rho, -one, z, one, z, z]),
        (
            h * a * den,
            [
                2 * b * den - t * (4 * num + den * omg),
                z,
                (2 * lam - h) * a * den,
                t * den,
                -6 * b * den + 6 * t * num,
                6 * h * a * den,
            ],
        ),
        (one, [z, 6 * one, z, -2 * one, 18 * rho, z]),
        (mu, [-mu, z, z, z, mu, one * a]),
        (
            h * a * den,
            [
                -b * den + t * num,
                t * den,
                -lam * a * den,
                z,
                (12 * lam * mu + 10 * mu * h - t * omg) * den,
                -2 * a * h * den,
            ],
        ),
    ]


def liquid(r, rho, vp, drho, m):
    # y = (U, P/r, V, P'). Use the derivative of the algebraic V equation.
    one, z = r * 0 + 1, r * 0
    omg = arb.pi() * W
    v2 = vp**2
    den = v2 * r**3
    factor = r**2 * (arb.pi() * D)
    num = factor * m
    h = factor * r**3
    t = num * rho + r * drho * den
    b = den * rho * r**3 * omg
    return [
        (den, [num - 2 * den, h, 6 * den - h * omg, z]),
        (one, [z, -one, z, one]),
        (b, [b + t * m, t * r**3, -b - t * r**3 * omg, z]),
        (
            den,
            [-3 * (r * drho * den + rho * num), 6 * den - 3 * rho * h, 3 * rho * h * omg, -2 * den],
        ),
    ]


def identity(n, mat=arb_mat):
    return mat([[int(i == j) for j in range(n)] for i in range(n)])


def poles(rows, mat):
    """Matrices for (sum B_j z^j) y' = (sum A_j z^j) y."""
    n = len(rows)
    a, b = [], []
    size = max(len(p) for d, ps in rows for p in [d, *ps])
    for k in range(size):
        a.append(mat([[p[k] / d[0] for p in ps] for d, ps in rows]))
        b.append(
            mat([[d[k] / d[0] if i == j else 0 for j in range(n)] for i, (d, _) in enumerate(rows)])
        )
    return a, b


def solve_resonant(mat, rhs):
    """Solve for all columns, returning also an exact null basis."""
    n = mat.nrows()
    a, rank = fmpq_mat(
        [row + other for row, other in zip(mat.tolist(), rhs.tolist(), strict=True)]
    ).rref()
    assert rank == mat.rank()
    pivots = [next(j for j in range(n) if a[i, j]) for i in range(rank)]
    free = [j for j in range(n) if j not in pivots]
    x = fmpq_mat(n, rhs.ncols())
    null = fmpq_mat(n, len(free))
    for j, k in enumerate(free):
        null[k, j] = 1
    for i, k in enumerate(pivots):
        for j in range(rhs.ncols()):
            x[k, j] = a[i, n + j]
        for j, l in enumerate(free):
            null[k, j] = -a[i, l]
    return x, null


def norm(m):
    vals = [sum(x.abs_upper() for x in row) for row in m.tolist()]
    return max(x.upper() for x in vals)


def padded(s, tail):
    return arb_mat([[x + arb(0, tail) for x in row] for row in s.tolist()])


def tail_end(y, a, b, center, degree):
    # Bound sum of norms of ALL remaining coefficients by a geometric sum.
    start = int(center)
    n = degree + 1
    scale = n - (norm(a[0]) if center else 0)
    assert scale > 0
    alpha = sum(norm(m) for m in a[start:]) / scale + n * sum(norm(m) for m in b[1:]) / scale
    assert alpha < 1, alpha
    size = len(a) - start
    prev = sum(norm(m) for m in y[-size:])
    tail = prev * alpha / (1 - alpha)
    return padded(sum(y[1:], y[0]), tail), alpha, (y, tail)


def center_series(layer, degree):
    _, a, rho, vp, vs, m = layer
    r = X * a
    g, rem = divmod(m, X**3)
    assert rem.is_zero()

    def system(pi):
        return solid(r, rho(r), vp(r), vs(r), g(r), pi, True)

    # At 1 and 3 use rational row reduction. At order 3 the forcing
    # depends polynomially on pi (degree <= 2); interpolate its solution.
    unit = identity(6, fmpq_mat)
    aa, bb = poles(system(fmpq(0)), fmpq_mat)
    assert aa[0].charpoly() == (X + 4) ** 2 * (X + 2) * (X - 1) ** 2 * (X - 3)
    _, leading = solve_resonant(unit - aa[0], fmpq_mat(6, 1))
    assert leading.ncols() == 2
    thirds = []
    for value in (0, 1, -1):
        e, h = poles(system(fmpq(value)), fmpq_mat)
        assert h == bb and aa[0] == e[0] and not any(e[1::2] + h[1::2])
        sol, other = solve_resonant(3 * unit - e[0], (e[2] - h[2]) * leading)
        assert other.ncols() == 1
        thirds.append(arb_mat(sol))
    q, l, mn = thirds
    p = arb.pi()
    third = q + (l - mn) * (p / 2) + (l + mn - 2 * q) * (p * p / 2)

    def join(x, y):
        return arb_mat([u + v for u, v in zip(x.tolist(), y.tolist(), strict=True)])

    y = [
        arb_mat(6, 3),
        join(arb_mat(leading), arb_mat(6, 1)),
        arb_mat(6, 3),
        join(third, arb_mat(other)),
    ]
    e, b = poles(solid(arb_poly(r), *(arb_poly(t(r)) for t in (rho, vp, vs, g)), p, True), arb_mat)
    unit = identity(6)
    for n in range(4, degree + 1):
        if n % 2:
            rhs = arb_mat(6, 3)
            for j in range(2, min(n + 1, len(e)), 2):
                rhs += (e[j] - b[j] * (n - j)) * y[n - j]
            y.append((unit * n - e[0]).solve(rhs))
        else:
            y.append(arb_mat(6, 3))
    return tail_end(y, e, b, True, degree)


def step(layer, left, right, degree):
    _, _, rho, vp, vs, m = layer
    h = right - left
    r = arb_poly([left, h])
    d, p, s, mass = [arb_poly(q)(r) for q in (rho, vp, vs, m)]
    if vs.is_zero():
        rows = liquid(r, d, p, arb_poly(rho.derivative())(r), mass)
    else:
        rows = solid(r, d, p, s, mass, arb.pi())
    a, b = poles([(r * den, [q * h for q in row]) for den, row in rows], arb_mat)
    dim = len(rows)
    y = [identity(dim)]
    for n in range(1, degree + 1):
        rhs = arb_mat(dim, dim)
        for j in range(1, min(n + 1, len(a) + 1)):
            op = a[j - 1] if j == len(a) else a[j - 1] - b[j] * (n - j)
            rhs += op * y[n - j]
        y.append(rhs / n)
    return tail_end(y, a, b, False, degree)


def check_positive(layer):
    low, high, rho, vp, vs, _ = layer
    # enclose on 32 subintervals (real, on one side of each jump)
    for i in range(32):
        half = arb((high - low) / 64)
        r = arb(low) + half * (2 * i + 1) + arb(0, half)
        d, p, s = [arb_poly(q)(r) for q in (rho, vp, vs)]
        assert d > 0 and p > 0 and p**2 > 2 * s**2
        if vs.is_zero():
            assert 6 * p**2 / (arb.pi() ** 2 * D * W * r * r) > 6
        else:
            assert s > 0


def propagate(layer, degree, div, series):
    low, high, _, _, vs, _ = layer
    edges = [low] + [x for x in (LOW, HIGH) if low < x < high] + [high]
    mat = identity(4 if vs.is_zero() else 6)
    worst = arb(0)
    n = 0
    for lft, rgt in itertools.pairwise(edges):
        size = int(((rgt - lft) * div / lft).ceil())
        n += size
        width = (rgt - lft) / size
        for j in range(size):
            left, right = lft + j * width, lft + (j + 1) * width
            t, alpha, poly = step(layer, left, right, degree)
            series.append((layer, left, right, poly, t))
            worst = max(worst, alpha.upper())
            mat = t * mat
    assert worst < 1
    print(
        "to",
        high * RADIUS,
        "steps",
        n,
        "alpha",
        worst.str(6),
        "max radius",
        max(x.rad() for x in mat.entries()).str(4),
    )
    return mat


def join(mat, col):
    return arb_mat([line + [int(i == col)] for i, line in enumerate(mat.tolist())])


def match(liquid_layer, first, f, mantle):
    a, b, rho, _, _, mass = liquid_layer
    k = arb.pi() * D
    w = arb.pi() * W
    ta = arb_mat(
        [
            [1, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, 0],
            [arb(mass(a) / a**3) / w, 1 / w, -SCALE / (k * w * rho(a) * a**2), 0, 0, 0],
            [-3 * rho(a), 0, 0, 1, 0, 0],
        ]
    )
    tb = arb_mat(
        [
            [1, 0, 0, 0],
            [0, 1, 0, 0],
            [
                k * rho(b) * mass(b) / (b * SCALE),
                k * rho(b) * b**2 / SCALE,
                -k * rho(b) * b**2 * w / SCALE,
                0,
            ],
            [3 * rho(b), 0, 0, 1],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        ]
    )
    # Three regular amplitudes + V on solid side of b.
    bottom = ta * first
    top = f * bottom
    rock = join(tb * top, 4)
    surf = mantle * rock
    end = arb_mat([[0, 0, SCALE / k, 0, 0, 0], [0, 3, 0, 1, 0, 0], [0, 0, 0, 0, 0, 1]]) * surf
    equations = arb_mat([first.tolist()[5] + [0]] + end.tolist())
    det = equations.det()
    print("det", det.str(22))
    assert abs(det) > 0
    coeff = equations.solve(arb_mat([[0, 0], [0, 1], [-5, 0], [0, 0]]))
    c = arb_mat(coeff.tolist()[:3])
    return first * c, bottom * c, top * c, rock * coeff, surf * coeff, c


def enclose(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--bits", type=int, default=288)
    parser.add_argument("--degree", type=int, default=80)
    parser.add_argument("--div", type=int, default=24)
    args = parser.parse_args(argv)
    if not __debug__ or min(args.degree - 20, args.div, args.bits - 64) < 1:
        raise ValueError("use assertions, degree>20, div>=1, bits>64")
    ctx.prec = args.bits
    rows = materials()
    for layer in rows:
        check_positive(layer)
    inner, alpha, base = center_series(rows[0], 200)
    series = [(rows[0], *rows[0][:2], base, inner)]
    print("center alpha", alpha.str(6))
    f = propagate(rows[1], args.degree, args.div, series)
    mantle = identity(6)
    for layer in rows[2:]:
        mantle = propagate(layer, args.degree, args.div, series) * mantle
    return rows, series, match(rows[1], inner, f, mantle)


if __name__ == "__main__":
    _, _, (sa, fa, fb, sb, top, c) = enclose()
    print("surface tide", top[0, 0].str(24))
    print("CMB tide", fb[0, 0].str(24))
