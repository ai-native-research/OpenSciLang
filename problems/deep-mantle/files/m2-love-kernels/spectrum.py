"""Characteristic equation check for selected spheroidal frequencies.

Interval multiple shooting for the same density boxes as twins.py.
See spectrum.md. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from flint import arb, arb_mat, arb_poly, ctx, fmpq, fmpq_mat
from kernel import Transfer, ode, radius
from twins import CASES, certify


def solids(deg, r, d, p, s, gravity, a, b, centre=False, factor=None):
    # t,s scaled as in enclose.py. a=pi*D and b=a*omega^2.
    j = deg * (deg + 1)
    h = d * p**2
    mu = d * s**2
    l = h - 2 * mu
    k = ode.SCALE
    one, z = 1 + r * 0, r * 0
    m = gravity
    g = one if centre else r**3
    v = h * d * r**2
    y = 4 * l * mu + 2 * mu * h
    inv = 1
    if factor is not None:
        d = d * factor
        v = v * factor
        y = y * factor
        inv = 1 / factor
    else:
        factor = 1
    return [
        (h, [-2 * l, z, one * (k * inv), z, j * l, z]),
        (one, [-3 * d, -one, z, one, z, z]),
        (
            h * k * g,
            [
                2 * y * g - v * (4 * m * a + g * b),
                z,
                (2 * l - h) * k * g,
                v * g * a,
                -j * y * g + j * v * m * a,
                j * h * k * g,
            ],
        ),
        (one, [z, j * one, z, -2 * one, 3 * j * d, z]),
        (mu, [-mu, z, z, z, mu, one * (k * inv)]),
        (
            h * k * g,
            [
                -y * g + v * m * a,
                v * g * a,
                -l * k * g,
                z,
                ((2 * j * l * mu + 2 * (j - 1) * mu * h) * factor - b * v) * g,
                -2 * k * h * g,
            ],
        ),
    ]


def fluid(deg, r, d, p, dr, m, w):
    j = deg * (deg + 1)
    den = p**2 * r**3
    z, one = r * 0, 1 + r * 0
    q = r**2 * (arb.pi() * ode.D)
    u = q * m
    h = q * r**3
    t = u * d + r * dr * den
    b = den * d * r**3 * w
    return [
        (den, [u - 2 * den, h, j * den - h * w, z]),
        (one, [z, -one, z, one]),
        (b, [b + t * m, t * r**3, -b - t * r**3 * w, z]),
        (den, [-3 * (r * dr * den + d * u), j * den - 3 * d * h, 3 * d * h * w, -2 * den]),
    ]


def scale(rows, deg):
    # Change variables by a fixed diagonal similarity in the recurrence.
    ell = fmpq(deg)
    diag = [1, 1, 1 / ell, 1 / ell, ell, 1] if len(rows) == 6 else [1, 1, ell, 1 / ell]
    return [
        (d, [u * (diag[i] * fmpq(1) / diag[j]) for j, u in enumerate(line)])
        for i, (d, line) in enumerate(rows)
    ]


def original(m, deg):
    diag = (
        [1, 1, fmpq(deg), fmpq(deg), fmpq(1, deg), 1]
        if m.nrows() == 6
        else [1, 1, fmpq(1, deg), fmpq(deg)]
    )
    return arb_mat(
        [
            [
                m[i, j] * diag[i] / (diag[j] if m.ncols() == m.nrows() else 1)
                for j in range(m.ncols())
            ]
            for i in range(m.nrows())
        ]
    )


def central(layer, deg, w, N):
    _, end, d, p, s, m = layer
    X = ode.X
    r = end * X
    g, rem = divmod(m, X**3)
    assert rem.is_zero()

    def coeff(a, b):
        args = [r, d(r), p(r), s(r), g(r)]
        mat = fmpq_mat
        if isinstance(a, arb):
            mat = arb_mat
            args = [arb_poly(t) for t in args]
        return ode.poles(scale(solids(deg, *args, a, b, True), deg), mat)

    unit = ode.identity(6, fmpq_mat)
    lo = deg - 1
    e0, h0 = coeff(0, 0)
    assert e0[0].charpoly() == (X + deg + 2) ** 2 * (X + deg) * (X - lo) ** 2 * (X - (deg + 1))
    _, u = ode.solve_resonant(lo * unit - e0[0], fmpq_mat(6, 1))
    assert u.ncols() == 2
    nexts = []
    for aa, bb in [(0, 0), (1, 0), (0, 1)]:
        e, h = coeff(aa, bb)
        assert h == h0 and e[0] == e0[0] and not any(e[1::2] + h[1::2])
        y, z = ode.solve_resonant((lo + 2) * unit - e[0], (e[2] - lo * h[2]) * u)
        assert z.ncols() == 1
        nexts.append(arb_mat(y))
    c1, c2, c3 = nexts
    k = arb.pi() * ode.D
    v = c1 + (c2 - c1) * k + (c3 - c1) * (w * k)

    def join(a, b):
        return arb_mat([i + j for i, j in zip(a.tolist(), b.tolist(), strict=True)])

    y = [arb_mat(6, 3) for i in range(lo + 3)]
    y[lo] = join(arb_mat(u), arb_mat(6, 1))
    y[lo + 2] = join(v, arb_mat(z))
    e, h = coeff(k, k * w)
    unit = ode.identity(6)
    for n in range(lo + 3, N + 1):
        rhs = arb_mat(6, 3)
        if (n - lo) % 2 == 0:
            for i in range(2, min(n + 1, len(e)), 2):
                rhs += (e[i] - h[i] * (n - i)) * y[n - i]
            rhs = (n * unit - e[0]).solve(rhs)
        y.append(rhs)
    return original(ode.tail_end(y, e, h, True, N)[0], deg)


def step(layer, l, r, deg, w, N, isfluid):
    x = arb_poly([l, r - l])
    d, p, s = [arb_poly(v)(x) for v in layer[2:5]]
    factor = None
    if isinstance(layer[-1], tuple):
        primitive, initial, factor = layer[-1]
        m = (arb_poly(primitive)(x) - primitive(layer[0])) * factor + initial
    else:
        m = arb_poly(layer[-1])(x)
    k = arb.pi() * ode.D
    if isfluid:
        rows = fluid(deg, x, d, p, arb_poly(layer[2].derivative())(x), m, w)
    else:
        rows = solids(deg, x, d, p, s, m, k, k * w, factor=factor)
    a, b = ode.poles(
        [(x * t, [u * (r - l) for u in line]) for t, line in scale(rows, deg)], arb_mat
    )
    n = len(rows)
    y = [ode.identity(n)]
    for i in range(1, N + 1):
        rhs = arb_mat(n, n)
        for j in range(1, min(i, len(a)) + 1):
            c = a[j - 1] if j == len(a) else a[j - 1] - (i - j) * b[j]
            rhs += c * y[i - j]
        y.append(rhs / i)
    result, alpha, _ = ode.tail_end(y, a, b, False, N)
    return original(result, deg), alpha


def omega(f):
    return 3 * arb.pi() * (arb(f) / 1000000) ** 2 / (ode.GNEWTON * ode.DENSITY)


def matrices(deg, f, heights, scales, N=70, div=21, split=1):
    d = ode.materials()
    w = omega(f)
    a = d[0][1] / split
    first = central((0, a, *d[0][2:]), deg, w, 256)
    wet = []
    dry = []

    def prop(layer, liq, buf):
        a, b = layer[:2]
        size = int(((b - a) * div / a).ceil())
        width = (b - a) / size
        for i in range(size):
            t, _ = step(layer, a + i * width, a + (i + 1) * width, deg, w, N, liq)
            buf.append(t)

    core = []
    if split != 1:
        while a < d[0][1]:
            b = min(2 * a, d[0][1])
            prop((a, b, *d[0][2:]), False, core)
            a = b
        first = first, core
    prop(d[1], True, wet)
    start = d[1][1]
    edges = list(map(radius, heights[1:]))
    mass = arb(d[1][-1](start))
    for stop in sorted(set(edges) | {layer[1] for layer in d[2:]}):
        factor = next((a for h, a in zip(edges, scales, strict=True) if start < h), arb(1))
        assert factor > 0
        _, _, rho, p, s, m = next(layer for layer in d[2:] if start < layer[1])
        prop((start, stop, rho, p, s, (m, mass, factor)), False, dry)
        mass += (m(stop) - m(start)) * factor
        start = stop

    def side(x):
        rho = d[1][2](x)
        c = arb.pi() * ode.D * rho * x**2 / ode.SCALE
        a = c * d[1][-1](x) / x**3
        return arb_mat([[1, 0, 0, 0], [0, 1, 0, 0], [a, c, -c * w, 0], [3 * rho, 0, 0, 1]])

    return first, wet, dry, side(d[1][0]), side(d[1][1])


def assemble(deg, first, wet, dry, inner, outer, constrained=True):
    # Set U(CMB) = 1 and return row for the traction jump there.
    core = []
    if isinstance(first, tuple):
        initial, core = first
        first = ode.identity(6)
    offset = 6 * (1 + len(core)) if core else 0
    i = 3 + offset + 4 * (len(wet) + 1)
    n = i + 6 * (len(dry) + 1)
    mat = arb_mat(n, n)
    rhs = arb_mat(n, 1)

    def put(r, c, u):
        for j in range(u.nrows()):
            for k in range(u.ncols()):
                mat[r + j, c + k] = u[j, k]

    if core:
        put(0, 0, -initial)
        put(0, 3, ode.identity(6))
        for j, t in enumerate(core):
            put(6 * (j + 1), 3 + 6 * j, -t)
            put(6 * (j + 1), 3 + 6 * (j + 1), ode.identity(6))
    c = offset - 3 if core else 0
    put(offset, c, arb_mat(first.tolist()[:4]))
    put(offset, offset + 3, -inner)
    put(offset + 4, c, arb_mat([first.tolist()[5]]))
    row = offset + 5
    for j in range(len(wet)):
        put(row, offset + 3 + 4 * j, -wet[j])
        put(row, offset + 3 + 4 * (j + 1), ode.identity(4))
        row += 4
    put(row, i - 4, outer)
    put(row, i, -ode.identity(4))
    mat[row + 4, i + 5] = 1
    jump = arb_mat([mat.tolist()[row + 2]])
    if constrained:
        for k in range(i - 4, i + 4):
            mat[row + 2, k] = int(k == i)
        rhs[row + 2, 0] = 1
    row += 5
    for j in range(len(dry)):
        put(row, i + 6 * j, -dry[j])
        put(row, i + 6 * (j + 1), ode.identity(6))
        row += 6
    assert row == n - 3
    mat[n - 3, n - 4] = 1
    mat[n - 2, n - 1] = 1
    mat[n - 1, n - 3] = 1
    mat[n - 1, n - 5] = deg + 1
    return mat, rhs, jump


def nonsingular(deg, params, fixed):
    import numpy as np

    a, _, _ = assemble(deg, *params, constrained=fixed)
    n = a.ncols()
    numerical = np.array([[float(x) for x in row] for row in a.tolist()])
    b = arb_mat(np.linalg.inv(numerical).tolist())
    err = ode.identity(n) - b * a
    bound = arb_mat([[v.abs_upper() for v in row] for row in err.tolist()])
    q = np.array([[float(v) for v in row] for row in bound.tolist()])
    x = np.ones(n)
    for _ in range(25):
        x = q.dot(x)
        x = x / x.max() + 1e-12
    if not np.all(np.isfinite(x)) or not np.all(x > 0):
        raise ValueError("too wide")
    u = arb_mat([[float(v)] for v in x])
    assert all(v.is_finite() and v > 0 for v in u.entries())
    t = bound * u
    return max(
        (value / weight).upper() for value, weight in zip(t.entries(), u.entries(), strict=True)
    )


def impedance(deg, params):
    first, wet, dry, inner, outer = params

    # At a point condense the interior steps before solving.
    def product(ts):
        v = ts[0]
        for t in ts[1:]:
            v = t * v
        return [v]

    mat, rhs, row = assemble(deg, first, product(wet), product(dry), inner, outer)
    assert abs(mat.det()) > 0
    return (row * mat.solve(rhs))[0, 0]


# Initial centres (microhertz), rounded from the separate spectral element solve.
GUESSES = {
    26: {
        391: ("5642.997058639", "5642.960404263"),
        667: ("5641.855451596", "5644.047158083"),
        1050: ("5639.899796845", "5646.005785455"),
    },
    11: {
        391: ("2359.585424413", "2359.552335177"),
        667: ("2359.612904075", "2359.499362330"),
        1050: ("2359.756118223", "2359.341337404"),
    },
}


def proof(deg, top, x, alternate=False):
    edges, amp, trial = CASES[top]
    coeff = [arb(amp)] + [amp * t for t in x.entries()]
    if len(edges) == 7:
        coeff.append(-arb(amp * trial))

    def scales(t):
        return [1 + t * q for q in coeff]

    def value(t, f):
        return impedance(
            deg, matrices(deg, f, edges, scales(t), *((78, 24) if alternate else (70, 21)))
        )

    def root(sign, guess):
        # Secant refinement not used in verification.
        l = arb(guess)
        y = value(sign, l)
        delta = arb("1e-5")
        slope = (value(sign, l + delta) - y) / delta
        m = (l - y / slope).mid()
        e = arb(2) ** -40
        low, high = m - e, m + e
        assert value(sign, low) > 0 and value(sign, high) < 0
        return m + arb(0, e)

    plus, minus = [root(s, g) for s, g in zip((1, -1), GUESSES[deg][top], strict=True)]
    left, right = (5633, 5653) if deg == 26 else (2355, 2364)
    assert left < plus < right and left < minus < right
    print(
        "degree",
        deg,
        top,
        "two roots",
        plus.str(17),
        minus.str(17),
        "difference",
        (plus - minus).str(13),
        flush=True,
    )
    if deg == 26 and top == 391:
        # The root stays on one branch, but need not be monotone in t.
        jumps = [value(t, 5643) for t in (0, fmpq(1, 2), 1)]
        assert jumps[0] < 0 and jumps[1] > 0 and jumps[2] < 0
        print("reaction at 5643, t=0,1/2,1", *[z.str(12) for z in jumps])
    ctx.prec = 192 if alternate else 144

    def cover(f, width, fixed, n):
        count = 0
        worst = arb(0)
        todo = [(fmpq(-1) + fmpq(2 * j + 1, n), fmpq(1, n)) for j in range(n)]
        while todo:
            mid, h = todo.pop()
            profile = scales(arb(mid) + arb(0, arb(h).upper()))
            freq = arb(f) + arb(0, arb(width).upper())
            a = matrices(deg, freq, edges, profile, *((69, 19, 4) if alternate else (60, 17, 4)))
            q = nonsingular(deg, a, fixed)
            if q < arb("0.99"):
                worst = max(worst, q)
                count += 1
            else:
                assert h > fmpq(1, 128)
                todo.extend([(mid - h / 2, h / 2), (mid + h / 2, h / 2)])
        print(
            "  ",
            f,
            width,
            "constrained",
            fixed,
            "t boxes",
            count,
            "norm max",
            worst.str(7),
            flush=True,
        )

    panels = 4 if deg == 26 else 1
    radius_f = fmpq(right - left, 2 * panels)
    for j in range(panels):
        cover(left + (2 * j + 1) * radius_f, radius_f, True, 4 if deg == 26 else 1)
    for f in [left, right]:
        cover(f, 0, False, 16 if deg == 26 else 6)


def main():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--second", action="store_true")
    p.add_argument("--all", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise ValueError("assertions required")
    for top in list(CASES) if args.all else [1050]:
        obj = Transfer(384, 97, 33) if args.second else Transfer()
        x = certify(obj, top)
        for deg in (26, 11):
            ctx.prec = 288 if args.second else 224
            proof(deg, top, x, args.second)


if __name__ == "__main__":
    main()
