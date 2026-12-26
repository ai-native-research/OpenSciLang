"""Finite-amplitude and linear bounds need not agree.

The first target is the reference sphere. The other two compare opposite
perturbations of that sphere. See twins.md.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import sys
from fractions import Fraction

from flint import arb, arb_mat, fmpq
from kernel import Transfer, integrate, ode


def decimal(x):
    return fmpq(str(Fraction(str(x))))


def col(items):
    return arb_mat([[t] for t in items])


def linear_check(ps, H, direction, subdivisions):
    # Weak duality. Bound each short-cell integral by its width times
    # a pointwise supremum. No sign tests, candidate switches, or L1() calls.
    b = integrate(ps, 0, 100)[:4]
    num = abs(sum(u * t for u, t in zip(b, direction, strict=True)))
    den = arb(0)
    length = fmpq(0)
    count = 0
    for p in ps:
        left = max(fmpq(100), p.left)
        right = min(fmpq(H), p.right)
        if right <= left:
            continue
        poly = sum(x * y for x, y in zip(p.kernels[:4], direction, strict=True))
        n = int(((right - left) * subdivisions).ceil())
        h = (right - left) / n
        d = p.right - p.left
        radius = arb(0, arb(h / (2 * d)).upper())
        for i in range(n):
            c = arb((left + (2 * i + 1) * h / 2 - p.left) / d)
            den += h * poly(c + radius).abs_upper()
        length += n * h
        count += n
    assert length == H - 100 and den > 0
    lower = (num / den).lower()
    print(
        "linear bound",
        H,
        "cells",
        count,
        "numerator",
        num.str(12),
        "denominator at most",
        den.upper().str(12),
        "C >=",
        lower.str(15),
        flush=True,
    )
    return lower


def finite_check(tm, ref, limits, e, tail, start, symmetric, cap):
    # The first layer has density multiplier 1+e, the last layers beyond
    # the four unknowns have fixed ratios. In the symmetric case also use
    # 1-e with opposite signs everywhere. Otherwise compare with PREM.
    edges = list(map(decimal, limits))
    e = decimal(e)
    tail = list(map(decimal, tail))

    def state(x, sgn):
        factors = [1 + sgn * e * v for v in [arb(1), *x.entries(), *tail]]
        y, p = tm.solve(edges, factors)
        columns = [
            [k / factors[i] for k in integrate(p, edges[i], edges[i + 1])[:4]] for i in range(1, 5)
        ]
        return col(y[:4]), arb_mat(columns).transpose(), y[5]

    def residual(x):
        v, D, l = state(x, 1)
        if symmetric:
            u, E, k = state(x, -1)
            return (v - u) / (2 * e), (D + E) / 2, l - k
        return (v - col(ref[:4])) / e, D, l - ref[5]

    x = col(map(decimal, start))
    for _ in range(4):
        f, J, _ = residual(x)
        x = (x - J.solve(f)).mid()
    f, J, _ = residual(x)
    A = J.mid().inv().mid()
    r = arb(2) ** -104
    B = col([z + arb(0, r) for z in x.entries()])
    F, D, dl = residual(B)
    err = ode.norm(A * f)
    slope = ode.norm(ode.identity(4) - A * D)
    assert abs(A.det()) > 0 and err + r * slope < r
    assert all(t.contains(0) for t in F.entries())
    upper = max(arb(t).abs_upper() for t in B.entries() + tail)
    assert upper < decimal(cap) and upper * e < decimal(".006") and abs(dl) > 0
    print("pair" if symmetric else "match PREM", "edges", *limits)
    print("percent (rounded)", *[arb(100 * e * t).str(18) for t in [1, *B.entries(), *tail]])
    print(
        "radius",
        r.str(8),
        "residual",
        err.str(8),
        "slope",
        slope.str(8),
        "max ratio",
        upper.str(18),
        "delta l",
        dl.str(16),
        flush=True,
    )
    return upper


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("assertions required")
    tm = Transfer(384, 97, 33) if "--second" in sys.argv else Transfer()
    ref, p = tm.solve()
    lower = linear_check(p, 1000, [95178, -197692, -24912, 58820], 1)
    upper = finite_check(
        tm,
        ref,
        [0, 100, 367, 684, 918, 1000],
        ".006",
        [],
        ["-.986", ".982", "-.982", ".990"],
        False,
        ".991",
    )
    assert upper < 1 and lower > decimal("1.19")
    lower = linear_check(p, 391, [8726280, -18104486, -2223317, 5241035], 100)
    upper = finite_check(
        tm,
        ref,
        [0, 100, "145.431864", "203.029635", "273.116276", "353.963520", 391],
        ".00075",
        ["-7.095133722"],
        ["-7.095", "7.095", "-7.095", "7.095"],
        True,
        "7.09514",
    )
    assert lower > decimal("7.0957") and upper < lower
    lower = linear_check(p, 667, [12657375, -26301434, -3331007, 7862832], 100)
    upper = finite_check(
        tm,
        ref,
        [0, 100, "138.169895", "196.839591", "369.627356", "577.321016", 667],
        ".002",
        ["-2.942832353"],
        ["-2.943", "2.943", "-2.943", "2.943"],
        True,
        "2.94284",
    )
    assert lower > decimal("2.944") and upper < lower
