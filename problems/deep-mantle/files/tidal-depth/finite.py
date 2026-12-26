"""Enclose the actual P2 surface derivative and liquid H(div) norm.

Balanced Schur elimination, carrying both a derivative and a quadratic
observable through the tree. See finite.md. No floating-point FEM inputs.
dainuofei with OpenAI Codex (GPT-6). CC BY 4.0.
"""

import argparse
import contextlib
import io
from itertools import pairwise

import pair
from earth import C, H
from enclose import HIGH, LOW, RADIUS, D, W, X, identity, materials, rational
from flint import arb, arb_mat, arb_poly, ctx, fmpq


def gauss():
    nodes = [(arb(0), arb(128) / 225)]
    t = arb(70).sqrt()
    for sign in (-1, 1):
        x = (5 + 2 * sign * t / 7).sqrt() / 3
        weight = (322 - 13 * sign * t) / 900
        nodes += [(-x, weight), (x, weight)]
    for i in range(10):
        assert (sum(x**i * y for x, y in nodes) - (1 + (-1) ** i) * fmpq(1, i + 1)).contains(0)
    return [
        (
            x,
            y,
            (x * (x - 1) / 2, 1 - x * x, x * (x + 1) / 2),
            (x - arb(1) / 2, -2 * x, x + arb(1) / 2),
        )
        for x, y in nodes
    ]


def lift(base, rhs):
    # Three (U,V,P) triples at the left, middle and right vertices.
    middle = arb_mat([row[3:6] for row in base.tolist()[3:6]])
    sides = arb_mat([row[:3] + row[6:] for row in base.tolist()[3:6]])
    eye = identity(6).tolist()
    first = arb_mat(eye[:3] + (-middle.solve(sides)).tolist() + eye[3:])
    second = arb_mat(9, 6)
    changes = middle.solve(arb_mat((rhs * first).tolist()[3:6]))
    for i in range(3):
        for j in range(6):
            second[3 + i, j] = changes[i, j]
    return first, second


def sandwich(proj, a):
    return proj.transpose() * a * proj


def condense(base, rhs, mass):
    x, y = lift(base, rhs)
    if mass is not None:
        z = arb_mat([a + b for a, b in zip(y.tolist(), x.tolist(), strict=True)])
        mass = sandwich(z, mass)
    return sandwich(x, base), sandwich(x, rhs), mass


def combine(left, right):
    def add(a, b):
        out = arb_mat(9, 9)
        for i in range(6):
            for j in range(6):
                out[i, j] = a[i, j]
        for i in range(6):
            for j in range(6):
                out[i + 3, j + 3] += b[i, j]
        return out

    base = add(left[0], right[0])
    rhs = add(left[1], right[1])
    x, y = lift(base, rhs)
    mass = None
    if left[2] is not None:
        assert right[2] is not None

        def propagate(start, a):
            rows = x.tolist()[start : start + 6]
            diff = y.tolist()[start : start + 6]
            z = arb_mat(
                [row + [0] * 6 for row in rows]
                + [row + end for row, end in zip(diff, rows, strict=True)]
            )
            return sandwich(z, a)

        mass = propagate(0, left[2]) + propagate(3, right[2])
    else:
        assert right[2] is None
    return sandwich(x, base), sandwich(x, rhs), mass


def element(left, right, material, nodes, source):
    rho, p, s, m, fluid = material
    moment, at_low, at_high, outer_low, src = source
    inside = LOW <= left and right <= HIGH
    assert inside or left >= HIGH or right <= LOW
    mid, half = arb((left + right) / 2), arb((right - left) / 2)
    scale = arb.pi() * D
    omega = arb.pi() * W
    zero = arb(0)
    base = arb_mat(9, 9)
    rhs = arb_mat(9, 9)
    norm = arb_mat(9, 9) if fluid else None

    for node, weight, shape, der in nodes:
        r = mid + half * node
        w = weight * half
        r2 = r * r
        d = rho(r)
        mu = d * s(r) ** 2 / scale
        bulk = d * p(r) ** 2 / scale - 4 * mu / 3
        g = m(r) / r2
        if right <= LOW:
            lower = zero
            upper = r2 * outer_low
        else:
            lower = ((moment(r) if inside else at_high) - at_low) / (r * r2)
            upper = r2 * pair.outer(src, r) if inside else zero
        q = -3 * (lower + upper) / 5
        q1 = -3 * (-3 * lower + 2 * upper) / 5
        q2 = 3 * d * r2 * int(inside) - 2 * q1 + 6 * q

        # Rows: U, V, P, rU', rV', rP', r div, r shear.
        h = [v * r / half for v in der]
        shape_rows = []
        for vals in (shape, h):
            for index in range(3):
                shape_rows.append(
                    [vals[i] if index == j else 0 for i in range(3) for j in range(3)]
                )
        shape_rows.append([v for i, t in enumerate(shape) for v in (h[i] + 2 * t, -6 * t, 0)])
        shape_rows.append([v for i, t in enumerate(shape) for v in (t, h[i] - t, 0)])
        y = arb_mat(shape_rows)

        op = arb_mat(8, 8)
        op[0, 0] = r2 * d * (3 * d - 4 * g / r - omega)
        op[0, 1] = op[1, 0] = 6 * r * g * d
        op[1, 1] = 24 * mu - 6 * r2 * d * omega
        op[0, 5] = op[5, 0] = r * d
        op[1, 2] = op[2, 1] = 6 * r * d
        op[2, 2] = 2
        op[3, 3] = 3 * mu
        op[3, 6] = op[6, 3] = -mu
        op[5, 5] = fmpq(1, 3)
        op[6, 6] = bulk + mu / 3
        op[7, 7] = 6 * mu
        base += sandwich(y, op) * w
        if fluid:
            hdiv = arb_mat(8, 8)
            hdiv[0, 0], hdiv[1, 1], hdiv[6, 6] = r2, r2 * 6, 1
            norm += sandwich(y, hdiv) * w

        # Angular integral omitted until after summation.
        if inside:
            op[0, 1] = op[1, 0] = 9 * r * g * d / 2
            op[1, 1] = -24 * mu - 3 * r2 * d * omega
            op[1, 2] = op[2, 1] = 3 * r * d
            op[2, 2] = op[5, 5] = 0
            op[7, 7] = 3 * mu
        else:
            op = arb_mat(8, 8)
        # r^2 dZ/dr, r*Z for Z=U*Q'+3V*Q/r.
        z = arb_mat(8, 8)
        z[0, 0], z[0, 1], z[0, 3], z[0, 4] = q2, 3 * (q1 - q), q1, 3 * q
        z[1, 0], z[1, 1], z[6, 0], z[6, 1] = 6 * q1, 18 * q, -q1, -3 * q
        op += (z + z.transpose()) * (d / 2)
        rhs += sandwich(y, op) * w
    return condense(base, rhs * (-pair.angular()), norm)


def reduce_pieces(pieces, fn):
    def reduce_range(i, j):
        if j - i == 1:
            return fn(pieces[i])
        m = (i + j) // 2
        return combine(reduce_range(i, m), reduce_range(m, j))

    return reduce_range(0, len(pieces))


def regions(rows, spacing):
    src = next(t[2] for t in rows if t[0] <= LOW < HIGH <= t[1])
    integ = (src * X**4).integral()
    data = (arb_poly(integ), arb(integ(LOW)), arb(integ(HIGH)), pair.outer(src, LOW), src)
    points = gauss()

    def run(piece):
        return element(*piece, points, data)

    parts = [[], [], []]
    extra = [rational(C + t) / RADIUS for t in H]
    for j, (low, high, d, p, s, m) in enumerate(rows):
        mat = tuple(map(arb_poly, (d, p, s, m))) + (s.is_zero(),)
        edges = [low] + [t for t in extra if low < t < high] + [high]
        for x, y in pairwise(edges):
            n = int(((y - x) * RADIUS / spacing).ceil())
            dx = (y - x) / n
            parts[min(j, 2)].extend((x + i * dx, x + (i + 1) * dx, mat) for i in range(n))
    return [reduce_pieces(part, run) for part in parts], list(map(len, parts))


def solve(parts, xi, derivative=False):
    # [solid a, solid b, surface] then free liquid v's if needed.
    n = 11 if xi is None else 9

    def mapping(a, b):
        out = arb_mat(6, n)
        for i, j in enumerate(a + b):
            if j >= 0:
                out[i, j] = 1
        return out

    a, b, top = [0, 1, 2], [3, 4, 5], [6, 7, 8]
    inner = mapping([-1] * 3, a)
    shell = mapping(b, top)
    fluid = mapping(a, b) if xi is not None else mapping([0, 9, 2], [3, 10, 5])
    if xi is not None:
        fluid[1, 1] = fluid[4, 4] = xi
    mats = (inner, fluid, shell)
    op, rhs = [
        sum((sandwich(proj, k[i]) for k, proj in zip(parts, mats, strict=True)), arb_mat(n, n))
        for i in (0, 1)
    ]
    op[8, 8] += 1
    load = arb_mat(n, 1)
    load[8, 0] = fmpq(-5, 3)
    bg = op.solve(load)
    variation = op.solve(rhs * bg)
    if derivative:
        assert xi is not None
        clip = arb_mat(6, n)
        clip[1, 1] = clip[4, 4] = 1

        def diff(q):
            first = clip.transpose() * q * fluid
            return first + first.transpose()

        da, db = diff(parts[1][0]), diff(parts[1][1])
        du = -op.solve(da * bg)
        dv = op.solve(db * bg + rhs * du - da * variation)
        return dv[6, 0]
    both = arb_mat((fluid * bg).tolist() + (fluid * variation).tolist())
    return variation[6, 0], sandwich(both, parts[1][2])[0, 0].sqrt()


def exact_match(parts, free, norm):
    # Verify a single zero of K_h(xi)-K_h(free) on this entire interval.
    lo, hi = fmpq(1225, 1000), fmpq(1227, 1000)
    interval = arb((lo + hi) / 2, (hi - lo) / 2)
    slope = solve(parts, interval, True)
    print("slope", slope.str(6))
    assert slope < 0
    assert solve(parts, arb(lo))[0] > free > solve(parts, arb(hi))[0]
    for _ in range(80):
        mid = (lo + hi) / 2
        value, _ = solve(parts, arb(mid))
        if value > free:
            lo = mid
        else:
            assert value < free
            hi = mid
    bracket = arb((lo + hi) / 2, (hi - lo) / 2)
    response, small = solve(parts, bracket)
    factor = norm / small
    print("exact xi", bracket.str(18), "Hdiv", small.str(14), "factor", factor.str(14))
    assert response.overlaps(free) and small > 0 and factor > 190 and factor.rad() < arb("1e-8")
    return bracket


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--levels", type=int, default=1)
    parser.add_argument("--bits", type=int, default=224)
    args = parser.parse_args()
    if not __debug__ or not 1 <= args.levels <= 7 or args.bits < 128:
        raise ValueError("assertions required, levels 1..7, bits >=128")
    with contextlib.redirect_stdout(io.StringIO()):
        ratio, limit = pair.main([])
    ctx.prec = args.bits
    rows = materials()
    print("xi", ratio.str(22), "limit", limit.str(22))
    for j in range(args.levels):
        step = fmpq(10, 2**j)
        parts, counts = regions(rows, step)
        print("step km", step, "counts", counts)
        free, norm = solve(parts, None)
        tied, bounded = solve(parts, ratio)
        for name, val in [
            ("free", free),
            ("matched", tied),
            ("gap", tied - free),
            ("free Hdiv", norm),
            ("matched Hdiv", bounded),
            ("factor", norm / bounded),
        ]:
            print(name, val.str(18))
            assert val.rad() < arb("1e-24")
        exact_match(parts, free, norm)


if __name__ == "__main__":
    main()
