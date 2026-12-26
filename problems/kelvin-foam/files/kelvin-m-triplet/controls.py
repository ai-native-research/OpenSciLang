"""Independent arithmetic controls. They test implementation, not the geometric hypotheses."""

import argparse
import json
from functools import lru_cache
from itertools import combinations, product

import algebra
from inputs import Q, arc_bytes, configure, trials, verify_sources


def signs_and_flux(table, mom):
    from geometry import fmt
    from topology import (
        FOURTH,
        LEAD,
        PAIR,
        charts,
        facekey,
        knots,
        motion,
        read_field,
        seam_errors,
    )
    from trial import pool, robin

    wrong = motion((1, 0, 2), translate=False)
    missing = sum(facekey(k, wrong) not in charts for k in charts)
    print("Wrong spatial action, missing ordered charts", missing)
    assert missing == 960
    for s in (LEAD, PAIR, FOURTH):
        field, _ = read_field(table, s)
        gram, _ = pool(field)
        # Check the signed reversal convention. A small numerical difference
        # is not in itself evidence that a convention is safe.
        change = robin(gram, mom, False) - robin(gram, mom)
        assert change
        # Perturb one expanded patch only, keeping the actual trial intact.
        k, i = next((k, i) for k in sorted(field) for row in knots for i in row if field[k][i])
        bad = field.copy()
        bad[k] = field[k].copy()
        bad[k][i] *= -1
        errors = seam_errors(bad)
        assert errors > 0
        # Directly count columns of the symbolic per-chamber flux that fail.
        # One basis function in one chart changes the two incident volumes.
        _f, a, b = charts[k]
        delta = bad[k][i] - field[k][i]
        assert a != b and delta
        print(
            "Perturbation",
            s,
            "seam defects",
            errors,
            "nonzero volume columns",
            2,
            "wrong last segment, delta upper edge",
            fmt(change),
        )


def mirror_control():
    """Setting the pressure offset to zero on the plane of e12 is impossible.
    A unit tangent moving by at most V from +y has y component >= 1-V^2/2.
    """
    from geometry import fmt

    variation = Q("4.8e-6") + Q("1e-9")
    for line in arc_bytes("12").splitlines():
        a, b, en, _ = json.loads(line)
        if en:
            variation += (Q(b) - Q(a)) * max(map(abs, en["flat12"])) / 2**40
    radius = Q("4.502612e-8")
    min_y = (1 - variation * variation / 2) * (1 - 2 * radius) * Q(".586617") / 2
    max_y = Q(".29295") + 2 * Q("2.8") * radius
    print(
        "Omitting the flat-12 pressure offset: variation, lower Y, permitted upper Y",
        fmt(variation, min_y, max_y),
    )
    assert variation < Q(".046") and min_y > max_y


def mirror_speeds(N=32):
    """Jeong B.1 gives one exactly affine coordinate on each mirror arm.
    Its derivative must belong to the SAME interval at every material point.
    Reverse only the speed profile to check this can detect a mismatch.
    """
    from boundary import certify, inner, size
    from geometry import fmt

    for k, axis, low, high in [
        ("12", (0, 1, 0), Q(".29294"), Q(".29295")),
        ("24", (0, -1, -1), Q(".56715"), Q(".56717")),
    ]:
        rows, gap = certify(k, N)
        norm = size(axis)
        assert all(r.width == q.width for r, q in zip(rows, reversed(rows), strict=True))
        # Each bin inherits the entire printed interval for the affine slope.
        # Intersect it with pointwise bounds and with the integral constraint.
        left = [inner(axis, r.tau) - norm * r.rad for r in rows]
        right = [inner(axis, r.tau) + norm * r.rad for r in rows]
        assert min(left) > 0 and sum(r.width for r in rows) == 1
        lo = max(
            low, max(left) / 4, sum(r.L * x for r, x in zip(rows, left, strict=True)) - norm * gap
        )
        hi = min(high, sum(r.L * x for r, x in zip(rows, right, strict=True)))
        pos = j = bad = pieces = 0
        end = rows[0].width
        for line in arc_bytes(k).splitlines():
            a, b, d, top = json.loads(line)
            assert Q(a) == pos
            speed = Q(top, 1 << 40) if d else Q(1)
            while pos < Q(b):
                if pos == end:
                    j += 1
                    end += rows[j].width
                pos = min(end, Q(b))
                hi = min(hi, speed * right[j])
                bad += int(speed * right[-1 - j] < low)
                pieces += 1
        assert pos == end == 1 and j == 20 * N - 1
        print(
            "Affine coordinate",
            k,
            "pieces / reverse-speed failures",
            pieces,
            bad,
            "possible derivative",
            fmt(lo, hi),
        )
        assert lo <= hi and bad > 0


def products_control():
    """Known inertia under a triangular integer change of coordinates."""
    algebra.test()
    for n in (7, 18, 33):
        diag = [(-1) ** (i % 3) * (i + 1) for i in range(n)]
        L = [
            [int(i == j) if i <= j else ((i + 5 * j + 3) % 3) - 1 for j in range(n)]
            for i in range(n)
        ]
        a = {
            (i, j): sum(Q(diag[k] * L[i][k] * L[j][k], 7) for k in range(n))
            for i in range(n)
            for j in range(i, n)
        }
        want = sum(x < 0 for x in diag)
        z = algebra.conservative(a)
        _, neg, small, _ = algebra.reduce(z, list(range(n)), n)
        assert neg == want and small > 0
        # Both signs go through floor division, including negative pivots.
        print("Known negative index, recovered", n, want, neg)


def coons_control(n=8, N=32):
    """Recompute all means and variances by a second polynomial quadrature.
    Use only values of the planar Coons interpolant at the four corners of
    each subcell. The production code uses edge velocities and vertex moments.
    """
    from coons import G, allmetrics, build_arcs
    from mesh import triangles

    metrics = allmetrics(n, N)
    co, curves, _ = build_arcs(n, N)
    H = 1000 * n
    checked = 0
    for f, tt in enumerate(triangles()):
        left, right, top = curves[f]

        @lru_cache(None)
        def position(i, j, left=left, right=right, top=top):
            # Values scaled by G*H^3.
            x, y = co[i], co[j]
            return tuple(
                H * ((H - x) * left.Y[j][a] + x * right.Y[j][a] + y * top.Y[i][a])
                - y * ((H - x) * top.Y[0][a] + x * top.Y[-1][a])
                for a in (0, 1)
            )

        for k, t in enumerate(tt):
            ix = min(v // 21 for v in t.v)
            iy = min(v % 21 for v in t.v)
            outline = {(v // 21 - ix, v % 21 - iy) for v in t.v}
            omit = next(iter(set(product((0, 1), repeat=2)) - outline))
            sx = 1 if omit[0] == 0 else -1
            sy = 1 if omit[1] == 0 else -1
            dx = co[ix * n + 1] - co[ix * n]
            dy = co[iy * n + 1] - co[iy * n]
            total = [0] * 4
            gram = [0] * 3
            samples = 0
            # Origin at the right-angle vertex (opposite the omitted corner).
            # Small triangles in the model x>=0, y>=0, x+y<=1.
            for i in range(n):
                for j in range(n - i):
                    a = ix * n + (i if sx == -1 else n - i - 1)
                    b = iy * n + (j if sy == -1 else n - j - 1)
                    p, q, r, w = (
                        position(a, b),
                        position(a + 1, b),
                        position(a, b + 1),
                        position(a + 1, b + 1),
                    )
                    for shape in [0, 1] if i + j < n - 1 else [0]:
                        # shape 0 uses the origin and two forward neighbours.
                        x0, y0 = (1 - omit[0]) ^ shape, (1 - omit[1]) ^ shape
                        points = [(x0, y0), (1 - x0, y0), (x0, 1 - y0)]
                        for (x, y), (u, v) in combinations(points, 2):
                            x2, y2 = x + u, y + v
                            # Exact derivatives at the 3 edge midpoints.
                            X = [
                                dy * ((2 - y2) * (q[z] - p[z]) + y2 * (w[z] - r[z])) for z in (0, 1)
                            ]
                            Y = [
                                dx * ((2 - x2) * (r[z] - p[z]) + x2 * (w[z] - q[z])) for z in (0, 1)
                            ]
                            for z, c in enumerate(X + Y):
                                total[z] += c
                            gram[0] += X[0] ** 2 + X[1] ** 2
                            gram[1] += X[0] * Y[0] + X[1] * Y[1]
                            gram[2] += Y[0] ** 2 + Y[1] ** 2
                            samples += 1
            assert samples == 3 * n * n
            unit = 2 * G * H**2 * dx * dy
            a, b, c, d = [Q(x, samples * unit) for x in total]
            pt = (a * a + b * b, a * c + b * d, c * c + d * d)
            var = tuple(Q(x, samples * unit**2) - z for x, z in zip(gram, pt, strict=True))
            check = metrics[f][k]
            assert check.pt == pt and check.var == var
            checked += 1
        print("Checked Coons means and centered second moments, chart", f + 1, len(tt))
        position.cache_clear()
    assert checked == 2400
    print("PASS all 2400 triangles by exact midpoint integration")


def signed_projection_control(N=32):
    """Second area computation in two non-normalized planar coordinate systems.
    A closed polygonal arc can be integrated directly as a sum of 2D determinants.
    """
    import boundary
    import projected
    from geometry import fmt

    def shoelace(points, f):
        if f == 0:
            pairs = [(z - 2 * x, y) for x, y, z in points]
        else:
            pairs = [(z - x, -x - y - z) for x, y, z in points]
        return sum(
            Q(p[0] * q[1] - p[1] * q[0], 2)
            for p, q in zip(pairs, pairs[1:] + pairs[:1], strict=True)
        )

    for k in ("12", "24", "48"):
        rows, _ = boundary.certify(k, N)
        points = [(0, 0, 0)]
        for r in rows:
            points.append(tuple(x + r.L * v for x, v in zip(points[-1], r.tau, strict=True)))
        result = projected.segment(k, N)
        x, y, z = result.vector
        assert points[-1] == result.chord
        assert shoelace(points, 0) == -x - 2 * z
        assert shoelace(points, 1) == x - 2 * y + z
        if k == "48":
            turned = [(z, x, y) for x, y, z in points]
            one = shoelace(points, 0) - shoelace(turned, 0)
            two = shoelace(points, 1)
            assert one == -two and two != 0
            assert shoelace(points, 0) + shoelace(turned, 0) != -two
            print("Shared 48, opposite projected determinants before normalization", fmt(one, two))
    print("PASS three projected arcs, cyclic orientation and wrong-sign control")


def dual_cost(groups, caps):
    """Different optimization order: scan all coefficients together with both
    remaining quotas. Certify the result by nonnegative dual multipliers.
    """
    rows = sorted(
        ((w, avail / w, f) for f, items in enumerate(groups) for w, avail in items if w and avail),
        reverse=True,
    )
    rem = list(caps)
    spent = Q(0)
    price = [Q(0)] * 3
    for w, length, f in rows:
        take = min(length, rem[f], rem[2])
        if take:
            spent += take * w
            for i in (f, 2):
                rem[i] -= take
                if not rem[i]:
                    price[i] = w
    total_price = price[2]
    local = [max(0, p - total_price) for p in price[:2]]
    dual = total_price * caps[2] + sum(a * b for a, b in zip(local, caps[:2], strict=True))
    dual += sum(max(0, w - total_price - local[f]) * length for w, length, f in rows)
    assert dual == spent
    return dual


def budget_control():
    """Rebuild and certify both marginal lists for every comparison center."""
    from budgets import refine_budget
    from coons import allmetrics
    from geometry import dn, up
    from mesh import triangles
    from projected import planar
    from topology import read_field
    from trial import basic, refine

    table = trials()
    caps = planar(32)
    metrics = allmetrics()
    checked = 0
    for name in table:
        T, _ = read_field(table, name)
        obj = basic(T, None, center_only=True)
        refine(obj, metrics)
        charges = [[[], []], [[], []]]
        raw = 0
        for f, tt in enumerate(triangles()):
            for t, m, row in zip(tt, metrics[f], obj.groups[f], strict=True):
                raw += row.top
                if f == 2:
                    continue
                a = row.d
                rho = m.linear + m.quad + m.den
                w = up(a / (t.area * m.j * t.beta))
                upper = up(min(row.m * row.e + row.b * a, row.m * row.e + row.dd + rho * a))
                lower = dn(
                    max(
                        0, (1 - t.beta) * row.e - row.b * a, (1 - t.beta) * row.e + row.dd - rho * a
                    )
                )
                charges[0][f].append((w, row.top - upper))
                charges[1][f].append((w, lower - row.lo))
        refine_budget(obj, metrics, caps)
        for groups, saved in zip(charges, (raw - obj.energy, obj.extra), strict=True):
            total = sum(x for g in groups for _, x in g)
            assert dn(total - dual_cost(groups, caps)) == saved
            checked += 1
    assert checked == 12
    print("PASS all 12 area allocations by primal and dual equality")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input")
    p.add_argument("--sources", action="store_true", help="Also check the cited source hashes")
    args = p.parse_args()
    configure(args.input)
    if args.sources:
        verify_sources()
    from geometry import verify

    mom, _ = verify()
    products_control()
    mirror_control()
    signs_and_flux(trials(), mom)
    coons_control()
    signed_projection_control()
    budget_control()
    mirror_speeds()
    print("PASS arithmetic, negative controls and independent Coons integration")


if __name__ == "__main__":
    main()
