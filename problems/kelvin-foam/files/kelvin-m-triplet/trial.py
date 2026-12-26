"""P1 certificate, exact Gram pooling and interval bounds on the real trial.
All box sums are divided by four, including the support-function estimates.
"""

from collections import Counter
from functools import lru_cache
from itertools import product
from types import SimpleNamespace as NS

from coons import det, frob
from geometry import J, area0, dn, fmt, minimum, mu, root, su, up
from inputs import SCALE, Q, raw
from mesh import triangles
from topology import charts, knots, names


def pool(field):
    # Oriented copies with opposite sign give identical squared quantities.
    counts = [Counter() for _ in range(3)]
    for k, (f, a, b) in charts.items():
        row = tuple(field[k])
        counts[f][min(row, tuple(-x for x in row))] += 1
    for group in counts:
        assert all(n % 4 == 0 for n in group.values())
    groups = [[(n // 4, row) for row, n in group.items()] for group in counts]
    assert [sum(n for n, v in group) for group in groups] == [96, 96, 48]

    @lru_cache(None)
    def gram(f, i, j):
        return Q(sum(n * v[i] * v[j] for n, v in groups[f]), SCALE**2)

    sup = [sum(n * Q(max(map(abs, v)), SCALE) ** 2 for n, v in group) for group in groups]
    return gram, sup


def robin(gram, mom, reverse_last=True):
    """Integrate the upper step density (it can have either sign)."""
    total = Q(0)
    count = 0
    for f in range(3):
        for q, name in enumerate(names[f]):
            if name in ("", "8"):
                continue
            ids = [k[q] for k in knots]
            if name.startswith("-"):
                ids.reverse()
            for j in range(20):
                x, y = ids[j : j + 2]
                if j == 19 and reverse_last:
                    x, y = y, x
                a, b, c = gram(f, x, x), gram(f, x, y), gram(f, y, y)
                coef = ((a + 2 * b + c) / 4, (a - c) / 2, (a - 2 * b + c) / 4)
                for r, (l, h) in zip(coef, mom[name.lstrip("-"), j][6:9], strict=True):
                    total += max(r * l, r * h)
                count += 1
    assert count == 140
    return total


def area_extreme(rows, budget, upper):
    """Extremize the signed Bernstein weights subject to total area bounds."""
    a, b = budget
    used = sum(l for _, l, h in rows)
    assert used <= a <= b <= sum(h for _, l, h in rows)
    val = sum(v * l for v, l, h in rows)
    for v, l, h in sorted(rows, reverse=upper):
        goal = b if (v > 0) == upper else a
        add = min(h - l, max(0, goal - used))
        used += add
        val += add * v
        if used == b:
            break
    assert a <= used <= b
    return val


def budget_extreme(items, amount, upper):
    """All coefficients are nonnegative. For the upper bound unused
    capacity is allowed when no mass is left."""
    value = Q(0)
    for w, cap in sorted(items, reverse=upper):
        assert w >= 0 and cap >= 0
        take = min(amount, cap)
        value += take * w
        amount -= take
        if not amount:
            break
    assert amount == 0
    return value


def tip_capacity(f):
    # Pay the entire disk in each corner triangle, 7 > 2*pi.
    a = max(Q(r[0]) for r in raw("goal")["caps"][f])
    return up(7 * Q("1.016") * Q(".23") ** 2 * Q(25, 32) * root(a**32, 25)[1])


def cell(t, gram):
    g = [[gram(t.f, u, v) for v in t.v] for u in t.v]
    w = [g[i][j] for i in range(3) for j in range(i, 3)]

    def z(x, y):
        return t.area * sum(t.L[i][x] * g[i][j] * t.L[j][y] for i, j in product(range(3), repeat=2))

    Z = (z(0, 0), z(0, 1), z(1, 1))
    e = frob(Z, t.B) / t.beta
    assert e >= 0 and 0 <= 4 * det(Z) <= e * e
    d = min(e, su(e * e - 4 * det(Z)))
    b = (1 / t.beta - t.beta) / 2
    m = (1 / t.beta + t.beta) / 2
    # d is an upper enclosure; below we only multiply it by a quantity of known sign.
    return NS(
        w=w, Z=Z, e=e, d=d, b=b, m=m, coarse=up(m * e + b * d), mass=t.r * t.area * sum(w) / 6
    )


def basic(field, mom, center_only=False):
    gram, sup = pool(field)
    mass_bounds = []
    coarse = bulk = base_pot = Q(0)
    stronger = []
    groups = []
    for f, tt in enumerate(triangles()):
        data = [cell(t, gram) for t in tt]
        groups.append(data)
        weights = [(v, t.l * t.area / 6, t.r * t.area / 6) for t, r in zip(tt, data) for v in r.w]
        ab = [area_extreme(weights, area0[f], high) for high in (False, True)]
        assert 0 < ab[0] <= ab[1]
        mass_bounds.append(ab)
        coarse += sum(row.coarse for row in data)
        if f == 2:
            continue
        minimum_coeff = max(0, min(min(row.w) for row in data))
        simple = minimum[f] * minimum_coeff
        base_pot += simple
        # CMC lower bound, true measure, only on F1.
        cmc = simple
        if f == 0:
            cmc += (
                Q(".1662") ** 2
                / 2
                * max(0, (1 - J) * ab[0] - minimum_coeff * (1 + J) * area0[f][1])
            )
        # Reference lower bound, including caps, transferred by the bulk discrepancy.
        tip = tip_capacity(f)
        small = [(max(0, min(r.w)), t.cap or tip) for t, r in zip(tt, data)]
        by_capacity = budget_extreme(small, minimum[f] - Q("1e-7"), False) - Q("2e-7") * sup[f]
        stronger.append(max(simple, cmc, by_capacity))
        # For the lower comparison only the noncorner part enters P_b.
        large = [(max(r.w), t.cap) for t, r in zip(tt, data)]
        bulk += budget_extreme(large, mu[f], True)
    mass = (1 - J) * sum(a for a, b in mass_bounds)
    if center_only:
        return NS(
            sup=sup,
            extra=Q(0),
            groups=groups,
            mlist=mass_bounds,
            bulk=bulk,
            mass=mass,
            pot=stronger,
            coarse=None,
        )
    rb = robin(gram, mom)
    edge = rb + Q("4.8e-6") * sum(sup)
    quotient = ((1 + J) * coarse + edge - base_pot) / mass
    assert 0 < quotient and sum(stronger) >= base_pot
    print(
        "Coarse trial E0, mass lower, edge upper, curvature lower, quotient upper",
        fmt(coarse, mass, edge, base_pot, quotient),
    )
    return NS(
        sup=sup,
        extra=Q(0),
        groups=groups,
        mlist=mass_bounds,
        bulk=bulk,
        mass=mass,
        edge=edge,
        pot=stronger,
        coarse=quotient,
    )


def refine(est, metrics):
    """Use the trace-free bound on each averaged stiffness matrix."""
    energy = []
    for f, tt in enumerate(triangles()):
        q = Q(0)
        for t, a, r in zip(tt, metrics[f], est.groups[f], strict=True):
            r.dd = frob(r.Z, a.dev)
            r.lo = max(0, dn((1 - t.beta) * r.e + max(-r.b * r.d, r.dd - a.drift * r.d)))
            r.top = up(r.m * r.e + min(r.b * r.d, r.dd + a.drift * r.d))
            assert 0 <= r.lo <= r.top <= r.coarse
            q += r.top
        energy.append(q)
    if est.coarse is None:
        return None
    val = ((1 + J) * sum(energy) + est.edge - sum(est.pot)) / est.mass
    assert 0 < val <= est.coarse
    print(
        "Averaged trial E1, E2, E3, F1 and F2 curvature, quotient upper",
        fmt(*energy, *est.pot, val),
    )
    return val
