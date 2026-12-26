"""Use local and total area constraints for both signs of the metric error.
Only the uniform 0.23 Hessian bound enters this calculation.
"""

from coons import det
from geometry import J, area0, dn, fmt, root, su, up
from inputs import Q
from mesh import triangles


def area_range(t, a):
    # determinant expansion about C, for the projected area. The first and
    # second errors are bounded by the same expressions as the metric drift.
    lo, hi = root(det(a.pt))
    r = a.j * (a.linear + a.quad)
    slope = [Q(".11"), Q(".175"), Q(0)][t.f]
    low = max(t.l, lo - r)
    high = min(t.r, (hi + r) * su(1 + slope * slope))
    assert 0 < low <= high
    return low, high


def area_lp(tt, metric, group, budget, upper):
    # Six Bernstein weights per triangle. First fill the local minimum,
    # then merge the still available marginal weights over the prototype.
    a, b = budget
    val = used = 0
    free = []
    for t, m, r in zip(tt, metric, group, strict=True):
        low, high = area_range(t, m)
        x = (low - t.l) * t.area
        y = (high - t.l) * t.area
        amount = (t.r - t.l) * t.area / 6
        val += t.l * t.area * sum(r.w) / 6
        used += low * t.area
        for w in sorted(r.w, reverse=upper):
            take = min(x, amount)
            val += w * take
            offer = min(y, amount)
            assert 0 <= take <= offer
            if offer > take:
                free.append((w, offer - take))
            x -= take
            y -= offer
        assert x == y == 0
    assert used <= b
    for w, cap in sorted(free, reverse=upper):
        goal = b if (w > 0) == upper else a
        take = min(cap, max(0, goal - used))
        val += take * w
        used += take
        if used == b:
            break
    assert a <= used <= b
    return up(val) if upper else dn(val)


def truncate(rows, cap):
    """Keep the most expensive marginal costs within a single area cap.
    A row consists of cost per area and the maximum total cost on a triangle.
    """
    for w, avail in sorted(rows, reverse=True):
        assert w >= 0 and avail >= 0 and cap >= 0
        if w and avail and cap:
            use = min(cap, avail / w)
            yield (w, use * w)
            cap -= use


def saving(groups, caps):
    maximum = sum(avail for group in groups for _, avail in group)
    # First truncate the two decreasing marginal lists locally, then merge
    # and truncate at the joint cap, which accounts for the common arc.
    active = [
        row for group, cap in zip(groups, caps[:2], strict=True) for row in truncate(group, cap)
    ]
    worst = sum(avail for _, avail in truncate(active, caps[2]))
    assert 0 <= worst <= maximum
    return dn(maximum - worst)


def refine_budget(est, metrics, caps):
    top, low = [], []
    for f, tt in enumerate(triangles()):
        group = est.groups[f]
        mass = [area_lp(tt, metrics[f], group, area0[f], k) for k in [False, True]]
        old = est.mlist[f]
        est.mlist[f] = [max(old[0], mass[0]), min(old[1], mass[1])]
        assert est.mlist[f][0] <= est.mlist[f][1]
        if f == 2:
            continue
        top_cost = []
        low_cost = []
        for t, m, r in zip(tt, metrics[f], group, strict=True):
            # Intersect the pointwise full-lift bound with the no-lift
            # affine dependence on the local surplus.
            d0 = m.linear + m.quad + m.den
            w = up(r.d / (t.beta * m.j * t.area))
            hi = up(r.m * r.e + min(r.b * r.d, r.dd + d0 * r.d))
            lo = max(0, dn((1 - t.beta) * r.e + max(-r.b * r.d, r.dd - d0 * r.d)))
            assert hi <= r.top and lo >= r.lo
            top_cost.append((w, r.top - hi))
            low_cost.append((w, lo - r.lo))
        top.append(top_cost)
        low.append(low_cost)
    drop = saving(top, caps)
    est.extra = saving(low, caps)
    est.mass = (1 - J) * sum(x[0] for x in est.mlist)
    energy = sum(r.top for group in est.groups for r in group) - drop
    est.energy = energy
    if est.coarse is None:
        return None
    upper = ((1 + J) * energy + est.edge - sum(est.pot)) / est.mass
    print(
        "Area budget E reduction / gain, mass, bulk upper, potential, quotient",
        fmt(drop, est.extra, est.mass, est.bulk, sum(est.pot), upper),
    )
    return upper
