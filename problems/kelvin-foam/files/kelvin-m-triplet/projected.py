"""Projected planar areas certified from exactly the same arcs as the metric.
No per-type Hessian or projected-area field from C1.3 is used.
"""

from types import SimpleNamespace as NS

from boundary import (
    POINT_ERR,
    A,
    D,
    U,
    certify,
    cross,
    inner,
    size,
    vadd,
    vmul,
    vsub,
    z3,
)
from geometry import area0, dn, fmt, root, up
from inputs import Q


def segment(k, N):
    """Area vector relative to the chord and an L1 error on the velocity."""
    rows, gap = certify(k, N)
    y = v = z3
    for r in rows:
        dy = vmul(r.tau, r.L)
        v = vadd(v, vmul(cross(y, dy), Q(1, 2)))
        y = vadd(y, dy)
    # Within an interval the proxy lies on the straight line between its
    # endpoints, since the scalar upper speed is positive.
    mid = vmul(y, Q(1, 2))
    z = z3
    largest = linear = total = Q(0)
    for r in rows:
        t = vadd(z, vmul(r.tau, r.L))
        bound = max(size(vsub(z, mid)), size(vsub(t, mid)))
        largest = max(largest, bound)
        total += r.rad * r.L
        linear += bound * r.rad * r.L
        z = t
    assert z == y
    err = up(total + gap)
    area_err = up(linear + largest * gap + err**2 / 4)
    print("Arc area vector, velocity error, area error", k, fmt(*v, err, area_err))
    return NS(vector=v, chord=y, err=err, area_err=area_err)


def cycle(p):
    return p[2], p[0], p[1]


def polygon(points, errors):
    # Perturbing a vertex acts against half the opposite diagonal. Charge
    # products of two endpoint errors separately, once for each edge.
    v = z3
    d = Q(0)
    assert len(points) == len(errors) == 4
    for i, p in enumerate(points):
        j = (i + 1) % 4
        v = vadd(v, vmul(cross(p, points[j]), Q(1, 2)))
        d += errors[i] * (size(vsub(points[j], points[i - 1])) + errors[j]) / 2
    return v, up(d)


def planar(N):
    """Simultaneous lower bounds for the two half-chart projected areas."""
    a, b, c = [segment(k, N) for k in ("12", "24", "48")]
    S = vsub(A, a.chord)
    p = POINT_ERR
    v1, d1 = polygon([cycle(A), S, A, U], [p, p + a.err, p, p])
    v2, d2 = polygon([(Q(1, 2),) * 3, D, A, U], [0, 0, p, p])
    # Boundary in the positive orientation of the parameter square.
    # The physical 48 curve enters F1 once forwards and once rotated backwards.
    v1 = vadd(vadd(v1, a.vector), vsub(c.vector, cycle(c.vector)))
    v2 = vadd(vadd(v2, b.vector), c.vector)
    n1 = (-1, 0, -2)
    n2 = (1, -2, 1)
    assert inner(n1, n1) == 5 and inner(n2, n2) == 6
    assert vsub(n1, cycle(cycle(n1))) == vmul(n2, -1)
    u1 = inner(v1, n1)
    u2 = inner(v2, n2)
    assert min(u1, u2) > 0
    x1 = dn(u1 / root(Q(5))[1] - d1 - a.area_err)
    x2 = dn(u2 / root(Q(6))[1] - d2 - b.area_err)
    # Shared error on 48 multiplied respectively by sqrt(6/5), 1,
    # and sqrt(6/5)-1. It is the SAME curve in these two area formulas.
    h = root(Q(6, 5))[1]
    limits = dn(x1 - h * c.area_err), dn(x2 - c.area_err), dn(x1 + x2 - (h - 1) * c.area_err)
    print("Projected area lower F1, F2, joint", fmt(*limits))
    floors = Q(".21848"), Q(".15208"), Q(".37082")
    assert all(x > y for x, y in zip(limits, floors, strict=True))
    u, v = area0[0][1], area0[1][1]
    caps = (u - floors[0], v - floors[1], u + v - floors[2])
    assert 0 < min(caps) <= max(caps[:2]) < caps[2] < sum(caps[:2])
    print("Surplus upper F1, F2, joint", fmt(*caps))
    return caps
