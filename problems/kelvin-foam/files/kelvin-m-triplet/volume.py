"""One true volume projection, proved with all 64 chamber equations.

The -++ vector has two potential pressure tests before the swap restriction.
The uncorrected vector is not used for a true upper bound.
"""

from types import SimpleNamespace as NS

import budgets
from geometry import J, area0, fmt, mu, su
from inputs import SCALE, Q
from mesh import triangles
from topology import (
    GUARD,
    M,
    charts,
    knots,
    motion,
    names,
    ordered,
    push,
    seam_errors,
    sector,
)
from trial import pool, robin


def corrected(T, est, metrics, mom):
    ws = sector(M, GUARD, 1)
    assert ws[2] == 1 and sector(M, GUARD, -1)[2] == 1
    pp = ws[4]
    pr = [pp[i].get(0, 0) for i in range(64)]
    phi = [[Q(0)] * 441 for f in range(3)]
    b = [Q(0)] * 3
    W = {}
    for k, (f, i, j) in charts.items():
        v = pr[i] - pr[j]
        W[k] = [v] * 441
        b[f] += Q(v * v, 4)
        for l, u in enumerate(T[k]):
            phi[f][l] += Q(v * u, 4 * SCALE)
    assert sorted(W) == ordered and seam_errors(W) == 0
    assert push(W, motion((1, 0, 2))) == W
    # For each column m_fi, check all 64 volume equations are proportional
    # to the one allowed pressure. This identity holds for every area density.
    den = sum(x * x for x in pr)
    assert den > 0
    for Y in (T, W):
        rows = [[[0] * 441 for _ in range(64)] for _ in range(3)]
        for k, (f, i, j) in charts.items():
            for l, u in enumerate(Y[k]):
                rows[f][i][l] += u
                rows[f][j][l] -= u
        for f in range(3):
            dot = [z * 4 * SCALE for z in phi[f]] if Y is T else [4 * b[f]] * 441
            for i, row in enumerate(rows[f]):
                assert all(a * den == z * pr[i] for a, z in zip(row, dot, strict=True))

    lo = hi = d = Q(0)
    for f, tt in enumerate(triangles()):
        F = phi[f]
        # Degree elevation of a linear function to quadratic Bernstein form.
        group = [NS(w=[(F[i] + F[j]) / 2 for i in t.v for j in t.v if i <= j]) for t in tt]
        a, c = [budgets.area_lp(tt, metrics[f], group, area0[f], upper) for upper in (False, True)]
        err = J * area0[f][1] * max(map(abs, F))
        lo += a - err
        hi += c + err
        d += (1 - J) * b[f] * area0[f][0]
    assert d > 0 and lo <= hi
    A = max(abs(lo), abs(hi))
    delta = A / d
    mass = est.mass - A * delta
    assert mass > 0
    body = edge = Q(0)
    for f in range(3):
        F = phi[f]
        # True weighted curvature may decrease by the cross term at most.
        body += 2 * delta * max(map(abs, F)) * (mu[f] + Q("1e-7"))
        # Material discrepancy for the edge cross and square terms.
        edge += Q("4.8e-6") * (2 * delta * su(est.sup[f] * b[f]) + delta**2 * b[f])
        for q, name in enumerate(names[f]):
            if name in ("", "8"):
                continue
            ids = [row[q] for row in knots]
            if name.startswith("-"):
                ids.reverse()
            for j in range(20):
                x, y = ids[j : j + 2]
                u = 2 * delta * max(abs(F[x]), abs(F[y])) + delta**2 * b[f]
                m = mom[name.lstrip("-"), j]
                # Integral of abs(welded Robin density) <= L2 norm of r_minus
                # plus the integral of the difference r_plus - r_minus.
                norm = su(m[3][1]) + m[6][1] - m[0][0]
                assert norm >= 0
                edge += u * norm
    gram, sup = pool(T)
    assert sup == est.sup
    ref_robin = robin(gram, mom) + Q("4.8e-6") * sum(sup)
    numerator = (1 + J) * est.energy + ref_robin - sum(est.pot) + body + edge
    assert numerator > 0
    val = numerator / mass
    print(
        "M -++ swap +, flux bounds, W mass, delta, corrected mass, body / edge cost, quotient",
        fmt(lo, hi, d, delta, mass, body, edge, val),
    )
    assert delta < Q(".00024") and val < Q("2.452")
    return delta, val
