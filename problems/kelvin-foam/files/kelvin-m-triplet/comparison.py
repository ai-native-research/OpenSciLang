"""Signed residual lower bound for the common metric and area.
Use a single scalar y for the entire trace space. No per-chart y optimization.
"""

from types import SimpleNamespace as NS

import cr
from algebra import pair
from coons import vadd, vmul
from geometry import dn, fmt, up
from inputs import Q
from mesh import norm, triangles


def bilinear(D, F, t, upper):
    # D is a stiffness increment in physical parameter coordinates.
    # Add a 3x3 matrix, rounding in the Loewner direction indicated by upper.
    for i, x in enumerate(t.ix):
        for j, y in enumerate(t.ix[: i + 1]):
            a = 4 * t.area * norm(F, t.L[i], t.L[j])
            if upper:
                D[pair(x, y)] += up(a)
                if x != y:
                    D[x, x] += Q(1, 1 << 76)
                    D[y, y] += Q(1, 1 << 76)
            else:
                D[pair(x, y)] += dn(a)
                if x != y:
                    D[x, x] -= Q(1, 1 << 76)
                    D[y, y] -= Q(1, 1 << 76)


KAPPA = Q(".00072")
BASE_DELTA = Q(".19")


def calibrated(
    mom,
    cost,
    metrics,
    est,
    lam,
    ws,
    field,
    g,
    e,
    price,
    delta,
    limit=KAPPA,
    pen=0,
    compress=cr.compress,
):
    # Fields used only as centers need not satisfy the true volume constraint.
    assert (ws[2] > 0) == (pen > 0)
    theta = cr.theta
    assert g > 0 and e > 0 and price > 0 and limit > 0
    b = cr.base(mom, cost, delta, price)
    Cg = theta * est.extra
    Cm = Q(0)
    roll = [0] * 7
    for f, tt in enumerate(triangles()):
        local = b.loc[f]
        for t, m, row, margin in zip(tt, metrics[f], est.groups[f], local.margins, strict=True):
            rem, cc = margin
            gamma = rem - cc / limit
            assert 0 < gamma <= 1
            pay = theta**2 * (1 / t.beta**2 - 1) ** 2 / (4 * gamma)
            m0 = (1 / t.beta + t.beta) / 2
            drift = theta * (m.drift + (m0 - 1) / 2)
            gc = (1 + m0) / 2 - t.beta
            center = vadd(vmul(m.h, theta * gc - t.beta * pay), vmul(m.dev, theta))
            bilinear(local.K, center, t, False)
            bilinear(local.H, vmul(m.h, drift + g), t, True)
            lp = theta * (row.lo - gc * row.e - row.dd)
            Cg += dn(lp - drift**2 / g * row.e)
            cut = lam * (1 - t.l / t.r) / 2
            for i in t.ix:
                local.K[i, i] += dn(cut * t.r * t.area / 3)
                local.H[i, i] += up((cut + e) * t.r * t.area / 3)
            Cm += dn((lam - cut - cut**2 / e) * row.mass)
            roll = [
                x + dn(y)
                for x, y in zip(
                    roll,
                    [
                        row.lo * theta,
                        pay * t.beta * row.e,
                        -lp,
                        drift**2 / g * row.e,
                        cut**2 / e * row.mass,
                        cut * row.mass,
                        theta * (gc * row.e + row.dd),
                    ],
                )
            ]
        Cm -= lam * est.mlist[f][1]

    matrices = []
    for f, t in enumerate(b.loc):
        reps = [(key, field[key], n) for key, ff, n, _, _ in ws[0] if ff == f]
        matrices.append(compress(t, lam, pen, reps))
    Hq = sum(z.H for z in matrices)
    TT = sum(z.T for z in matrices)
    body = price / (1 + price) * (TT - (1 + cr.eps) * est.bulk)
    C = body + Cg + Cm
    assert body > 0 and C < Hq
    print("G gain, kernel price, G deviation, G Young, M Young, M center, G center", fmt(*roll))
    print("Bulk comparison, Cb, Cg, Cm, H(T), C", fmt(TT, body, Cg, Cm, Hq, C))
    loc = NS(matrices=matrices, trace="all", lam=lam, pen=pen, C=C, Hq=Hq, boost=True)
    return loc, cr.transfer(b, lam, pen, limit)


def uniform(
    mom, cost, metrics, lam, pen, delta=BASE_DELTA, limit=KAPPA, trace="two", compress=cr.compress
):
    """Coons bound for all v, without using a comparison vector."""
    from budgets import area_range

    b = cr.base(mom, cost, delta)
    theta = cr.theta
    for f, tt in enumerate(triangles()):
        local = b.loc[f]
        for t, a, (rem, cc) in zip(tt, metrics[f], local.margins, strict=True):
            gamma = rem - cc / limit
            assert gamma > 0
            pay = theta**2 * (1 / t.beta**2 - 1) ** 2 / (4 * gamma)
            center = vadd(
                vmul(a.h, theta * (1 - a.drift - t.beta) - t.beta * pay), vmul(a.dev, theta)
            )
            bilinear(local.K, center, t, False)
            # Retain part of lambda*(J_+-J) by subtracting the element mean.
            rho = Q(".15")
            upper = area_range(t, a)[1]
            good = (1 - rho) * (t.r - upper) * lam
            bad = (1 / rho - 1) * (t.r - t.l) * lam
            for i, x in enumerate(t.ix):
                local.K[x, x] -= up(bad * t.area / 3)
                for y in t.ix[: i + 1]:
                    local.K[pair(x, y)] += (bad + good) * t.area / 9
    matrices = [compress(t, lam, pen, trace=trace) for t in b.loc]
    loc = NS(matrices=matrices, trace=trace, lam=lam, pen=pen, C=0, boost=False)
    return loc, cr.transfer(b, lam, pen, limit)
