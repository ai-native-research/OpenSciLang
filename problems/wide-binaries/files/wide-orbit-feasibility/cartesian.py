"""Independent positive check using ICRS positions and full three-vector differences.
Native covariance cost is evaluated using cofactors rather than Cholesky factors.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

from orbit import A, dot, need, sq, sub, unit


def scale(v, t):
    return tuple(x * t for x in v)


def add(v, w):
    return tuple(x + y for x, y in zip(v, w, strict=True))


def position(a, d, p, ma, md, g):
    ca, sa = a.cos(), a.sin()
    cd, sd = d.cos(), d.sin()
    u = (ca * cd, sa * cd, sd)
    along = (-sa * ma - ca * sd * md, ca * ma - sa * sd * md, cd * md)
    power = (31290000 - 15406000 * g + 2751300 * g**2 - 216610 * g**3 + 5991 * g**4) / 10**7
    need(6 < g < A(27) / 2, "mass domain")
    mass = (power * A(10).log()).exp()
    return (
        u,
        scale(u, 648000000 / (A.pi() * p)),
        scale(along, A(149597870700) / (1000 * 31557600 * p)),
        mass,
    )


def check(state, cap):
    n1, x1, v1, m1 = position(*state[0])
    n2, x2, v2, m2 = position(*state[1])
    dv = sub(v2, v1)
    dx = sub(x2, x1)
    plus, minus = add(n1, n2), sub(n2, n1)
    mean = -dot(dv, minus) / dot(minus, minus)
    if cap is not None:
        mean = mean.min(A(cap)).max(A(-cap))
    half = -dot(dv, plus) / dot(plus, plus)
    v = add(dv, add(scale(minus, mean), scale(plus, half)))
    r = dot(dx, dx).sqrt()
    depth = dot(dx, unit(plus)) / dot(dx, unit(minus))
    ratio = dot(v, v) * r * A(149597870700) * 1000000 / (2 * A(132712440018000000000) * (m1 + m2))
    return ratio, depth, r, mean, 2 * half


def native(row, a, point):
    """Rebuild true parallax, PM, flux, and check both native Mahalanobis costs."""
    x, y, b1, c1, b2, c2, f1, f2 = point
    z = y - (a.l.p - a.r.p) / a.e
    u = (x * a.r.e + z * a.l.e) / a.e
    v = (x * a.l.e - z * a.r.e) / a.e
    total = A(0)
    maxz = A(0)
    state = []
    for i, (s, h, b, c, f) in enumerate(((a.l, u, b1, c1, f1), (a.r, v, b2, c2, f2)), 1):

        def val(field, i=i):
            return A(float(row[field + str(i)]))

        pa, pb, ab = map(val, ("parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr"))
        da, db = [s.local[1][j] * h + s.local[2][j] * b + s.local[3][j] * c for j in (0, 1)]
        t, w = da / s.ea, db / s.eb
        det = 1 + 2 * pa * pb * ab - pa * pa - pb * pb - ab * ab
        need(det > 0, "correlation")
        mahal = (
            sq(h) * (1 - sq(ab))
            + sq(t) * (1 - sq(pb))
            + sq(w) * (1 - sq(pa))
            + 2 * (h * t * (pb * ab - pa) + h * w * (pa * ab - pb) + t * w * (pa * pb - ab))
        ) / det
        total += mahal + sq(f)
        for z0 in (h, t, w, f):
            maxz = maxz.max(abs(z0))
        p = val("parallax") + h * val("parallax_error")
        dist = 1000 / p
        flux = 1 + f / val("phot_g_mean_flux_over_error")
        g = val("phot_g_mean_mag") + 5 - (5 * dist.log() + A(5) / 2 * flux.log()) / A(10).log()
        state.append(
            (
                val("ra") * A.pi() / 180,
                val("dec") * A.pi() / 180,
                p,
                val("pmra") + da,
                val("pmdec") + db,
                g,
            )
        )
    return total, maxz, state
