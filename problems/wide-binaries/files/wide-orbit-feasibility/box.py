"""Extreme-value check with independent coordinate intervals and arbitrary RVs.
The scalar lower bound is specific to this star pair and these ranges.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import orbit as m
from orbit import A, light, need, sq

LAST = 1560981
OTHER = (62714, 404945, 801024)


def sky(a, errors):
    """(alpha_2-alpha_1, dec_1, dec_2), all in radians. Alpha errors are starred."""
    x1, y1, x2, y2 = errors
    l, r = a.l, a.r
    d1 = l.dec * m.PI / 180
    d2 = r.dec * m.PI / 180
    alpha = (r.ra - l.ra) * m.PI / 180
    return (
        alpha + (x2 * r.era / d2.cos() - x1 * l.era / d1.cos()) / m.D0,
        d1 + y1 * l.edec / m.D0,
        d2 + y2 * r.edec / m.D0,
    )


def measures(a, radius):
    """For LAST, the minimizing proper motion endpoints have these signs."""
    u1, v1 = a.l.local[0]
    u2, v2 = a.r.local[0]
    return u1 - radius * a.l.ea, v1 + radius * a.l.eb, u2 + radius * a.r.ea, v2 - radius * a.r.eb


def geometry(angles, pm, q, gradient=False):
    alpha, d1, d2 = angles
    u1, v1, u2, v2 = pm
    e, f = alpha.sin_cos()
    s1, c1 = d1.sin_cos()
    s2, c2 = d2.sin_cos()
    sd, cd = (d2 - d1).sin_cos()
    t = 2 * sq((alpha / 2).sin())
    h = sq(((d2 - d1) / 2).sin()) + c1 * c2 * t / 2
    w = q * u1 - u2
    z = q * u1 * s1 * c2 + u2 * s2 * c1
    b = c1 * v2 - q * c2 * v1
    N = w * sd + z * t + e * b
    hq = sq(q - 1) + 4 * q * h
    if gradient:
        need(
            c1 * e > 0 and c2 * e > 0 and sd + s1 * c2 * t > 0 and sd - s2 * c1 * t > 0 and N > 0,
            "corner",
        )
        dn = (
            z * e + f * b,
            -w * cd + (q * u1 * c1 * c2 - u2 * s1 * s2) * t - e * s1 * v2,
            w * cd + (u2 * c2 * c1 - q * u1 * s1 * s2) * t + e * q * s2 * v1,
        )
        dh = (e * c1 * c2 / 2, -(sd + s1 * c2 * t) / 2, (sd - s2 * c1 * t) / 2)
        g = 2 * q / hq - 1 / h + 1 / (1 - h)
        return tuple(2 * x / N + g * y for x, y in zip(dn, dh, strict=True))
    return h, N, hq, u1 * (sd + s1 * c2 * t) - v1 * c2 * e


def deriv(g):
    _a, b, c, d, e = m.ML
    return b + g * (2 * c + g * (3 * d + 4 * e * g))


class Limit:
    def __init__(self, pair, radius, angles=True):
        need(pair.i == LAST and 0 < radius <= 12, "special case")
        self.a, self.R = pair, radius
        l, r = pair.l, pair.r
        self.p = l.p + radius * l.e
        self.pm = measures(pair, radius)
        size = radius if angles else A(0)
        self.allsky = sky(pair, [(-size).union(size)] * 4)
        self.corner = sky(pair, (size, size, -size, -size))
        self.m1 = light(l.mag(self.p, radius))
        self.lo, self.hi = A(7) / 8, A(9) / 8
        self.delta = 1 / A(2**18)
        need(
            (r.p - radius * r.e) / self.p > self.lo
            and (r.p + radius * r.e) / (l.p - radius * l.e) < self.hi,
            "parallax ratio",
        )
        for s in (l, r):
            need(s.p - radius * s.e > 0 and s.fg > radius, "domain")
            need(
                s.mag(s.p - radius * s.e, radius) > 6
                and s.mag(s.p + radius * s.e, -radius) < A(27) / 2,
                "calibration",
            )
        need(
            r.mag(self.p * self.lo, radius) > 6 and r.mag(self.p * self.hi, radius) < A(27) / 2,
            "scaling domain",
        )
        mid = (1 - self.delta).union(1 + self.delta)
        grads = geometry(self.allsky, self.pm, mid, True)
        need(grads[0] > 0 and grads[1] < 0 and grads[2] > 0, grads)
        self.grads = grads

    def value(self, q, near=True, gradient=False):
        ang = self.corner if near else self.allsky
        h, N, hq, Np = geometry(ang, self.pm, q)
        if not (N > 0 and hq > 0 and h > 0 and h < 1):
            return None
        # At fixed q minimize by maximizing p1. Relax p2<=p2max for lower bounds.
        s = self.a.r
        if gradient:
            g = s.mag(self.p * q, self.R)
            m2 = light(g)
            return (
                2 * Np / N + (q - 1 + 2 * h) / hq - 3 / q - 5 * deriv(g) * m2 / (q * (self.m1 + m2))
            )
        total = self.m1 + light(s.mag(self.p * q.lower(), self.R))
        return (
            sq(m.K * N)
            * m.D0
            * hq.sqrt()
            / (8 * h * (1 - h) * m.V0 * sq(q) * q * self.p**3 * total)
        )

    def test(self, q, threshold):
        need(1 - self.delta < q < 1 + self.delta, "trial outside central interval")
        p2 = self.p * q
        need(abs(p2 - self.a.r.p) < self.R * self.a.r.e, "upper example")
        # q is a small Arb enclosure of a single number, do not round the
        # mass upwards in the upper test.
        h, N, hq, _ = geometry(self.corner, self.pm, q)
        total = self.m1 + light(self.a.r.mag(p2, self.R))
        v = (
            sq(m.K * N)
            * m.D0
            * hq.sqrt()
            / (8 * h * (1 - h) * m.V0 * sq(q) * q * self.p**3 * total)
        )
        need(v < threshold, ("witness", v, threshold))
        return v

    def prove(self, threshold):
        left, right = 1 - self.delta, 1 + self.delta
        stack = [(self.lo, left, False, 0), (right, self.hi, False, 0), (left, right, True, 0)]
        n = 0
        while stack:
            lo, hi, near, level = stack.pop()
            n += 1
            need(n < 50000 and level < 120, ("undecided", lo, hi, threshold))
            q = lo.union(hi)
            f = self.value(q, near)
            if f is not None and f > threshold:
                continue
            mid = (lo + hi) / 2
            need(lo < mid < hi, "dyadic cover")
            if near and f is not None:
                slope = self.value(q, near, True)
                if slope is not None:
                    v = self.value(mid)
                    # Integrate bounded log derivative from mid to each point.
                    if v is not None and v > threshold * (abs(slope) * (hi - lo) / 2).exp():
                        continue
            stack.extend(((lo, mid, near, level + 1), (mid, hi, near, level + 1)))
        return n


def raw_state(a, R, errors, p, q, signs):
    """Coordinates of a trial point in the original tangent bases."""
    data = []
    for i, (s, pi) in enumerate(((a.l, p), (a.r, q))):
        t, u = errors[2 * i : 2 * i + 2]
        e, f = signs[2 * i : 2 * i + 2]
        need({t, u, e, f} <= {-1, 0, 1}, "signs")
        t, u, e, f = (v * R for v in (t, u, e, f))
        g = s.mag(pi, R)
        need(6 < g < A(27) / 2, "calibration witness")
        a0 = s.ra * m.PI / 180
        b0 = s.dec * m.PI / 180
        alpha = a0 + t * s.era / b0.cos() / m.D0
        delta = b0 + u * s.edec / m.D0
        ma, md = s.local[0]
        data.append((alpha, delta, pi, ma + s.ea * e, md + s.eb * f, g))
    return data


def two_endpoints(a, R):
    # Use the maximum common parallax and choose the PM endpoints
    # attenuating the nominal signed normal projection.
    pole = m.unit(m.cross(a.l.sight, a.r.sight))
    hi1, hi2 = a.l.p + R * a.l.e, a.r.p + R * a.r.e
    need(hi1 < hi2 or hi2 < hi1, "distinct endpoints")
    p = min(hi1, hi2)

    def sign(x):
        need(x > 0 or x < 0, "sign")
        return 1 if x > 0 else -1

    s = sign(a.gdif[1])
    signs = []
    for star, k in ((a.l, s), (a.r, -s)):
        need(p > star.p - R * star.e, "lower boundary")
        for v in (star.east, star.north):
            signs.append(k * sign(m.dot(v, pole)))
    return raw_state(a, R, (0,) * 4, p, p, signs)


def decimal_grid(integer, places):
    return A(integer) / 10**places


def extremum(a, angles, which):
    """Bracket global infima. Integers used to specify rational endpoints."""
    need(a.i == LAST, "last row")
    if which == "radius":
        coefficient = 11207312675458754161 if angles else 11214413578616585335
        places = 18
        q = decimal_grid(100000000129432940712619 if angles else 100000000129537168144165, 23)
        lo, hi = [decimal_grid(coefficient + i, places) for i in range(2)]
        lim = A(11) / 10
        n = Limit(a, lo, angles).prove(lim)
        R = hi
    else:
        coefficient = 1240072459079737810 if angles else 1240313561015948830
        places = 18
        q = decimal_grid(100000000124338573701232 if angles else 100000000124401429862273, 23)
        lo, hi = [decimal_grid(coefficient + i, places) for i in range(2)]
        R = A(8)
        n = Limit(a, R, angles).prove(lo)
        lim = hi
    c = Limit(a, R, angles)
    test = c.test(q, lim)
    s = int(angles)
    point = raw_state(a, R, (s, s, -s, -s), c.p, c.p * q, (-1, 1, 1, -1))
    return coefficient, places, n, test, lim, point
