"""Interval model for two independent Gaia solutions at their own distances.
Units: mas, mas/Julian yr, au, km/s and solar masses. No stochastic sampling.
Original code, dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import csv
import hashlib

from extract import FIELDS, HERE, members, need
from flint import arb as A
from flint import ctx

SAMPLE = "316f6d4d4978fc0531463f825812f9148705aee467af8d0f21a7e0ead434ead5"
BINS = ("250-500", "500-1000", "1000-1500")


def data():
    path = HERE / "sample.csv"
    need(hashlib.sha256(path.read_bytes()).hexdigest() == SAMPLE, "bad input")
    refs = members()
    with path.open(encoding="ascii", newline="") as f:
        it = csv.DictReader(f)
        need(it.fieldnames == FIELDS, "header")
        for i, r in zip(sorted(refs), it, strict=True):
            old = refs[i]
            need(all(r[k] == old[k] for k in FIELDS[:4]), i)
            yield r, old


def sq(x):
    return x * x


def norm(x, y):
    return (sq(x) + sq(y)).sqrt()


def constants(bits):
    need(bits >= 112, "precision")
    ctx.prec = bits
    global PI, K, V0, D0, LN10, ML, SLOPE
    PI = A.pi()
    au = A(149597870700)
    K = au / (1000 * 31557600)
    V0 = A(132712440018000000000) / (au * 1000000)
    D0 = 1000 * 648000 / PI
    LN10 = A(10).log()
    # Chevalier et al., Table 4, central row. All printed decimals fixed.
    ML = tuple(A(n) / 10**7 for n in (31290000, -15406000, 2751300, -216610, 5991))
    SLOPE = A(45) / 100
    # Certify -0.18 < d log10(m)/d M_G < 0 over the calibration interval.
    for j in range(2048):
        t = 6 + A(15) / 4096 * A(j).union(A(j + 1))
        slope = ML[1] + t * (2 * ML[2] + t * (3 * ML[3] + 4 * ML[4] * t))
        need(0 < -slope * 5 / 2 < SLOPE, "mass derivative")


def light(g):
    a, b, c, d, e = ML
    return (LN10 * (a + g * (b + g * (c + g * (d + g * e))))).exp()


def magnitude(g, fg, p, f):
    return g + 5 * ((p / 100).log() - (1 + f / fg).log() / 2) / LN10


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def cross(a, b):
    u, v, w = a
    x, y, z = b
    return v * z - w * y, w * x - u * z, u * y - v * x


def unit(v):
    length = dot(v, v).sqrt()
    need(length > 0, "degenerate direction")
    return tuple(c / length for c in v)


def basis(star):
    sa, ca = (PI * star.ra / 180).sin_cos()
    sd, cd = (PI * star.dec / 180).sin_cos()
    return (cd * ca, cd * sa, sd), (-sa, ca, A(0)), (-sd * ca, -sd * sa, cd)


class Star:
    """The last two columns of the conditional proper motion map are free."""

    def __init__(self, row, i):
        def get(name):
            # The input repr is round-trip binary64, not an exact decimal.
            x = float(row[name + str(i)])
            a = A(x)
            n, d = x.as_integer_ratio()
            need(a * d == n, "input conversion")
            return a

        self.ra, self.dec = get("ra"), get("dec")
        self.era, self.edec = get("ra_error"), get("dec_error")
        self.p, self.e = get("parallax"), get("parallax_error")
        self.g, self.fg = get("phot_g_mean_mag"), get("phot_g_mean_flux_over_error")
        self.sight, self.east, self.north = basis(self)
        ea, eb = self.ea, self.eb = get("pmra_error"), get("pmdec_error")
        pa, pb, ab = get("parallax_pmra_corr"), get("parallax_pmdec_corr"), get("pmra_pmdec_corr")
        h = (1 - pa * pa).sqrt()
        k = (ab - pa * pb) / h
        last = (1 - pb * pb - k * k).sqrt()
        need(min(self.e, ea, eb, h, last) > 0 and self.p > 8 * self.e and self.fg > 8, "error map")
        self.local = (
            (get("pmra"), get("pmdec")),
            (pa * ea, pb * eb),
            (h * ea, k * eb),
            (A(0), last * eb),
        )
        # These extrema enlarge the joint ball to independent coordinate intervals.
        self.bright = self.mag(self.p - 8 * self.e, 8)
        self.faint = self.mag(self.p + 8 * self.e, -8)
        need(self.bright > 6 and self.faint < A(27) / 2, "mass relation out of range")
        self.lip = light(self.bright) * SLOPE / self.fg

    def mag(self, p, f):
        return magnitude(self.g, self.fg, p, f)

    def project(self, pole, ch):
        along = cross(pole, self.sight)
        c, d = dot(along, self.east), dot(along, self.north)
        need(abs(c * c + d * d - 1) < A("1e-14"), "local basis")
        # Include cos(theta/2) in the first component and K in both.
        self.g0, self.a, self.b, self.c = tuple(
            (K * ch * (c * x + d * y), K * (c * y - d * x)) for x, y in self.local
        )


class Pair:
    def __init__(self, row, old):
        self.i = int(row["row1"])
        self.bin = BINS.index(row["bin_au"])
        self.old = old
        l, r = self.l, self.r = Star(row, 1), Star(row, 2)
        pole = unit(cross(l.sight, r.sight))
        dv = sub(l.sight, r.sight)
        self.sh = dot(dv, dv).sqrt() / 2
        self.ch = (1 - self.sh * self.sh).sqrt()
        need(0 < self.sh < A("0.01") and self.ch > 0, "angle")
        for star in l, r:
            star.project(pole, self.ch)
        self.e = norm(l.e, r.e)
        self.a, self.b = l.e / self.e, r.e / self.e
        self.p0 = l.p * sq(self.b) + r.p * sq(self.a)
        self.d0 = (l.p - r.p) / self.e
        self.px = l.e * self.b
        self.pl = l.e * self.a
        self.pr = r.e * self.b
        self.pm = (self.pl - self.pr) / 2
        self.gdif = sub(r.g0, l.g0)
        self.gsum = tuple(x + y for x, y in zip(r.g0, l.g0))
        self.yfac = self.e * self.ch / (2 * self.sh)
        # Recompute the *old* statistic under its own conventions.
        s = A(float(row["pairdistance"])) * 3600 * 1000 / self.p0
        v = norm(self.gdif[0] / self.ch, self.gdif[1]) / self.p0
        mass = light(l.mag(self.p0, 0)) + light(r.mag(self.p0, 0))
        self.u = v * (s / (V0 * mass)).sqrt()
        need(abs(self.u - A(float(old["u"]))) < A("1e-8"), self.i)
        need((s >= [250, 500, 1000][self.bin]) and (s < [500, 1000, 1500][self.bin]), self.i)
        for key, cut in (("above12", A(6) / 5), ("above_sqrt2", A(2).sqrt())):
            need(self.u > cut if int(old[key]) else self.u < cut, self.i)

    def parameters(self, x, y):
        # y=(true p1 - true p2)/e, t=y-d0, x the orthogonal coordinate.
        t = y - self.d0
        z1 = self.b * x + self.a * t
        z2 = self.a * x - self.b * t
        u = self.p0 + self.px * x
        return u + self.pl * y, u - self.pr * y, z1, z2

    def witness(self, point, cap):
        """At an EXACT proposed point, return norm², depth and min required mass factor.
        cap is the absolute bound on the mean of the two radial velocities, or None.
        """
        x, y, b1, c1, b2, c2, f1, f2 = point
        l, r = self.l, self.r
        p, q, z1, z2 = self.parameters(x, y)
        cost = sq(x) + sq(y - self.d0) + sum(sq(u) for u in point[2:])
        need(p > 0 and q > 0 and l.fg + f1 > 0 and r.fg + f2 > 0, "bad witness")
        depth = self.yfac * y / ((p + q) / 2)
        rho = D0 * self.sh * (1 / p + 1 / q) * (1 + sq(depth)).sqrt()
        m = light(l.mag(p, f1)) + light(r.mag(q, f2))

        def component(j):
            return (r.g0[j] + r.a[j] * z2 + r.b[j] * b2 + r.c[j] * c2) / q - (
                l.g0[j] + l.a[j] * z1 + l.b[j] * b1 + l.c[j] * c1
            ) / p

        u = component(0)
        vt = A(0) if cap is None else (abs(u) - 2 * cap * self.sh).max(A(0))
        v2 = sq(vt) + sq(component(1))
        return cost, depth, v2 * rho / (2 * V0 * m)
