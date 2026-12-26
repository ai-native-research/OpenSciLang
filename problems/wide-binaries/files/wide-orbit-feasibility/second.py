"""Stand-alone exclusion check for all 18 models and four depth thresholds. No imports of the search code.
2026 dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import csv
import math
from pathlib import Path

from flint import arb as B
from flint import ctx

ctx.prec = 224
rad = B.pi() / 180
au = 149597870700
pc_mas = 3600000 / rad
k = B(au) / 31557600000
grav = B(132712440018000) / au
log = B(10).log()
here = Path(__file__).resolve().parent


def require(x, message):
    if not x:
        raise ArithmeticError(message)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def plus(a, b, t=1):
    return tuple(x + t * y for x, y in zip(a, b, strict=True))


def scaled(a, t):
    return tuple(t * x for x in a)


def normal(u):
    return scaled(u, 1 / dot(u, u).sqrt())


def star(row, i):
    def val(k):
        n, d = float(row[k + str(i)]).as_integer_ratio()
        return B(n) / d

    a, d = rad * val("ra"), rad * val("dec")
    line = (a.cos() * d.cos(), a.sin() * d.cos(), d.sin())
    east = (-a.sin(), a.cos(), B(0))
    north = (-a.cos() * d.sin(), -a.sin() * d.sin(), d.cos())
    m = plus(scaled(east, val("pmra")), north, val("pmdec"))
    e = scaled(east, val("pmra_error"))
    f = scaled(north, val("pmdec_error"))
    r, s, t = map(val, ("parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr"))
    shift = plus(scaled(e, r), f, s)

    def variance(w):
        x, y = dot(e, w), dot(f, w)
        return x * x + y * y + 2 * t * x * y - dot(w, shift) ** 2

    G = val("phot_g_mean_mag")
    sn = val("phot_g_mean_flux_over_error")

    # For the entire flux interval, evaluate the polynomial by interval arithmetic
    # around a nominal magnitude, without using the sign of its first derivative.
    def mass(p, flux):
        g = G + B(5) / log * ((p / 100).log() - (1 + flux / sn).log() / 2)
        require(6 < g < B(27) / 2, "domain")
        m = g.mid()
        t = g - m
        a, b, c, d, e = (B(n) / 10000000 for n in (31290000, -15406000, 2751300, -216610, 5991))
        y0 = a + b * m + c * m**2 + d * m**3 + e * m**4
        y1 = b + 2 * c * m + 3 * d * m * m + 4 * e * m**3
        y2 = c + 3 * d * m + 6 * e * m * m
        y3 = d + 4 * e * m
        return ((y0 + t * (y1 + t * (y2 + t * (y3 + t * e)))) * log).exp().upper()

    return val("parallax"), val("parallax_error"), line, m, shift, variance, mass


def verify(row, radius, factor, cap, depth):
    # z is the sharper star's normalized parallax residual and y=(p1-p2)/err2.
    a, b = sorted((star(row, i) for i in (1, 2)), key=lambda s: float(s[1]))
    p0, ep, l, m, dm, v1, light1 = a
    q0, eq, r, n, dn, v2, light2 = b
    delta = plus(r, l, -1)
    total = plus(l, r)
    c = dot(total, total).sqrt()
    s = dot(delta, delta).sqrt()
    require(s > 0 and c > 0, "geometry")
    along = normal(delta)
    x, y, z = l
    X, Y, Z = r
    across = normal((y * Z - z * Y, z * X - x * Z, x * Y - y * X))
    diff = plus(n, m, -1)

    def entries(cov):
        sx, sy = cov(along), cov(across)
        return tuple(map(float, (sx, sy, cov(plus(along, across)) - sx - sy)))

    co1, co2 = entries(v1), entries(v2)
    R = B(radius)
    fac = B(factor) / 10
    limit = B(1)
    while limit * eq < abs(p0 - q0) + R * (ep + eq) + 1:
        limit *= 2
    require(limit * eq > abs(p0 - q0) + R * (ep + eq), "coverage")
    if depth == 0:
        limit = B(0)

    def excluded(a, b, f, g, h):
        z = a.union(b)
        y = f.union(g)
        w = (p0 - q0 + z * ep) / eq - y
        rest = (R**2 - z.abs_lower() ** 2 - w.abs_lower() ** 2).upper()
        if rest < 0:
            return True
        p = p0 + z * ep
        q = p - eq * y
        P = p.intersection(p0 + ep * (-R).union(R))
        # Ignore a box if the second parallax is plainly beyond its range.
        qfull = q0 + eq * (-R).union(R)
        if not q.overlaps(qfull):
            return True
        Q = q.intersection(qfull)
        require(P > 0 and Q > 0, "parallaxes")
        A = (P + Q).lower() * s
        T = y.abs_lower() * eq * c
        if depth is not None and T > depth * (P + Q).upper() * s:
            return True
        rho = pc_mas * (A * A + T * T).sqrt() / (2 * P.upper() * Q.upper())
        fr = rest.sqrt()
        flux = (-fr).union(fr)
        M = light1(P, flux) + light2(Q, flux)
        v = (2 * grav * fac * M / rho).sqrt()
        # Conditional tangential velocity difference from ICRS vectors.
        d = plus(plus(scaled(diff, P), m, eq * y), dn, P * w)
        u = scaled(plus(d, dm, -Q * z), k / (P * Q))
        rv = B(0) if cap is None else cap * s
        left = dot(u, along)
        right = dot(u, across)

        # Test directions obtained from central values, then a discrete grid.
        # A successful bound holds throughout this rectangle for all 6 free coordinates.
        def proves(i, j):
            vec = plus(scaled(along, B(i)), across, B(j))
            prod = B(i) * left + B(j) * right
            size = (B(i) ** 2 + B(j) ** 2).sqrt()
            rpart = rv * abs(B(i))
            noise = (v1(vec) / P.lower() ** 2 + v2(vec) / Q.lower() ** 2).upper()
            require(noise >= 0, "variance")
            return prod > rpart + v * size + k * (rest * noise).sqrt()

        sy = math.copysign(1.0, float(right))
        if proves(0, sy):
            return True
        if cap is not None:
            xx = float(left)
            d = math.copysign(max(0, abs(xx) - float(rv)), xx)
            t = math.atan2(float(right), d)
            if proves(math.cos(t), math.sin(t)):
                return True
            if h >= 6:
                x0, y0, xy = (
                    float(k) ** 2 * float(rest) * (x / float(P) ** 2 + y / float(Q) ** 2)
                    for x, y in zip(co1, co2, strict=True)
                )

                def margin(t):
                    i, j = math.cos(t), math.sin(t)
                    return (
                        i * xx
                        + j * float(right)
                        - float(rv) * abs(i)
                        - math.sqrt(max(0, x0 * i * i + y0 * j * j + xy * i * j))
                    )

                step = math.pi / 12
                u0 = max((t + c0 * step for c0 in range(-6, 7)), key=margin)
                for _ in range(15):
                    step /= 2
                    u0 = max((u0 - step, u0, u0 + step), key=margin)
                io, jo = math.cos(u0), math.sin(u0)
                if proves(io, jo):
                    return True
                if h >= 12:
                    vec = plus(scaled(along, B(io)), across, B(jo))
                    prod = B(io) * left + B(jo) * right - rv * abs(B(io))
                    norm = (B(io) ** 2 + B(jo) ** 2).sqrt()
                    noise = (v1(vec) / P.lower() ** 2 + v2(vec) / Q.lower() ** 2).upper()
                    require(noise >= 0, "variance")

                    def shell(lo, hi, lev):
                        fl = (-hi).union(hi)
                        mass = light1(P, fl) + light2(Q, fl)
                        rhs = (
                            norm * (2 * grav * fac * mass / rho).sqrt()
                            + k * ((rest - lo**2).max(B(0)) * noise).sqrt()
                        )
                        if prod > rhs:
                            return True
                        if lev >= 9:
                            return False
                        m0 = (lo + hi) / 2
                        return shell(lo, m0, lev + 1) and shell(m0, hi, lev + 1)

                    if shell(B(0), fr.upper(), 0):
                        return True
        return False

    stack = [(-R, R, -limit, limit, 0)]
    count = 0
    while stack:
        a, b, f, g, h = stack.pop()
        count += 1
        require(h < 100 and count < 250000, ("incomplete", row["row1"], a, b, f, g, h))
        if excluded(a, b, f, g, h):
            continue
        if g - f > b - a:
            mid = (f + g) / 2
            require(f < mid < g, "split y")
            stack.extend([(a, b, f, mid, h + 1), (a, b, mid, g, h + 1)])
        else:
            mid = (a + b) / 2
            require(a < mid < b, "split z")
            stack.extend([(a, mid, f, g, h + 1), (mid, b, f, g, h + 1)])
    return count


def read(name):
    with (here / (name + ".csv")).open(encoding="ascii") as f:
        return list(csv.DictReader(f))


def main():
    index = {r["row1"]: r for r in read("sample")}
    results = read("results")

    def opt(v):
        return int(v) if v else None

    require(
        len(index) == len(results) == 4762 and set(index) == {r["row1"] for r in results}, "rows"
    )
    n = 0
    for spec in read("counts"):
        label = spec["model"]
        cases = [r["row1"] for r in results if r[label] == "N"]
        params = [opt(spec[k]) for k in ("radius", "mass_tenths", "abs_rv", "abs_D")]
        require(len(cases) == int(spec["total"]), label)
        checked = [verify(index[i], *params) for i in cases]
        n += len(checked)
        print(label, len(checked), sum(checked), max(checked), flush=True)
    for item in read("depth"):
        row = item["row1"]
        d = int(item["D_excluded_through"])
        print(row, d, verify(index[row], 5, 11, 50, d), flush=True)
        n += 1
    print("Verified exclusions including depth", n)


if __name__ == "__main__":
    main()
