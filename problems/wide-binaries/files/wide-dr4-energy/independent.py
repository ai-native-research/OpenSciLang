"""Second route. No import of the search, matching or data adapter code.
Reconstruct DR3 links by forward propagation, verify positive points in ICRS
and re-exclude boxes in a different coordinate system. See methods.md.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6). Flux-shell idea adapted
from the same author's wide-orbit-feasibility/second.py.
"""

import argparse
import hashlib
import math
import struct
from collections import Counter
from dataclasses import asdict
from pathlib import Path

from cases import CASES, HERE, POINT, Case, read
from flint import arb as B
from flint import ctx

ctx.prec = 224
D2R = B.pi() / 180
DIST = 3600000 / D2R
VEL = B(1495978707) / 315576000
GM = B(132712440018000) / 149597870700
LOG = B(10).log()
ZERO = (B(0),) * 8


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def add(u, v):
    return tuple(x + y for x, y in zip(u, v, strict=True))


def sub(u, v):
    return tuple(x - y for x, y in zip(u, v, strict=True))


def scale(t, u):
    return tuple(t * x for x in u)


def inner(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def length(v):
    return inner(v, v).sqrt()


def exact(x):
    n, d = float(x).as_integer_ratio()
    return B(n) / d


def arc(row, years):
    """Displace a unit vector along its tangent. Return the new unit vector."""
    a, d = map(math.radians, (float(row["ra"]), float(row["dec"])))
    x, y, c, s = math.cos(a), math.sin(a), math.cos(d), math.sin(d)
    u = (x * c, y * c, s)
    if not years:
        return u
    t = math.radians(years / 3600000)
    tangent = add(
        scale(t * float(row["pmra"]), (-y, x, 0)),
        scale(t * float(row["pmdec"]), (-s * x, -s * y, c)),
    )
    z = add(u, tangent)
    return scale(1 / math.hypot(*z), z)


def aligned(old, new, agis, edges, members):
    """Select before reading the main calculation's answer. Include outside edges."""
    links = [{}, {}, {}]
    peaks = [0.0, 0.0, 0.0]
    used = [set(), set(), set()]
    for edge in edges:
        i, j = edge["dr3_source_id"], edge["source_id"]
        e, a, g = old[i], new[j], agis[j]
        if (
            not all(e[k] for k in ("pmra", "pmdec", "phot_g_mean_mag"))
            or not a["phot_g_mean_mag"]
        ):
            continue
        if (
            not -0.25
            <= float(a["phot_g_mean_mag"]) - float(e["phot_g_mean_mag"])
            <= 0.35
        ):
            continue
        check(
            float(e["ref_epoch"]) == 2016 and float(a["ref_epoch"]) == 2017.5, "epoch"
        )
        pairs = [(arc(e, 1.5), arc(a, 0)), (arc(e, 1.5), arc(g, 0))]
        if g["pmra"] and g["pmdec"]:
            pairs.append((arc(e, 0), arc(g, -1.5)))
        for q, (u, v) in enumerate(pairs):
            dist = math.degrees(2 * math.asin(math.dist(u, v) / 2)) * 3600000
            threshold = 10 if q == 0 else 60
            if dist < threshold:
                check(j not in used[q], "reverse collision")
                used[q].add(j)
                if i in members:
                    check(i not in links[q], "duplicate")
                    links[q][i] = j
                    peaks[q] = max(peaks[q], dist)
    check(
        links[0].keys() == members and links[0] == links[1] == links[2],
        "map disagreement",
    )
    print("Cross-check peaks in mas", *[round(x, 6) for x in peaks])
    return links[0]


def unique(rows, key):
    out = {r[key]: r for r in rows}
    check(len(rows) == len(out), "duplicate key")
    return out


def inputs(data):
    def table(k):
        return read(data / (k + ".csv"))

    sample = read(HERE.parent / "wide-orbit-feasibility" / "sample.csv")
    prior = unique(read(HERE.parent / "wide-high-acc" / "pairs.csv"), "row1")
    stars = {r["source_id" + i] for r in sample for i in "12"}
    check(len(stars) == 9524 and len(sample) == len(prior) == 4762, "coverage")
    old, src, agis = (unique(table(k), "source_id") for k in ("old", "source", "astro"))
    reverse = table("reverse")
    cross = table("cross")
    fwd = {(r["dr3_source_id"], r["source_id"]) for r in cross}
    check(len(fwd) == len(cross) == 9725 and len(reverse) == 10009, "edges")
    check(
        {
            (r["dr3_source_id"], r["source_id"])
            for r in reverse
            if r["dr3_source_id"] in stars
        }
        == fwd,
        "edge loss",
    )
    ids = aligned(old, src, agis, reverse, stars)
    official = {
        r["dr3_source_id"]: r["source_id"]
        for r in cross
        if r["probable_match"] == "true"
    }
    hit = {r["source_id"] for name in ("acc", "multiple", "orbit") for r in table(name)}
    check(all(ids[i] == j for i, j in official.items()), "official links")
    digest = hashlib.sha256()
    samples = []
    for r in sample:
        p = prior[r["row1"]]
        before = []
        after = []
        original = [r["source_id" + i] for i in "12"]
        chosen = [ids[i] for i in original]
        for t, i, j in zip("12", original, chosen, strict=True):
            check(p["source_id" + t] == i and p["bin_au"] == r["bin_au"], "old key")
            check(
                all(
                    float(old[i][k]) == float(r[k + t])
                    for k in ("ra", "dec", "pmra", "pmdec")
                ),
                "old columns",
            )
            digest.update(f"{i},{j}\n".encode("ascii"))
            check(
                agis[j]["astrometric_params"] == "95"
                and agis[j]["astro_pipeline"] == "3",
                "solution",
            )
            before.append({k[:-1]: v for k, v in r.items() if k.endswith(t)})
            after.append(agis[j])
        status = "direct"
        if any(not src[j]["pmra"] or not src[j]["pmdec"] for j in chosen):
            status = "filled"
        if any(i not in official for i in original):
            status = "propagated"
        strict = all(
            0 < float(s["ruwe"]) < 1.2
            and int(s["ipd_frac_multi_peak"]) in (0, 1, 2)
            and s["unreliable_astrometry"] == "false"
            and float(s["parallax"]) / float(s["parallax_error"]) > 50
            for s in after
        )
        meta = {
            "row1": r["row1"],
            "bin_au": r["bin_au"],
            "stage": status,
            "trajectory": str(int(bool(hit.intersection(chosen)))),
            "used_nss": str(
                int(
                    any(
                        src[j]["astrometry_origin"] != "all_source_astrometry"
                        for j in chosen
                    )
                )
            ),
            "changed_id": str(int(chosen != original)),
            "strict_agis": str(int(strict)),
        }
        samples.append((before, after, meta, r["pairdistance"]))
    return samples, digest.hexdigest()


def mass_value(g):
    check(g > 6 and g < B(27) / 2, "absolute magnitude")
    z = 31290000 - 15406000 * g + 2751300 * g**2 - 216610 * g**3 + 5991 * g**4
    return (LOG * z / 10000000).exp()


def mass_bound(g):
    """Quartic Taylor identity gives an upper bound over a whole interval."""
    check(g > 6 and g < B(27) / 2, "mass domain")
    x = g.mid()
    h = g - x
    z = 31290000 - 15406000 * x + 2751300 * x**2 - 216610 * x**3 + 5991 * x**4
    b = -15406000 + 5502600 * x - 649830 * x**2 + 23964 * x**3
    c = 2751300 - 649830 * x + 35946 * x * x
    d = -216610 + 23964 * x
    return ((z + h * (b + h * (c + h * (d + 5991 * h)))) * LOG / 10000000).exp().upper()


class Sky:
    def __init__(self, r):
        self.ra = exact(r["ra"]) * D2R
        self.dec = exact(r["dec"]) * D2R
        sd, cd = self.dec.sin_cos()
        sa, ca = self.ra.sin_cos()
        self.line = (ca * cd, sa * cd, sd)
        self.east = (-sa, ca, B(0))
        self.north = (-ca * sd, -sa * sd, cd)


class Source:
    def __init__(self, z, stars, sky, case, fixed):
        # Direct extraction by parameter. The bit masks select whole maps.
        mask = case.mask
        self.sky = sky
        old, new = stars

        def value(n, key, small=False):
            value = (new if mask & n else old)[z][key]
            if small and case.mode == "float32":
                value = struct.unpack("f", struct.pack("f", float(value)))[0]
            return exact(value)

        self.g = value(0, "phot_g_mean_mag")
        self.sn = value(0, "phot_g_mean_flux_over_error")
        self.p = value(2, "parallax")
        if case.mode == "mean":
            a, b = (new, old) if mask & 2 else (old, new)
            mean = (exact(b[0]["parallax"]) + exact(b[1]["parallax"])) / 2
            self.p = mean + (exact(a[z]["parallax"]) - exact(a[1 - z]["parallax"])) / 2
        self.motion = value(4, "pmra"), value(4, "pmdec")
        w = (B(case.numerator) / case.denominator).sqrt()
        self.sig = value(8, "parallax_error", True) * w
        self.se = value(16, "pmra_error", True) * w
        self.snorth = value(16, "pmdec_error", True) * w
        self.r, self.s, self.t = (
            B(0) if case.mode == "diagonal" else value(32, k, True)
            for k in ("parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr")
        )
        r, s, t = self.r, self.s, self.t
        self.det = (1 - s * s) * (1 - r * r) - (t - s * r) ** 2
        check(
            self.det > 0
            and 1 - r * r > 0
            and self.sig > 0
            and self.se > 0
            and self.snorth > 0,
            "positive definite",
        )
        self.offset = (r * self.se, s * self.snorth)
        self.fixed = fixed if case.mode == "fixed" else None

    def absolute(self, p, f):
        if self.fixed is not None:
            p, f = self.fixed, B(0)
        return self.g + 5 - 5 * ((1000 / p).log() + (1 + f / self.sn).log() / 2) / LOG

    def cartesian(self, z, b, c, f):
        r, s, t = self.r, self.s, self.t
        h = (1 - r * r).sqrt()
        k = (t - r * s) / h
        u = r * z + h * b
        v = s * z + k * b + (1 - s * s - k * k).sqrt() * c
        # Adjugate rather than a sum of squares in Cholesky coordinates.
        mahal = (
            z * z * (1 - t * t)
            + u * u * (1 - s * s)
            + v * v * (1 - r * r)
            + 2 * (z * u * (s * t - r) + z * v * (r * t - s) + u * v * (r * s - t))
        ) / self.det
        p = self.p + self.sig * z
        check(p > 0 and self.sn + f > 0, "nonpositive flux or distance")
        alpha = self.motion[0] + self.se * u
        delta = self.motion[1] + self.snorth * v
        pos = scale(DIST / p, self.sky.line)
        vel = scale(
            VEL / p, add(scale(alpha, self.sky.east), scale(delta, self.sky.north))
        )
        return mahal + f * f, pos, vel, mass_value(self.absolute(p, f))


def positive(stars, pt, V):
    a, b = stars
    x, y, u, v, w, z, f, g = pt
    e = (a.sig**2 + b.sig**2).sqrt()
    t = y - (a.p - b.p) / e
    d1 = (x * b.sig + t * a.sig) / e
    d2 = (x * a.sig - t * b.sig) / e
    left, r1, v1, m1 = a.cartesian(d1, u, v, f)
    right, r2, v2, m2 = b.cartesian(d2, w, z, g)
    cost = left + right
    check(
        abs(cost - x * x - t * t - u * u - v * v - w * w - z * z - f * f - g * g)
        < B("1e-37"),
        "cost disagreement",
    )
    dr = sub(r2, r1)
    dv = sub(v2, v1)
    plus = add(b.sky.line, a.sky.line)
    minus = sub(b.sky.line, a.sky.line)
    mean = -inner(dv, minus) / inner(minus, minus)
    if V is not None:
        mean = mean.max(B(-V)).min(B(V))
    half = -inner(dv, plus) / inner(plus, plus)
    rest = add(add(dv, scale(mean, minus)), scale(half, plus))
    D = inner(dr, plus) * length(minus) / (inner(dr, minus) * length(plus))
    radius = length(dr)
    L = inner(rest, rest) * radius / (2 * GM * (m1 + m2))
    return cost, D, L, radius


def ensure_point(result, case, pt):
    c, D, L, _ = result
    check(c < case.R**2 and 10 * L < case.mass10, "energy or radius")
    if case.D == 0:
        check(pt[1] == 0 and abs(D) < B("1e-33"), "equal distance")
    elif case.D is not None:
        check(abs(D) < case.D, "depth")


def geometry(a, b):
    """Forward great-circle bearings from spherical trigonometry."""
    lng = b.ra - a.ra
    sl, cl = lng.sin_cos()
    sa, ca = a.dec.sin_cos()
    sb, cb = b.dec.sin_cos()
    h2 = ((b.dec - a.dec) / 2).sin() ** 2 + ca * cb * (lng / 2).sin() ** 2
    h, k = h2.sqrt(), (1 - h2).sqrt()
    sint = 2 * h * k
    check(sint > 0, "sight lines")
    tangent1 = (cb * sl / sint, (ca * sb - sa * cb * cl) / sint)
    tangent2 = (ca * sl / sint, (ca * sb * cl - sa * cb) / sint)
    check(
        all(abs(inner(t, t) - 1) < B("1e-48") for t in (tangent1, tangent2)), "bearing"
    )
    return h, k, tangent1, tangent2


def projected(s, t, C):
    """Linear forms for nominal PM, conditional offset and residual covariance."""
    u, v = t
    along = (C * u, C * v)
    normal = (-v, u)

    def push(x):
        return inner(along, x), inner(normal, x)

    def variance(d):
        x, y = add(scale(d[0], along), scale(d[1], normal))
        j, k = x * s.se, y * s.snorth
        return j * j + k * k + 2 * s.t * j * k - (s.r * j + s.s * k) ** 2

    xx, yy = variance((1, 0)), variance((0, 1))
    twice = variance((1, 1)) - xx - yy
    check(xx > 0 and 4 * xx * yy > twice * twice, "projected covariance")
    return push(s.motion), push(s.offset), (xx, twice, yy)


def exclusion(stars, case):
    """Search *for a proof of exclusion*, never for a feasible point."""
    a, b = sorted(stars, key=lambda s: float(s.sig))
    S, C, ta, tb = geometry(a.sky, b.sky)
    m1, u1, Q1 = projected(a, ta, C)
    m2, u2, Q2 = projected(b, tb, C)
    dm = sub(m2, m1)
    R = B(case.R)
    rv = B(0) if case.V is None else 2 * S * case.V
    gain = 2 * GM * case.mass10 / 10
    # Box variables are the sharper star's standardised parallax residual
    # and the physical parallax difference divided by the OTHER error.
    limit = B(1)
    target = abs(a.p - b.p) + R * (a.sig + b.sig)
    while not limit * b.sig > target:
        limit *= 2
    if case.D == 0:
        limit = B(0)
    full = (-R).union(R)
    minmax = b.p + b.sig * full

    def covered(z0, z1, y0, y1, level):
        z = z0.union(z1)
        dy = y0.union(y1)
        w = (a.p - b.p + a.sig * z) / b.sig - dy
        spare = (R * R - z.abs_lower() ** 2 - w.abs_lower() ** 2).upper()
        if spare < 0:
            return True
        p = a.p + a.sig * z
        q0 = p - dy * b.sig
        if not q0.overlaps(minmax):
            return True
        q = q0.intersection(minmax)
        check(p > 0 and q > 0, "positive distances")
        gap = dy.abs_lower() * b.sig
        if case.D is not None and gap * C > case.D * (p + q).upper() * S:
            return True
        product = p.upper() * q.upper()
        rmin = DIST * ((gap / product) ** 2 + 4 * S * S / product).sqrt()

        # Use the full possible flux interval for each star separately.
        def escape(fl):
            interval = (-fl).union(fl)
            mass = mass_bound(a.absolute(p, interval)) + mass_bound(
                b.absolute(q, interval)
            )
            return (gain * mass / rmin).sqrt()

        fr = spare.sqrt().upper()
        esc = escape(fr)
        # Exact identity: p*(mu2-mu1) + (p-q)*mu1 plus conditional terms.
        numerator = add(
            add(scale(p, dm), scale(b.sig * dy, m1)),
            sub(scale(p * w, u2), scale(q * z, u1)),
        )
        x, y = scale(VEL / (p * q), numerator)
        xx, xy, yy = add(
            scale((VEL / p.lower()) ** 2, Q1), scale((VEL / q.lower()) ** 2, Q2)
        )

        def test(i, j, shells=False):
            i, j = B(i), B(j)
            projection = i * x + j * y - rv * abs(i)
            size = (i * i + j * j).sqrt()
            var = (i * i * xx + i * j * xy + j * j * yy).upper()
            check(
                size > 0 and var > 0 and (case.V is not None or i == 0),
                "projected variance",
            )
            if projection > size * esc + (spare * var).sqrt():
                return True
            if not shells:
                return False

            # Split the norm of the two flux coordinates, not each one.
            def prove(lo, hi, n):
                rhs = size * escape(hi) + ((spare - lo * lo).max(B(0)) * var).sqrt()
                if projection > rhs:
                    return True
                if n == 0:
                    return False
                mid = (lo + hi) / 2
                return prove(lo, mid, n - 1) and prove(mid, hi, n - 1)

            return prove(B(0), fr, 10)

        if test(0, math.copysign(1, float(y))):
            return True
        if case.V is None:
            return False
        dx, dy0, c = map(float, (x, y, rv))
        angle = math.atan2(dy0, math.copysign(max(0.0, abs(dx) - c), dx))
        if test(math.cos(angle), math.sin(angle)):
            return True
        if level < 5:
            return False
        aa, ab, bb = [float(spare * t) for t in (xx, xy, yy)]

        def score(v):
            i, j = math.cos(v), math.sin(v)
            return (
                i * dx
                + j * dy0
                - c * abs(i)
                - math.sqrt(max(0.0, i * i * aa + i * j * ab + j * j * bb))
            )

        step = math.pi / 12
        best = max((angle + step * l for l in range(-6, 7)), key=score)
        for _ in range(17):
            step /= 2
            best = max((best - step, best, best + step), key=score)
        return test(math.cos(best), math.sin(best), level >= 12)

    pending = [(-R, R, -limit, limit, 0)]
    count = 0
    while pending:
        f, g, h, j, d = pending.pop()
        count += 1
        check(
            d <= 100 and count <= 300000, ("unfinished exclusion", case.label, d, count)
        )
        if covered(f, g, h, j, d):
            continue
        if g - f >= j - h:
            mid = (g + f) / 2
            check(f < mid < g, "z split")
            pending.extend(((f, mid, h, j, d + 1), (mid, g, h, j, d + 1)))
        else:
            mid = (h + j) / 2
            check(h < mid < j, "gap split")
            pending.extend(((f, g, h, mid, d + 1), (f, g, mid, j, d + 1)))
    return count


def contracted(one, two):
    # Same inclusion test, now with raw (unwhitened) conditional pivots.
    def cov(v):
        p, e, n = [exact(v[k + "_error"]) for k in ("parallax", "pmra", "pmdec")]
        return (
            p * p,
            e * e,
            n * n,
            p * e * exact(v["parallax_pmra_corr"]),
            p * n * exact(v["parallax_pmdec_corr"]),
            e * n * exact(v["pmra_pmdec_corr"]),
        )

    p, e, n, x, y, z = sub(cov(one), cov(two))
    if p < 0:
        return False
    check(p > 0, "parallax pivot")
    e -= x * x / p
    n -= y * y / p
    z -= x * y / p
    if e < 0:
        return False
    check(e > 0 and abs(n - z * z / e) > 0, "motion pivots")
    return n - z * z / e > 0


def crosscheck_groups(original, new, skies, row):
    nu = 0
    for key, release in (("e", original), ("a", new)):
        e1, e2 = (exact(t["parallax_error"]) for t in release)
        q1, q2 = (exact(t["parallax"]) for t in release)
        for level in (3, 5, 8):
            large = (q1 - q2) ** 2 > level**2 * (e1 * e1 + e2 * e2)
            check(int(large) == int(row[key + "_gap" + str(level)]), "gap group")
        if key == "e":
            p0 = (q1 / e1**2 + q2 / e2**2) / (1 / e1**2 + 1 / e2**2)
        else:
            nu = 1
        _, _, t1, t2 = geometry(*skies[nu])

        def projected_motion(source, t):
            east, north = exact(source["pmra"]), exact(source["pmdec"])
            return t[0] * east + t[1] * north, t[0] * north - t[1] * east

        a = projected_motion(release[0], t1)
        b = projected_motion(release[1], t2)
        vel2 = inner(sub(a, b), sub(a, b)) * (VEL / p0) ** 2
        mass = sum(
            mass_value(exact(star["phot_g_mean_mag"]) + 5 * (p0 / 100).log() / LOG)
            for star in original
        )
        # The pairdistance itself is passed separately from the old file.
        fast = vel2 * exact(row["pairdistance"]) * 3600000 / p0 > 2 * GM * mass
        check(int(fast) == int(row[key + "_fast"]), "speed group")
    i = 0
    for errs in (original, new):
        e = sum(exact(r["parallax_error"]) ** 2 for r in errs)
        for obs in (original, new):
            big = (exact(obs[1]["parallax"]) - exact(obs[0]["parallax"])) ** 2 > 25 * e
            check(int(big) == int(row["gap5_grid"][i]), "hybrid gap")
            i += 1
    flags = [contracted(a, b) for a, b in zip(original, new, strict=True)]
    check(int(all(flags)) == int(row["contract"]), "ellipsoid order")
    return p0, sum(flags)


def run(data, out):
    samples, digest = inputs(data)
    metrics = {r["metric"]: r["value"] for r in read(out / "checks.csv")}
    check(digest == metrics["link_digest"], "different source pairs")
    models = read(out / "models.csv")
    for spec, record in zip(CASES, models, strict=True):
        check(
            all(
                record[k] == ("" if x is None else str(x))
                for k, x in asdict(spec).items()
            ),
            "case metadata",
        )
    ledger = read(out / "results.csv")
    points = {}
    for p in read(out / "witnesses.csv"):
        key = (p["row1"], p["case"])
        check(key not in points, "duplicate point")
        points[key] = tuple(exact(float.fromhex(p[k])) for k in POINT)
    depth = unique(read(out / "depth.csv"), "row1")
    totals = [Counter() for _ in CASES]
    checked = Counter()
    boxes = 0
    peak = 0
    nstars = 0
    for index, ((orig, new, meta, pairdistance), row) in enumerate(
        zip(samples, ledger, strict=True), 1
    ):
        i = meta["row1"]
        check(all(row[k] == v for k, v in meta.items()), "label")
        skies = [[Sky(r) for r in group] for group in (orig, new)]
        p0, count = crosscheck_groups(
            orig, new, skies, row | {"pairdistance": pairdistance}
        )
        nstars += count
        pairs = {}
        passed = {}
        special = False
        for c, code, total in zip(CASES, row["states"], totals, strict=True):
            sig = (c.mask, c.mode, c.numerator, c.denominator)
            if sig not in pairs:
                pairs[sig] = tuple(
                    Source(j, (orig, new), skies[c.mask & 1][j], c, p0) for j in (0, 1)
                )
            stars = pairs[sig]
            if c.label == "x63":
                endpoint = stars
                special = code != "N"
            if c.label == "a_same":
                special = special and code == "N"
            try:
                if code == "N":
                    n = exclusion(stars, c)
                    peak = max(peak, n)
                    boxes += n
                elif code == "W":
                    pt = points.pop((i, c.label))
                    ensure_point(positive(stars, pt, c.V), c, pt)
                else:
                    check(code == "Z", "unknown class")
                    # Reuse the ICRS calculation only at identical inputs,
                    # point and RV cap. Recheck every radius/mass/depth cut.
                    if (sig, c.V) not in passed:
                        passed[(sig, c.V)] = positive(stars, ZERO, c.V)
                    ensure_point(passed[(sig, c.V)], c, ZERO)
            except Exception as exc:
                raise ArithmeticError((i, c.label, code)) from exc
            total[code] += 1
            checked[code] += 1
        check(special == (i in depth), "depth sample")
        if special:
            r = depth.pop(i)
            k = int(r["excluded_through"])
            boxes += exclusion(endpoint, Case("lower", 63, D=k))
            pt = points.pop((i, r["case"]))
            upper = Case("upper", 63, D=k + 1)
            result = positive(endpoint, pt, 50)
            ensure_point(result, upper, pt)
            a, b = endpoint
            lower = (
                DIST
                * length(sub(a.sky.line, b.sky.line))
                / 2
                * (1 / (a.p + 5 * a.sig) + 1 / (b.p + 5 * b.sig))
                * (1 + B(k) ** 2).sqrt()
            )
            _, D, L, rho = result
            check(k < abs(D) < k + 1 and int(r["lower_au"]) < lower, "depth bracket")
            for t, s in ((D, "signed_D"), (rho, "example_au"), (L, "lambda_needed")):
                check(abs(t / exact(r[s]) - 1) < B("1e-8"), "reported example")
            checked["depth_pairs"] += 1
        if index % 1000 == 0:
            print("validated", index, checked, flush=True)
    check(not points and not depth, "unused certificates")
    for counts, record in zip(totals, models, strict=True):
        check(all(counts[k] == int(record[k]) for k in "ZWN"), "counts")
    check(nstars == int(metrics["contract_stars"]), "ellipsoid count")
    print(
        "Independent checks", checked, "boxes", boxes, "peak per exclusion (grid)", peak
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("results", type=Path)
    args = p.parse_args()
    run(args.archive, args.results)
