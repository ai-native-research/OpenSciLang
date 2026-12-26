"""Second check using independent regions, Cartesian velocity vectors and Schur complements.
No import of the primary calculation. Reuses second.py from dainuofei's
wide-orbit-feasibility for input geometry, interval masses and no-data/cap tests.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import csv
import math
import sys
from collections import Counter
from pathlib import Path

from flint import arb as B

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "wide-orbit-feasibility"))
import second as alt
from second import dot, grav, k, normal, pc_mas, plus, require, scaled

sys.path.pop(0)

RANGE = B(-5).union(B(5))


def read(f):
    with f.open(encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream))


def checked_ids(path, rows):
    """Separate cross-match via linear RA,Dec and great-circle formula at 60 mas."""
    src = {r["source_id"]: r for r in read(path / "source.csv")}
    stars = {r["source_id" + i]: (r, i) for r in rows for i in "12"}
    mapping = {}
    for edge in read(path / "cross.csv"):
        old, j = edge["dr3_source_id"], edge["source_id"]
        r, i = stars[old]
        ra, dec = math.radians(float(r["ra" + i])), math.radians(float(r["dec" + i]))
        mas = math.pi / 648000000
        ra += 1.5 * mas * float(r["pmra" + i]) / math.cos(dec)
        dec += 1.5 * mas * float(r["pmdec" + i])
        a, d = math.radians(float(src[j]["ra"])), math.radians(float(src[j]["dec"]))
        h = math.sin((d - dec) / 2) ** 2 + math.cos(dec) * math.cos(d) * math.sin((a - ra) / 2) ** 2
        if h < math.sin(30 * mas) ** 2 and -0.25 <= float(edge["magnitude_difference"]) <= 0.35:
            require(old not in mapping, "ambiguous match")
            mapping[old] = j
    require(len(mapping) == len(set(mapping.values())) == 9524, "coverage")
    return src, mapping


def observation(r, field="radial_velocity"):
    if r is None or not r[field]:
        return None
    return tuple(B(float(r[k])) for k in (field, field + "_error"))


def bands(pair, mult=3, offset=0.5):
    return tuple(
        None if t is None else (t[0] - mult * t[1] - offset, t[0] + mult * t[1] + offset) for t in pair
    )


def make_tests(path, rows):
    src, mapping = checked_ids(path, rows)
    old = {r["source_id"]: observation(r) for r in read(path / "dr3.csv")}
    single = {
        r["source_id"]: observation(r, "radial_velocity_single")
        for r in read(path / "single.csv")
        if r["radial_velocity_single_is_valid"] == "true"
    }
    nss = read(path / "nss.csv")
    gamma = {
        r["source_id"]: observation(r, "center_of_mass_velocity")
        for r in nss
        if r["center_of_mass_velocity"]
    }
    orbits = {r["source_id"]: r for r in nss if r["solution_type"] in ("Orbital", "AstroSpectroSB1")}
    lia = {}
    for r in read(path / "lia.csv"):
        j = r["source_id"]
        t = orbits.get(j)
        if t and all(
            abs(float(t[k]) - float(r[k])) / float(t[k + "_error"]) < 3
            for k in ("period", "eccentricity")
        ):
            lia[j] = observation(r, "center_of_mass_velocity")
    for r in rows:
        ids = [r["source_id" + i] for i in "12"]
        js = [mapping[j] for j in ids]
        p = tuple(observation(src[j]) for j in js)
        s = tuple(single.get(j) for j in js)
        rem = [
            None if src[j]["radial_velocity_origin"] == "rvs_two_body_orbit" and j not in lia else x
            for x, j in zip(p, js)
        ]
        tests = {
            "main": bands(p),
            "left": bands([p[0], None]),
            "right": bands([None, p[1]]),
            "point": bands(p, 0, 0),
            "e1": bands(p, 1, 0),
            "e3": bands(p, 3, 0),
            "e5": bands(p, 5, 0),
            "e5b": bands(p, 5),
            "b1": bands(p, 3, 1),
            "single": bands(s),
            "centre": bands([(b[0], a[1]) if a else None for a, b in zip(p, s)]),
            "error": bands([(a[0], b[1]) if a else None for a, b in zip(p, s)]),
            "all_gamma": bands([gamma.get(j) or lia.get(j) or single.get(j) for j in js]),
            "drop_bad": bands(rem),
        }
        if all(old.get(i) for i in ids):
            tests["dr3"] = bands([old[i] for i in ids])
        for key, rho in [("rho1", 1), ("rho0", 0), ("delta", -1)]:
            if not all(p):
                tests[key] = (None, None)
            else:
                (v, a), (u, b) = p
                t = 3 * ((a - b) ** 2 + 2 * (1 - rho) * a * b).sqrt() + 1
                tests[key] = ((u - v - t, u - v + t),)
        yield r, tests


def both(d):
    if len(d) == 1:
        return d[0]
    return d[1][0] - d[0][1], d[1][1] - d[0][0]


def axes(a, b):
    l, r = a[2], b[2]
    diff = plus(r, l, -1)
    total = plus(r, l)
    x, y, z = l
    u, v, w = r
    return (
        normal(diff),
        normal((y * w - z * v, z * u - x * w, x * v - y * u)),
        normal(total),
        dot(diff, diff).sqrt() / 2,
        dot(total, total).sqrt() / 2,
    )


def loose(r, a, b):
    """Independent interval polynomial range with no monotonicity assumption."""
    _, _, _, s, c = axes(a, b)
    dist = mass = proj = B(0)
    for i, (p, e, line, mu, shift, variance, light) in enumerate((a, b), 1):
        P = p + e * RANGE
        dist += pc_mas * s / P.upper()
        mass += light(P, RANGE)
        err = sum(B(float(r[q + str(i)])) ** 2 for q in ("pmra_error", "pmdec_error")).sqrt()
        proj += s * k * (dot(mu, mu).sqrt() + 5 * err) / P.lower()
    return ((B(22) / 10 * grav * mass / dist).sqrt() + proj) / c


def trial(r, a, b, d):
    """Second interval exclusion for the residual cases with measured velocities.
    z=standardised parallax residual of the sharper star; y=true parallax
    difference scaled by the error of the less precise star.
    """
    if float(a[1]) > float(b[1]):
        a, b = b, a
        d = d[::-1] if len(d) == 2 else ((-d[0][1], -d[0][0]),)
    e, n, h, s, c = axes(a, b)
    single = len(d) == 2 and None in d
    full = len(d) == 2
    if single:
        # Rotate to the tangent at the *unmeasured* star. Its radial
        # direction drops out exactly. The observed RV projects by 2sc.
        e = plus(scaled(e, c), h, s if d[0] is None else -s)
        lo, hi = (2 * c * t for t in (d[0] or d[1]))
    else:
        l, u = both(d)
        if full:
            lo, hi = d[0][0] + d[1][0], d[0][1] + d[1][1]
    p0, ep, _, mu1, dm1, var1, light1 = a
    q0, eq, _, mu2, dm2, var2, light2 = b
    dm = plus(mu2, mu1, -1)
    limit = B(32)
    require(limit * eq > abs(p0 - q0) + 5 * (ep + eq), "coverage")
    fixed = B(22) * grav / 10

    def tested(z, y):
        w = (p0 - q0 + ep * z) / eq - y
        rest = (25 - z.abs_lower() ** 2 - w.abs_lower() ** 2).upper()
        if rest < 0:
            return True
        p = p0 + ep * z
        q = p - eq * y
        if not q.overlaps(q0 + eq * RANGE):
            return True
        q = q.intersection(q0 + eq * RANGE)
        require(p > 0 and q > 0, "parallax")
        # Norm of q*n1 - p*n2 by sum/difference decomposition.
        rmin = (
            pc_mas
            * ((s * (p + q).lower()) ** 2 + (c * eq * y.abs_lower()) ** 2).sqrt()
            / (p.upper() * q.upper())
        )
        # Nominal proper motion contribution to the relative ICRS vector.
        v = plus(plus(scaled(dm, p), mu1, y * eq), dm2, p * w)
        v = scaled(plus(v, dm1, -q * z), k / (p * q))
        X, Y, Z = dot(e, v), dot(n, v), dot(h, v)

        # Choose directions using a rectangular relaxation. Certify using
        # the support of the actual RV intervals.
        def near(x, lb, ub):
            return max(0.0, float(x + lb)) + min(0.0, float(x + ub))

        dx = near(X, s * lo, s * hi) if full else 0.0
        dy = float(Y)
        dz = 0.0 if single else near(Z, c * l, c * u)
        t = (dx, dy, dz)
        if not any(t):
            return False
        for step in range(4):
            i, j, g = map(B, t)
            norm = (i * i + j * j + g * g).sqrt()
            if not norm > 0:
                return False
            vec = plus(plus(scaled(e, i), n, j), h, g)
            val = i * X + j * Y + g * Z
            if single:
                require(g == 0, "free axis")
                val += (i * s * lo).min(i * s * hi)
            elif full:
                for fac, pair in zip((i * s - g * c, i * s + g * c), d):
                    val += (fac * pair[0]).min(fac * pair[1])
            else:
                require(i == 0, "free axis")
                val += (g * c * l).min(g * c * u)
            noise = (var1(vec) / p.lower() ** 2 + var2(vec) / q.lower() ** 2).upper()
            require(noise >= 0, "variance")

            def shell(low, high, levels, val=val, norm=norm, noise=noise):
                f = (-high).union(high)
                mass = light1(p, f) + light2(q, f)
                if (
                    val
                    > norm * (fixed * mass / rmin).sqrt()
                    + k * ((rest - low**2).max(B(0)) * noise).sqrt()
                ):
                    return True
                if levels == 0:
                    return False
                mid = (low + high) / 2
                return shell(low, mid, levels - 1) and shell(mid, high, levels - 1)

            if shell(B(0), rest.sqrt().upper(), 8 if step == 3 else 0):
                return True
            # Update trial direction via covariance times direction, by polarisation.
            if noise == 0:
                return False
            scale = float(k) * (float(rest) / float(noise)) ** 0.5

            def shift(axis, vec=vec, scale=scale):
                def cross(dev):
                    return (dev(plus(vec, axis)) - dev(plus(vec, axis, -1))) / 4

                return scale * float(cross(var1) / p.mid() ** 2 + cross(var2) / q.mid() ** 2)

            t = (
                near(X - shift(e), s * lo, s * hi) if full else 0.0,
                dy - shift(n),
                0.0 if single else near(Z - shift(h), c * l, c * u),
            )
        return False

    todo = [(B(-5), B(5), -limit, limit, 0)]
    count = 0
    while todo:
        a1, a2, b1, b2, depth = todo.pop()
        count += 1
        require(depth < 112 and count < 150000, ("unresolved", r["row1"], count, depth))
        if tested(a1.union(a2), b1.union(b2)):
            continue
        if b2 - b1 > a2 - a1:
            m = (b1 + b2) / 2
            require(b1 < m < b2, "y split")
            todo.extend(((a1, a2, b1, m, depth + 1), (a1, a2, m, b2, depth + 1)))
        else:
            m = (a1 + a2) / 2
            require(a1 < m < a2, "z split")
            todo.extend(((a1, m, b1, b2, depth + 1), (m, a2, b1, b2, depth + 1)))
    return count


def rebuild(r, t, aa):
    """Restore a trial point from the archived binary64 coordinates. Compute space
    vectors directly. Costs use the full correlation matrix in the native basis.
    """
    x, y, b1, c1, b2, c2, f1, f2 = t
    p0, ep = aa[0][:2]
    q0, eq = aa[1][:2]
    err = (ep**2 + eq**2).sqrt()
    delta = y - (p0 - q0) / err
    zs = ((eq * x + ep * delta) / err, (ep * x - eq * delta) / err)
    cost = mass = B(0)
    positions = []
    velocities = []
    for num, (z, b, c, f, star) in enumerate(zip(zs, (b1, b2), (c1, c2), (f1, f2), aa), 1):

        def get(name, num=num):
            return B(float(r[name + str(num)]))

        pa, pd, ad = [get(name + "_corr") for name in ("parallax_pmra", "parallax_pmdec", "pmra_pmdec")]
        det = 1 - pa**2 - pd**2 - ad**2 + 2 * pa * pd * ad
        h = (1 - pa**2).sqrt()
        i = pa * z + h * b
        j = pd * z + ((ad - pa * pd) * b + det.sqrt() * c) / h
        cost += (
            z * z * (1 - ad**2)
            + i * i * (1 - pd**2)
            + j * j * (1 - pa**2)
            + 2 * (z * i * (ad * pd - pa) + z * j * (ad * pa - pd) + i * j * (pa * pd - ad))
        ) / det + f * f
        p = star[0] + star[1] * z
        point = scaled(star[2], pc_mas / p)
        positions.append(point)
        a, d = get("ra") * alt.rad, get("dec") * alt.rad
        u, v = get("pmra") + i * get("pmra_error"), get("pmdec") + j * get("pmdec_error")
        velocities.append(
            scaled(
                (-u * a.sin() - v * a.cos() * d.sin(), u * a.cos() - v * a.sin() * d.sin(), v * d.cos()),
                k / p,
            )
        )
        mag = get("phot_g_mean_mag") + 5 * (p / 100).log() / alt.log
        mag -= B(5) / 2 * (1 + f / get("phot_g_mean_flux_over_error")).log() / alt.log
        require(mag > 6 and mag < B(27) / 2, "mass domain")
        poly = 31290000 - 15406000 * mag + 2751300 * mag**2 - 216610 * mag**3 + 5991 * mag**4
        mass += (poly * alt.log / 10000000).exp()
    require(cost <= 25, "budget")
    dist = plus(positions[1], positions[0], -1)
    v = plus(velocities[1], velocities[0], -1)
    g, h = plus(aa[1][2], aa[0][2], -1), plus(aa[1][2], aa[0][2])
    escape2 = B(22) / 10 * grav * mass / dot(dist, dist).sqrt()
    return (v, g, h, escape2, -dot(v, g) / dot(g, g), -2 * dot(v, h) / dot(h, h))


def proves_possible(st, d):
    """Construct a witness by fixing the difference first. This is a sufficient test."""
    v, g, h, target, u, w = st
    if None not in d:
        l, r = both(d)
        w = w.max(l).min(r)
    if len(d) == 2:
        for side, limits in zip((1, -1), d):
            if limits is not None:
                u = u.max(limits[0] + side * w / 2).min(limits[1] + side * w / 2)
    resid = plus(plus(v, g, u), h, w / 2)
    return dot(resid, resid) < target


def reader(r, a, b, witness, era, j):
    feasible = {}

    def state_for(name, zero=False):
        if zero:
            t = (0.0,) * 8
        else:
            w = witness.pop((era, j, name))
            t = tuple(float.fromhex(w[x]) for x in ("x", "y", "b1", "c1", "b2", "c2", "f1", "f2"))
        if t not in feasible:
            feasible[t] = rebuild(r, tuple(map(B, t)), (a, b))
        return feasible[t]

    return state_for


def verify(data, out):
    files = (("EDR3", "decisions"), ("AGIS", "agis_rv"))
    agis = {r["source_id"]: r for r in read(data / "agis.csv")}
    rows = alt.read("sample")
    _, mapping = checked_ids(data, rows)
    witness = {(w["era"], w["row1"], w["model"]): w for w in read(out / "witnesses.csv")}
    totals = Counter()
    for era, name in files:
        decisions = {z["row1"]: z for z in read(out / (name + ".csv"))}
        require(len(decisions) == len(rows) == 4762, "pair count")
        for orig, tests in make_tests(data, rows):
            r = dict(orig)
            j = r["row1"]
            labels = decisions[j]
            if era == "AGIS":
                for index in "12":
                    a = agis[mapping[r["source_id" + index]]]
                    for key in a:
                        if key != "source_id" and key + index in r:
                            r[key + index] = a[key]
                tests = {k: tests[k] for k in ("main", "left", "right", "delta", "single", "point")}
            a, b = [alt.star(r, num) for num in (1, 2)]
            state_for = reader(r, a, b, witness, era, j)
            for model in ("free", "cap50"):
                if labels[model] == "0":
                    st = state_for(model, (era, j, model) not in witness)
                    v, g, h, target, u, w = st
                    if model == "cap50":
                        u = u.max(B(-50)).min(B(50))
                    resid = plus(plus(v, g, u), h, w / 2)
                    require(dot(resid, resid) < target, (j, model, "baseline positive"))
                    totals["baseline_positive"] += 1
            if labels["free"] == "1":
                alt.verify(r, 5, 11, None, None)
                totals["free_proofs"] += 1
            if labels["cap50"] == "1":
                alt.verify(r, 5, 11, 50, None)
                totals["cap50_proofs"] += 1
            if labels["n4"] == "0" and labels["cap1000_rv"] == "1":
                alt.verify(r, 5, 11, 1000, None)
                totals["cap1000_proofs"] += 1
            dmax = loose(r, a, b)
            done = set()
            for model, d in tests.items():
                label = labels[model]
                totals[label] += 1
                if label in ("Z", "W"):
                    st = state_for(model, label == "Z")
                    require(proves_possible(st, d), (era, j, model, "positive"))
                elif label == "D":
                    l, u = both(d)
                    require(l > dmax or u < -dmax, (era, j, model, "RV exclusion"))
                elif label == "M":
                    lim = min(max(abs(t).upper() for t in v) + dmax / 2 for v in d if v)
                    cap = next(v for v in (50, 100, 500, 1000) if lim <= v)
                    if cap not in done:
                        alt.verify(r, 5, 11, cap, None)
                        done.add(cap)
                        totals["mean_proofs"] += 1
                elif label == "F":
                    require(labels["free"] == "1", (era, j, model, "free exclusion"))
                elif label == "S":
                    count = trial(r, a, b, d)
                    totals["boxes"] += count
                    totals["most_boxes"] = max(totals["most_boxes"], count)
                else:
                    raise ValueError((era, j, model, label))
        print(era, "checked", dict(totals), flush=True)
    require(not witness, "unused witness")
    counts = {r["item"]: int(r["value"]) for r in read(out / "checks.csv") if r["item"] in "ZWFMSD"}
    for key in "ZWFMSD":
        require(counts[key] == totals[key], ("total", key))
    return totals


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    verify(args.data, args.out)
