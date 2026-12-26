"""Gaia EDR3 vs DR4 AGIS. Certify a negative-energy state or exclude the full set.
This program needs local inputs. It does not perform network operations.
See README.md for provenance and terms. Original work and adaptations of
wide-orbit-feasibility by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import hashlib
import math
import struct
import sys
from collections import Counter
from dataclasses import asdict
from pathlib import Path

from cases import (
    CASES,
    DEPTH,
    END,
    HERE,
    NAMES,
    POINT,
    PREVIOUS,
    RANGES,
    ROOT,
    Case,
    label,
    read,
    save,
)

OLD = HERE.parent / "wide-orbit-feasibility"
PAIR = HERE.parent / "wide-dr4-paired"
sys.path[:0] = [str(OLD), str(PAIR)]
import match
import orbit as m
import search
from orbit import A, cross, dot, need, norm, sq, sub, unit

# All columns in a group are changed simultaneously for both stars.
# Position errors do not enter the model.
FIELDS = (
    ("ra", "dec"),
    ("parallax",),
    ("pmra", "pmdec"),
    ("parallax_error",),
    ("pmra_error", "pmdec_error"),
    ("parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr"),
)
FLAGS = tuple(1 << j for j in range(6))


def real(v):
    x = float(v)
    n, d = x.as_integer_ratio()
    a = A(x)
    need(a * d == n and math.isfinite(x), "input conversion")
    return a


def f32(x):
    return struct.unpack("!f", struct.pack("!f", float(x)))[0]


def columns(row, new, case):
    out = row | {
        k + i: new[int(i) - 1][k]
        for i in "12"
        for f, keys in zip(FLAGS, FIELDS, strict=True)
        if case.mask & f
        for k in keys
    }
    if case.mode == "diagonal":
        for k in FIELDS[5]:
            for i in "12":
                out[k + i] = 0
    elif case.mode == "float32":
        for k in FIELDS[3] + FIELDS[4] + FIELDS[5]:
            for i in "12":
                out[k + i] = f32(out[k + i])
    elif case.mode == "mean":
        # Retain the selected contrast, shift both by the mean difference.
        delta = (
            sum(
                real(s["parallax"]) - real(row["parallax" + i])
                for s, i in zip(new, "12", strict=True)
            )
            / 2
        )
        if case.mask & 2:
            delta = -delta
        for i in "12":
            out["parallax" + i] = real(out["parallax" + i]) + delta
    return out


class Source(m.Star):
    """Marginal Cholesky map. Validate only the requested radius.
    A radius-eight corner of a radius-five hybrid is outside the calibration
    domain. No clipping or extrapolation is allowed within the search.
    """

    def __init__(self, row, i, bound, width, fixed):
        def get(name):
            v = row[name + str(i)]
            return v if isinstance(v, A) else real(v)

        self.ra, self.dec = get("ra"), get("dec")
        self.sight, self.east, self.north = m.basis(self)
        self.p, self.e = get("parallax"), width * get("parallax_error")
        self.g, self.fg = get("phot_g_mean_mag"), get("phot_g_mean_flux_over_error")
        ea, eb = self.ea, self.eb = (
            width * get("pmra_error"),
            width * get("pmdec_error"),
        )
        u, v, w = map(get, FIELDS[5])
        det = 1 - u * u - v * v - w * w + 2 * u * v * w
        need(min(ea, eb, self.e, 1 - u * u, det) > 0, "covariance")
        need(self.p > bound * self.e and self.fg > bound, "nonpositive scale")
        h = (1 - u * u).sqrt()
        self.local = (
            (get("pmra"), get("pmdec")),
            (ea * u, eb * v),
            (ea * h, eb * (w - u * v) / h),
            (A(0), eb * det.sqrt() / h),
        )
        self.fixed = None if fixed is None else m.magnitude(self.g, self.fg, fixed, 0)
        self.bright = self.mag(self.p - bound * self.e, bound)
        self.faint = self.mag(self.p + bound * self.e, -bound)
        need(6 < self.bright and self.faint < A(27) / 2, "mass domain")
        self.lip = m.light(self.bright) * m.SLOPE / self.fg if fixed is None else A(0)

    def mag(self, p, f):
        return super().mag(p, f) if self.fixed is None else self.fixed


class Joint(m.Pair):
    """Adapted from wide-orbit-feasibility/orbit.py, with immutable old bins.
    The original Pair constructor checks the old projected speed and old bin.
    It is run separately on EDR3, never on a cross-release combination.
    """

    def __init__(self, row, bound, width, fixed=None):
        self.bound = bound
        self.i = int(row["row1"])
        self.bin = m.BINS.index(row["bin_au"])
        l, r = self.l, self.r = (
            Source(row, 1, bound, width, fixed),
            Source(row, 2, bound, width, fixed),
        )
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


def covariance(d, i):
    p, e, n, r, s, t = (real(d[k + i]) for k in FIELDS[3] + FIELDS[4] + FIELDS[5])
    return p * p, e * e, n * n, p * e * r, p * n * s, e * n * t


def contraction(old, new, i):
    """Check inclusion of the centred three-coordinate ellipsoids exactly."""
    a, b, c, x, y, z = sub(covariance(old, i), covariance(new, i))
    minors = (
        a,
        a * b - x * x,
        a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x,
    )
    need(all(n > 0 or n < 0 for n in minors), "ambiguous inclusion")
    return all(n > 0 for n in minors)


def csv_index(path):
    return match.unique(read(path), "row1")


def load_inputs(directory):
    for path, expected in (
        (
            HERE / "plan.md",
            "81dc4549a2a2c85048d515fd56e5ee1001a576e0f6c0b0ce540f1e52fcfb2155",
        ),
        (
            match.HERE / "inputs.csv",
            "f55457df84fb3fcdf65e8a7ae2fba295017904de14f125b012a5117df05d34e7",
        ),
        (
            match.HERE / "pairs.csv",
            "146980c73967c147ff176cc3d43b535af6e3307e26a2199bf8195c62ac0a9d5f",
        ),
        (
            OLD / "results.csv",
            "81b71fa5c21beda974bf62b0bbe7c0b5dd1ce129786e15a1907de99c1140691e",
        ),
    ):
        need(match.digest(path) == expected, path.name)
    pairs = list(m.data())
    archive = match.files(directory)
    obs = [r for r, _ in pairs]
    info, _, links, source, _, agis = match.match(archive, obs)
    seen = {
        r["source_id"] for name in ("acc", "orbit", "multiple") for r in archive[name]
    }
    previous = csv_index(OLD / "results.csv")
    paired = csv_index(match.HERE / "pairs.csv")
    need(len(pairs) == len(previous) == len(paired) == 4762, "row count")
    digest = hashlib.sha256()
    checks = {
        s: info[s]
        for s in (
            "old_sources",
            "forward_edges",
            "new_sources",
            "reverse_edges",
            "extra_old",
            "n_fixed_sources",
            "new_matches",
            "lost_official",
        )
    }
    check = Counter()
    groups = []
    for row, ref in pairs:
        j = row["row1"]
        ids = [row["source_id" + i] for i in "12"]
        keys = [links["repair"][i] for i in ids]
        data = [agis[k] for k in keys]
        for old_id, k in zip(ids, keys, strict=True):
            digest.update(f"{old_id},{k}\n".encode("ascii"))
            r = agis[k]
            need(
                r["astro_pipeline"] == "3"
                and r["astrometric_params"] == "95"
                and r["unreliable_astrometry"] == "false"
                and r["in_gaia_source"] == "true",
                "selection drift",
            )
            check["complete_95"] += 1
            check["different_id"] += old_id != k
            need(
                all(math.isfinite(float(r[c])) for fields in FIELDS for c in fields),
                "incomplete",
            )
            if source[k]["astrometry_origin"] == match.SINGLE:
                need(
                    all(r[c] == source[k][c] for fields in FIELDS for c in fields),
                    "different basic solution",
                )
        ok = all(i in links["official"] for i in ids)
        available = ok and all(match.motion(source[k]) for k in keys)
        stage = "direct" if available else ("filled" if ok else "propagated")
        nss = any(source[k]["astrometry_origin"] != match.SINGLE for k in keys)
        hit = any(k in seen for k in keys)
        quality = all(
            0 < float(t["ruwe"]) < 1.2
            and 0 <= float(t["ipd_frac_multi_peak"]) <= 2
            and float(t["parallax"]) > 50 * float(t["parallax_error"])
            for t in data
        )
        need((not nss or hit) and paired[j]["stage"] == stage, "group")
        need(row["bin_au"] == paired[j]["bin_au"] == previous[j]["bin_au"], "old bin")
        new = columns(row, data, Case("basic", 63))
        changed = []
        for i in "12":
            contract = contraction(row, new, i)
            changed.append(contract)
            check["contract_stars"] += contract
            for k in FIELDS[3] + FIELDS[4]:
                check["smaller_" + k] += real(new[k + i]) < real(row[k + i])
        check["contract_pairs"] += all(changed)
        meta = {
            "row1": j,
            "bin_au": row["bin_au"],
            "stage": stage,
            "used_nss": int(nss),
            "trajectory": int(hit),
            "strict_agis": int(quality),
            "changed_id": int(keys != ids),
            "contract": int(all(changed)),
        }
        groups.append((row, ref, data, meta, previous[j], paired[j]))
    checks["link_digest"] = digest.hexdigest()
    return groups, checks | dict(check)


def witness(rowid, name, point):
    encoded = [float(x).hex() for x in point]
    need(
        all(A(float.fromhex(x)) == y for x, y in zip(encoded, point, strict=True)),
        "lossy witness",
    )
    return {"row1": rowid, "case": name, **dict(zip(POINT, encoded, strict=True))}


def decide(pair, case, stats, points):
    need(case.R <= pair.bound, "calibration bound")
    job = search.Decision(pair, case.R, case.mass10, case.V, case.D, stop=300000)
    w = job.run()
    if w is None:
        status = "N"
    else:
        c, d, L = pair.witness(w, case.V)
        need(c < case.R**2 and L < A(case.mass10) / 10, "open inequalities")
        if case.D == 0:
            need(w[1] == 0, "not equal")
        elif case.D is not None:
            need(abs(d) < case.D, "depth")
        status = "Z" if w == search.ZERO else "W"
        if status == "W":
            points.append(witness(pair.i, case.label, w))
    stats[status] += 1
    return status, w


def far(pair, points):
    k = DEPTH[pair.i]
    for d in (k, k + 1):
        case = Case("limit" + str(d), 63, D=d)
        status, w = decide(pair, case, Counter(), points)
        need(status == ("N" if d == k else "W"), "depth bracket")
    _, D, L = pair.witness(w, 50)
    need(k < abs(D) < k + 1, "depth witness")
    p, q, _, _ = pair.parameters(*w[:2])
    r = m.D0 * pair.sh * (1 / p + 1 / q) * norm(A(1), D)
    floor = (
        m.D0
        * pair.sh
        * sum(1 / (s.p + 5 * s.e) for s in (pair.l, pair.r))
        * norm(A(1), A(k))
    )
    n = math.floor(float(floor))
    need(n < floor < n + 1, "rounding of separation")
    return {
        "row1": pair.i,
        "excluded_through": k,
        "lower_au": n,
        "signed_D": format(float(D), ".10g"),
        "example_au": format(float(r), ".10g"),
        "lambda_needed": format(float(L), ".10g"),
        "case": case.label,
    }


def check_membership(row, ref, other, old, basic):
    # Audit the published projected statistic. The old distance and mass here
    # are for this comparison alone and do not enter the energy calculation.
    r = real(row["pairdistance"]) * 3600000 / old.p0
    M = sum(m.light(t.mag(old.p0, 0)) for t in (old.l, old.r))
    scale = (r / (m.V0 * M)).sqrt() / old.p0
    tags = {}
    for key, x in (("e", old), ("a", basic)):
        u = norm(x.gdif[0] / x.ch, x.gdif[1]) * scale
        need(
            abs(u - real(other["u_old" if key == "e" else "u_agis"])) < A("1e-8"),
            "projection",
        )
        need(abs(sq(u) - 2) > A("1e-8"), "fast cut")
        tags[key + "_fast"] = int(sq(u) > 2)
        for t in (3, 5, 8):
            need(abs(x.d0) > t or abs(x.d0) < t, "gap cut")
            tags[key + "_gap" + str(t)] = int(abs(x.d0) > t)
    need(tags["e_fast"] == int(ref["above_sqrt2"]), "old projected group")
    return tags


def check_order(states, meta):
    n = {k for k, v in states.items() if v == "N"}
    for v in ("e", "a"):
        for ordered in [
            ("lo", "main", "f1002", "f1005", "f130", "hi", "double", "f150", "f160"),
            ("r3", "r5", "r8"),
            ("r3plus", "main", "r8plus"),
            ("r3", "r3plus"),
            ("r5", "main"),
            ("r8", "r8plus"),
            ("same3", "same", "same8"),
            ("same", "depth10", "depth100", "main"),
            ("rv0", "main", "rv100", "rv500", "rv1000", "free"),
            ("free3", "free", "free8"),
            ("same3", "r3plus", "free3"),
            ("same8", "r8plus", "free8"),
        ]:
            flags = [int(label(v, x) in n) for x in ordered]
            need(flags == sorted(flags, reverse=True), ("order", v, meta["row1"]))
    if meta["contract"]:
        for mask in range(8):
            need(f"x{mask:02}" not in n or f"x{mask + 56:02}" in n, "covariance order")


def run(directory, out, bits):
    m.constants(bits)
    groups, checks = load_inputs(directory)
    need(len(CASES) == len(set(NAMES)), "case labels")
    out.mkdir(parents=True, exist_ok=False)
    stats = {k: Counter() for k in NAMES}
    results, points, depths = [], [], []
    bright, faint = A(20), A(0)
    largest = A(0)
    for ix, (row, ref, data, meta, previous, paired) in enumerate(groups, 1):
        old = m.Pair(row, ref)
        states = {}
        cache = {}
        gaps = []
        for i, case in enumerate(CASES):
            key = (case.mask, case.mode, case.numerator, case.denominator)
            if key not in cache:
                source = columns(row, data, case)
                width = (A(case.numerator) / case.denominator).sqrt()
                fixed = old.p0 if case.mode == "fixed" else None
                bound = 8 if key in ((0, "normal", 1, 1), (63, "normal", 1, 1)) else 5
                a = Joint(source, bound, width, fixed)
                cache[key] = a
                for s in (a.l, a.r):
                    bright = bright.min(s.bright)
                    faint = faint.max(s.faint)
            a = cache[key]
            if i in (0, 2, 8, 10):
                need(abs(a.d0) > 5 or abs(a.d0) < 5, "gap boundary")
                gaps.append(str(int(abs(a.d0) > 5)))
            if case.label == END:
                basic = a
            code, pt = decide(a, case, stats[case.label], points)
            states[case.label] = code
            if case.label == "a_same" and pt is not None:
                p, q, _, _ = a.parameters(*pt[:2])
                largest = largest.max(m.D0 * a.sh * (1 / p + 1 / q))
        meta.update(check_membership(row, ref, paired, old, basic))
        meta["gap5_grid"] = "".join(gaps)
        for name in PREVIOUS:
            need(
                states[label("e", name)] == previous[name],
                ("EDR3 mismatch", old.i, name),
            )
        need(int(states[ROOT] == "N") == int(paired["excluded35"]), "prior exclusion")
        check_order(states, meta)
        if states[END] != "N" and states["a_same"] == "N":
            depths.append(far(basic, points))
        results.append(meta | {"states": "".join(states[k] for k in NAMES)})
        if ix % 1000 == 0:
            print("pairs", ix, flush=True)
    need(
        Counter(x["bin_au"] for x in results)
        == dict(zip(RANGES, (1297, 2308, 1157), strict=True)),
        "bins",
    )
    need({r["row1"] for r in depths} == set(DEPTH), "depth cases")
    need(bright > 6 and faint < 12 and largest < 1600, "domain")
    checks.update(
        pairs=len(results),
        cases=len(CASES),
        old_replayed=len(PREVIOUS) * len(results),
        bright_min=format(float(bright), ".10g"),
        faint_max=format(float(faint), ".10g"),
        same_max_au=format(float(largest), ".10g"),
    )
    rows = []
    for spec in CASES:
        c = stats[spec.label]
        need(sum(c.values()) == len(results), "denominator")
        rows.append(asdict(spec) | {k: c[k] for k in "ZWN"})
    save(out, "models", rows)
    save(out, "results", results)
    save(out, "witnesses", points)
    save(out, "depth", depths)
    save(out, "checks", ({"metric": k, "value": v} for k, v in checks.items()))
    print("Main (EDR3, AGIS)", stats[ROOT], stats[END])
    print("Total (excluding depth brackets)", sum(stats.values(), Counter()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--bits", type=int, default=192)
    a = p.parse_args()
    run(a.archive, a.out, a.bits)
