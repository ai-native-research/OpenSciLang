"""Stand-alone replay. No imports from the measurement or matching scripts.
Use spherical bearings, DR3-to-DR4 propagation and direct sky-region resampling.
Python 3.12, NumPy, SciPy. CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

HERE = Path(__file__).resolve().parent
F = HERE.parent / "wide-high-acc"
J = HERE.parent / "wide-orbit-feasibility"
CUT = {"1.2": 1.2, "sqrt2": 2**0.5}


def need(t, n):
    if not t:
        raise ArithmeticError(n)


def table(path, name):
    with (path / (name + ".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def by(path, name, k="source_id"):
    rows = table(path, name)
    index = {r[k]: r for r in rows}
    need(len(rows) == len(index), "duplicate rows")
    return index


def ids(path):
    old = by(path, "old")
    src = by(path, "source")
    star = by(path, "astro")
    master = {z["source_id" + i] for z in table(F, "pairs") for i in "12"}

    def line(r, years):
        a, d = map(math.radians, (float(r["ra"]), float(r["dec"])))
        if years:
            u, v = (years * math.radians(float(r[k]) / 3600000.0) for k in ("pmra", "pmdec"))
            d, a = d + v, a + u / math.cos(d)
        return np.array([math.cos(a) * math.cos(d), math.sin(a) * math.cos(d), math.sin(d)])

    # Check both directions including sources outside P. Use DR3's proper motion alone.
    members = defaultdict(list)
    inverse = defaultdict(list)
    flags = defaultdict(list)
    raw = Counter()
    for row in table(path, "reverse"):
        i, j = row["dr3_source_id"], row["source_id"]
        if row["probable_match"] == "true":
            flags[i].append(j)
            raw[j] += 1
        a, b = old[i], src[j]
        if not a["pmra"] or not a["phot_g_mean_mag"] or not b["phot_g_mean_mag"]:
            need(i not in master, "missing inputs")
            continue
        dG = float(b["phot_g_mean_mag"]) - float(a["phot_g_mean_mag"])
        if not -0.25 <= dG <= 0.35:
            continue
        chord = np.linalg.norm(line(a, 1.5) - line(b, 0))
        if chord < 2 * math.sin(math.radians(0.01 / 3600) / 2):
            members[i].append(j)
            inverse[j].append(i)
    need(len(master) == 9524, "bad P")
    need(all(len(members[k]) == 1 and len(inverse[members[k][0]]) == 1 for k in master), "unique")
    ids = {k: members[k][0] for k in master}
    literal = {k: r[0] for k, r in flags.items() if k in master and len(r) == 1 and raw[r[0]] == 1}
    need(set(literal.items()) <= set(ids.items()), "different official map")
    # Restore proper motions by type and sky position. All affected rows must be accounted for.
    using = {}
    for name, kind in (("acc", "nss_acceleration_astro"), ("orbit", "nss_two_body_orbit")):
        for r in table(path, name):
            j = r["source_id"]
            if src[j]["pmra"] or src[j]["astrometry_origin"] != kind:
                continue
            if r["solution_type"] in ("JerkColour", "AstroSpectroSB2", "OrbitalPoorlyConstrained"):
                need(j not in using, "duplicate solution")
                using[j] = r
    restored = {k: using.get(k, r) for k, r in src.items()}
    need(all(restored[k]["pmra"] for k in ids.values()), "missing motion")
    return ids, literal, src, star, restored


def velocity(a, b):
    # Position angles via the spherical sine and cosine rules, using a
    # cancellation-resistant formula for the north components.
    a1, a2 = math.radians(float(a["ra"])), math.radians(float(b["ra"]))
    d1, d2 = math.radians(float(a["dec"])), math.radians(float(b["dec"]))
    t = a2 - a1
    s = 2 * math.sin(t / 2) ** 2
    y = math.sin(d2 - d1)
    x1 = math.sin(t) * math.cos(d2)
    x2 = math.sin(t) * math.cos(d1)
    y1 = y + math.sin(d1) * math.cos(d2) * s
    y2 = y - math.sin(d2) * math.cos(d1) * s

    def rotate(r, x, y):
        return complex(float(r["pmra"]), float(r["pmdec"])) * complex(x, -y) / math.hypot(x, y)

    angle = math.degrees(math.asin(math.hypot(x1, y1))) * 3600.0
    return abs(rotate(b, x2, y2) - rotate(a, x1, y1)), angle


def read_pairs(path, out):
    links, official, src, agis, restored = ids(path)
    parent = by(F, "pairs", "row1")
    energy = by(J, "results", "row1")
    raw = by(J, "sample", "row1")
    rows = by(out, "pairs", "row1")
    check = by(out, "local", "row1")
    need(set(rows) == set(parent) == set(check) == set(energy) == set(raw), "row lists")
    rawtags = {
        k: {z["source_id"] for z in table(path, k)} for k in ("acc", "orbit", "multiple", "multi")
    }
    direct = {
        frozenset((z["source_id"], z["source_id_secondary"]))
        for n in ("resolved", "res2")
        for z in table(path, n)
    }
    counts = Counter()
    deviations = defaultdict(float)
    for i, z in rows.items():
        p = parent[i]
        old = [p["source_id" + s] for s in "12"]
        new = [links[k] for k in old]
        ref = check[i]
        need(new == [ref["dr4_id" + s] for s in "12"], "source mismatch")
        stage = (
            "propagated"
            if any(k not in official for k in old)
            else ("filled" if not all(src[k]["pmra"] for k in new) else "direct")
        )
        need(stage == z["stage"], "availability")
        for k, group in rawtags.items():
            need(int(ref[k]) == bool(group.intersection(new)), k)
        need(int(ref["resolved"]) == (frozenset(new) in direct), i)
        need(int(z["excluded35"]) == (energy[i]["main"] == "N"), "excluded")
        counts[stage] += 1
        rec = raw[i]
        v = [{k: rec[k + h] for k in ("ra", "dec", "pmra", "pmdec")} for h in "12"]
        sector = int(float(v[0]["ra"]) // 30) + 12 * int(
            (math.sin(math.radians(float(v[0]["dec"]))) + 1) * 3
        )
        need(sector == int(z["sector"]), "sector")
        u0, _ = velocity(*v)
        u1, theta = velocity(*(restored[k] for k in new))
        u2, _ = velocity(*(agis[k] for k in new))
        scale = 4.740470463533349 * float(p["d_pc"]) / 1000 / float(p["vc_kms"])
        weights = [1 / float(restored[k]["parallax_error"]) ** 2 for k in new]
        par = sum(
            w * float(restored[k]["parallax"]) for k, w in zip(new, weights, strict=True)
        ) / sum(weights)
        sep = 1000 / par * theta
        revised = scale * u1 * 1000 / (par * float(p["d_pc"])) * math.sqrt(sep / float(p["s_au"]))
        results = (scale * u0, scale * u1, scale * u2, revised)
        for val, key in zip(
            results, ("u_old", "u_new", "u_agis", "u_revised_distance"), strict=True
        ):
            d = abs(val - float(z[key]))
            need(d < 1e-8, (i, key, d))
            deviations[key] = max(deviations[key], d)
            need(all((val > t) == (float(z[key]) > t) for t in CUT.values()), "decision")
        need(
            sum(sep >= r for r in (250, 500, 1000, 1500))
            == ("below", "250-500", "500-1000", "1000-1500", "above").index(z["bin_new"]),
            "migration",
        )
    print("Agree on stage and IDs:", counts)
    print("Maximum speed statistic differences:", dict(deviations))
    return list(rows.values())


def med(x):
    return float(np.median(x))


def intervals(rows, out):
    changes = {(z["model"], z["bin_au"], z["cut"]): z for z in table(out, "transitions")}
    sky = {(z["model"], z["bin_au"], z["metric"]): z for z in table(out, "blocks")}
    exact = 0
    draws = np.random.Generator(np.random.PCG64(20261226)).integers(72, size=(5000, 72))
    for model in ("primary", "repair"):
        for group in ("all", "250-500", "500-1000", "1000-1500"):
            rr = [
                z
                for z in rows
                if (model != "primary" or z["stage"] == "direct")
                and (group == "all" or z["bin_au"] == group)
            ]
            reg = np.array([int(z["sector"]) for z in rr])
            a = np.array([[float(z["u_old"]), float(z["u_new"])] for z in rr])
            for key, t in CUT.items():
                h = changes[model, group, key]
                c = Counter(tuple(r) for r in (a > t))
                down, up = c[True, False], c[False, True]
                for label, val in (
                    ("down", down),
                    ("up", up),
                    ("high_both", c[True, True]),
                    ("low_both", c[False, False]),
                ):
                    need(val == int(h[label]), (group, key, label))
                p = binomtest(up, up + down).pvalue
                need(
                    abs(p - float(h["p"])) < 1e-12
                    and abs(min(1.0, 8 * p) - float(h["p8"])) < 1e-12,
                    "binomial",
                )
                exact += 1
            # Directly concatenate arrays, instead of integer weighted order statistics.
            groups = [np.flatnonzero(reg == i) for i in range(72)]
            samples = defaultdict(list)
            for pick in draws:
                z = np.concatenate([groups[k] for k in pick])
                u, v = a[z, 0], a[z, 1]
                m, n = med(u), med(v)
                samples["old_median"].append(m)
                samples["new_median"].append(n)
                samples["median_change"].append(med(v - u))
                samples["medians_subtracted"].append(n - m)
                for label, t in CUT.items():
                    before = np.count_nonzero(u > t)
                    after = np.count_nonzero(v > t)
                    both = np.count_nonzero((u > t) & (v > t))
                    samples["net_pp_" + label].append(100 * (after - before) / len(z))
                    samples["old_pct_" + label].append(100 * before / len(z))
                    samples["new_pct_" + label].append(100 * after / len(z))
                    if before:
                        samples["retention_" + label].append(both / before)
            for metric, data in samples.items():
                z = sky[model, group, metric]
                low, high = np.percentile(data, [2.5, 97.5])
                need(
                    len(data) == int(z["n_draws"])
                    and max(abs(low - float(z["low"])), abs(high - float(z["high"]))) < 3e-9,
                    (metric, low, high),
                )
    print("Verified", exact, "transition and binomial comparisons and", len(sky), "block intervals")


def cutoffs(rows, out):
    # Worst-case bounds for any perturbation in the saved u columns of at most 1e-8.
    for d in table(out, "cutoffs"):
        sub = [z for z in rows if d["sample"] != "primary" or z["stage"] == "direct"]
        x = np.array([float(z["u_old"]) for z in sub])
        y = np.array([float(z["u_agis" if d["sample"] == "agis" else "u_new"]) for z in sub])
        lo, hi = float(d["low"]), float(d["high"])

        def range_for(eps, x=x, y=y, lo=lo, hi=hi):
            a = x - eps
            b = y + eps
            vals = [
                np.count_nonzero(b > u) - np.count_nonzero(a > u)
                for u in (lo, hi, *a, *b)
                if lo <= u <= hi
            ]
            return min(vals), max(vals)

        gap = range_for(0.0)
        need(gap == (int(d["min_net"]), int(d["max_net"])), "net range")
        need(range_for(1e-8) == gap and range_for(-1e-8) == gap and gap[1] < 0, "perturbation")
    print("All net count ranges pass the +/-1e-8 check")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", type=Path)
    cli.add_argument("out", type=Path)
    params = cli.parse_args()
    for item in table(HERE, "inputs"):
        data = (params.path / (item["label"] + ".csv")).read_bytes()
        need(hashlib.sha256(data).hexdigest() == item["sha256"], "raw input")
    observed = read_pairs(params.path, params.out)
    cutoffs(observed, params.out)
    intervals(observed, params.out)
