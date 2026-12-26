"""Narrow public TAP queries. Local caches only. Read README.md and ESA terms.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6). No public output from this module
except checksums/counts. Reuses the anonymous UWS client of wide-dr4-paired.
"""

import argparse
import csv
import hashlib
import io
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
OLD = BASE / "wide-orbit-feasibility"
PAIR = BASE / "wide-dr4-paired"
sys.path.insert(0, str(PAIR))
from retrieve import fetch

sys.path.pop(0)

FIELDS = {
    "cross": ("dr3_neighbourhood", "dr3_source_id source_id magnitude_difference probable_match"),
    "source": (
        "gaia_source",
        "source_id ra dec radial_velocity radial_velocity_error radial_velocity_origin astrometry_origin",
    ),
    "single": (
        "all_source_rvs",
        """source_id radial_velocity_single_is_valid radial_velocity_single
        radial_velocity_single_error rv_single_method_used rv_nb_transits rv_nb_deblended_transits
        rv_nb_stat_transits_robust rv_chisq_pvalue rv_renormalised_gof
        has_systemic_rv radial_velocity_sys radial_velocity_sys_error""",
    ),
    "agis": (
        "all_source_astrometry",
        """source_id ra dec ra_error dec_error parallax
        parallax_error pmra pmdec pmra_error pmdec_error parallax_pmra_corr parallax_pmdec_corr
        pmra_pmdec_corr astro_pipeline""",
    ),
    "dr3": ("gaia_source", "source_id radial_velocity radial_velocity_error rv_method_used"),
    "quality": ("all_source_rvs", "source_id external_apparent_grvs rv_single_outlier_probability"),
    "nss": (
        "nss_two_body_orbit",
        """source_id solution_type center_of_mass_velocity
        center_of_mass_velocity_error semi_amplitude_primary period period_error eccentricity eccentricity_error""",
    ),
    "multiple": ("nss_multiple_orbits", "source_id solution_type"),
    "lia": (
        "rvs_two_body_orbit",
        "source_id center_of_mass_velocity center_of_mass_velocity_error period eccentricity",
    ),
}


def check(test, info):
    if not test:
        raise ValueError(info)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def unique(rows, key="source_id"):
    d = {r[key]: r for r in rows}
    check(len(d) == len(rows), ("duplicate", key))
    return d


def sample():
    path = OLD / "sample.csv"
    check(
        digest(path) == "316f6d4d4978fc0531463f825812f9148705aee467af8d0f21a7e0ead434ead5", "EDR3 file"
    )
    pairs = read(path)
    stars = {r["source_id" + i]: (r, i) for r in pairs for i in "12"}
    check(len(pairs) == 4762 and len(stars) == 9524, "sample size")
    return pairs, stars


def match(edges, source, stars):
    """Propagate DR3 positions using EDR3 proper motions; compare both radii."""
    check({r["source_id"] for r in edges} == set(source), "new coverage")
    check({r["dr3_source_id"] for r in edges} == set(stars), "old coverage")
    mas = 648000000 / math.pi
    mapped = {}
    off = set()
    yes, no = [], []
    for e in edges:
        k, j = e["dr3_source_id"], e["source_id"]
        r, i = stars[k]
        a, d = (math.radians(float(r[v + i])) for v in ("ra", "dec"))
        # Unit sphere with a tangent displacement at J2016.0.
        sa, ca, sd, cd = math.sin(a), math.cos(a), math.sin(d), math.cos(d)
        u, v = (1.5 * float(r[c + i]) / mas for c in ("pmra", "pmdec"))
        w = (ca * (cd - v * sd) - u * sa, sa * (cd - v * sd) + u * ca, sd + v * cd)
        norm = math.hypot(*w)
        a, d = (math.radians(float(source[j][v])) for v in ("ra", "dec"))
        q = (math.cos(a) * math.cos(d), math.sin(a) * math.cos(d), math.sin(d))
        dist = 2 * mas * math.asin(math.dist(q, [t / norm for t in w]) / 2)
        if e["probable_match"] == "true":
            off.add((k, j))
        if dist < 10 and -0.25 <= float(e["magnitude_difference"]) <= 0.35:
            check(k not in mapped, "ambiguous")
            mapped[k] = j
            yes.append(dist)
        else:
            no.append(dist)
    check(len(mapped) == len(set(mapped.values())) == 9524, "bijection")
    check(
        max(yes) < 9 and min(no) > 390 and len(off) == 9377 and off <= set(mapped.items()), "membership"
    )
    return mapped, off, max(yes), min(no)


def request(path, label, ids, prior):
    table, spec = FIELDS[label]
    cols = spec.split()
    key = cols[0]
    out = path / (label + ".csv")
    if out.exists():
        raw = out.read_text(encoding="utf8")
    elif prior is not None and label in ("cross", "source", "agis", "multiple"):
        cache_key = "astro" if label == "agis" else label
        old = prior / (cache_key + ".csv")
        hashes = unique(read(PAIR / "inputs.csv"), "label")
        check(digest(old) == hashes[cache_key]["sha256"], ("previous input", label))
        raw = old.read_text(encoding="utf8")
    else:
        nums = sorted(map(int, ids))
        check(len(nums) > 0 and min(nums) > 0, label)
        schema = "gaiadr3" if label == "dr3" else "gaiadr4"
        query = (
            f"SELECT {','.join(cols)} FROM {schema}.{table} WHERE {key} IN ("
            + ",".join(map(str, nums))
            + ")"
        )
        print("query", label, len(nums), flush=True)
        raw = fetch(path, label, query)
    reader = csv.DictReader(io.StringIO(raw))
    check(reader.fieldnames is not None and set(cols) <= set(reader.fieldnames), ("header", label))
    rows = []
    for r in reader:
        if (
            label in ("agis", "multiple")
            and prior is not None
            and not out.exists()
            and r[key] not in ids
        ):
            continue
        check(None not in r and None not in r.values() and r[key] in ids, ("row", label))
        rows.append({k: r[k] for k in cols})
    check(len(rows) < 100000, "TAP limit")
    rows.sort(key=lambda r: tuple(r[k] for k in cols))
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    payload = buf.getvalue().encode("utf8")
    if not out.exists():
        with out.open("xb") as f:
            f.write(payload)
    check(out.read_bytes() == payload, label)
    print(label, len(rows), digest(out), flush=True)
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    cli.add_argument("--prior", type=Path, help="read-only wide-dr4-paired inputs")
    args = cli.parse_args()
    p = args.data
    p.mkdir(exist_ok=True, parents=True)
    rows, stars = sample()
    edges = request(p, "cross", set(stars), args.prior)
    src = unique(request(p, "source", {r["source_id"] for r in edges}, args.prior))
    mapped = match(edges, src, stars)[0]
    members = set(mapped.values())
    single = request(p, "single", members, None)
    lia = {r["source_id"] for r in single if r["has_systemic_rv"] == "true" or r["radial_velocity_sys"]}
    lia |= {s for s in members if src[s]["radial_velocity_origin"] == "rvs_two_body_orbit"}
    orbit = members
    if args.prior is not None:
        old = args.prior / "orbit.csv"
        check(
            digest(old) == unique(read(PAIR / "inputs.csv"), "label")["orbit"]["sha256"],
            "previous orbit",
        )
        orbit = members & {r["source_id"] for r in read(old)}
    request(p, "nss", orbit, None)
    request(p, "lia", lia, None)
    # Exploratory quality control only where both velocities were published.
    pairs = [tuple(mapped[r["source_id" + i]] for i in "12") for r in rows]
    both = {k for z in pairs if all(src[j]["radial_velocity"] for j in z) for k in z}
    request(p, "quality", both, None)
    request(p, "dr3", {k for k, j in mapped.items() if j in both}, None)
    request(p, "agis", members, args.prior)
    request(p, "multiple", members, args.prior)


if __name__ == "__main__":
    main()
