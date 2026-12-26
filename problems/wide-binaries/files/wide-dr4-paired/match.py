"""Reproduce the DR3 neighbourhood decision and test the documented NSS repair.
Original code CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
See README.md for separate input terms and data provenance.
"""

import csv
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "wide-high-acc"
JOINT = HERE.parent / "wide-orbit-feasibility"
BINS = ("250-500", "500-1000", "1000-1500")
CAPS = (("1.2", 1.2), ("sqrt2", math.sqrt(2)))
K = 149597870700 / 31557600000
GM = 132712440018000 / 149597870700
MAS = 3600000
INPUTS = {
    HERE / "plan.md": "1be1c4d7dabb6a3fbbdf476b120d6c45e3c9deff21f9d1a1d59b80a6d2dbaff6",
    HERE / "repair.md": "2026dbb0fa0bf704c585dfbf37e996d0b937f3a36d57c7013c3a49e7e1708203",
    PRIOR / "pairs.csv": "9708adc56dcbadb30f4d3d1a06d060ecb441fc57d0ddda9013fb955fdd032dc3",
    JOINT / "sample.csv": "316f6d4d4978fc0531463f825812f9148705aee467af8d0f21a7e0ead434ead5",
    JOINT / "results.csv": "81b71fa5c21beda974bf62b0bbe7c0b5dd1ce129786e15a1907de99c1140691e",
}
ACC = "nss_acceleration_astro"
ORB = "nss_two_body_orbit"
MULT = "nss_multiple_orbits"
SINGLE = "all_source_astrometry"
ORIGINS = {SINGLE: "agis", ACC: "acc", ORB: "orbit", MULT: "multiple"}


def require(ok, info):
    if not ok:
        raise ValueError(info)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))


def unique(rows, key="source_id"):
    data = {r[key]: r for r in rows}
    require(len(data) == len(rows), ("duplicate", key))
    return data


def write(out, name, rows):
    path = out / (name + ".csv")
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for r in rows:
            require(set(r) == set(rows[0]), name)
            w.writerow({k: format(v, ".13g") if isinstance(v, float) else v for k, v in r.items()})


def motion(r):
    return all(r[k] and math.isfinite(float(r[k])) for k in ("ra", "dec", "pmra", "pmdec"))


def shifted(r, t=0):
    a, d = map(float, (r["ra"], r["dec"]))
    if t and motion(r):
        a += t * float(r["pmra"]) / (MAS * math.cos(math.radians(d)))
        d += t * float(r["pmdec"]) / MAS
    return math.radians(a), math.radians(d)


def separation(l, r):
    a, b = l
    c, d = r
    s = math.hypot(
        math.sin((b - d) / 2), math.sqrt(math.cos(b) * math.cos(d)) * math.sin((a - c) / 2)
    )
    return math.degrees(2 * math.asin(s)) * MAS


def accept(r, g, rad=60):
    return r < rad and -0.25 <= g <= 0.35


def nss(source, tables, info):
    """Restore parameters in the documented types only. Do not choose a best-fit orbit."""
    allowed = {
        ACC: ("acc", {"JerkColour"}),
        ORB: ("orbit", {"OrbitalPoorlyConstrained", "AstroSpectroSB2"}),
    }
    by = defaultdict(list)
    for name, (table, kinds) in allowed.items():
        for row in tables[table]:
            if row["solution_type"] in kinds:
                by[(row["source_id"], name)].append(row)
    fixed = {}
    delta = []
    for k, r in source.items():
        require(
            k == r["winning_source_id_astro"] and float(r["ref_epoch"]) == 2017.5, "winner or epoch"
        )
        require(bool(r["parallax"]) == bool(r["pmra"]) == bool(r["pmdec"]), "partial solution")
        if motion(r) or r["astrometry_origin"] not in allowed:
            continue
        pool = by[k, r["astrometry_origin"]]
        require(len(pool) == 1 and motion(pool[0]), "ambiguous NSS")
        u = pool[0]
        sep = separation(shifted(r), shifted(u))
        require(sep < 0.001 and float(u["parallax_error"]) > 0, "NSS position or parallax")
        delta.append(sep)
        fixed[k] = {
            **r,
            **{
                p: u[p]
                for p in (
                    "parallax",
                    "parallax_error",
                    "pmra",
                    "pmdec",
                    "pmra_error",
                    "pmdec_error",
                )
            },
        }
    info["n_fixed_sources"] = len(fixed)
    info["largest_nss_position_discrepancy_mas"] = max(delta)
    info["largest_fixed_displacement_mas"] = max(
        separation(shifted(r), shifted(r, -1.5)) for r in fixed.values()
    )
    return fixed


def files(path):
    for f, s in INPUTS.items():
        require(digest(f) == s, f)
    entries = read(HERE / "inputs.csv")
    tables = {}
    for r in entries:
        name = r["label"]
        f = path / (name + ".csv")
        require(
            digest(f) == r["sha256"] and f.stat().st_size == int(r["bytes"]), ("input changed", f)
        )
        tables[name] = read(f)
        require(len(tables[name]) == int(r["records"]), ("truncated", f))
    return tables


def compare_old(obs, old, info):
    d = []
    for pair in obs:
        for i in ("1", "2"):
            s = old[pair["source_id" + i]]
            require(float(s["ref_epoch"]) == 2016 and motion(s), "old epochs")
            for field in ("ra", "dec", "pmra", "pmdec"):
                require(float(pair[field + i]) == float(s[field]), "different DR3 astrometry")
            d.append(abs(float(pair["phot_g_mean_mag" + i]) - float(s["phot_g_mean_mag"])))
    info["max_old_G_difference"] = max(d)
    require(max(d) < 1e-6, "photometry agreement")


def match(tables, obs):
    info = {}
    ids = {r["source_id" + i] for r in obs for i in ("1", "2")}
    old = unique(tables["old"])
    src = unique(tables["source"])
    agis = unique(tables["astro"])
    cross = tables["cross"]
    reverse = tables["reverse"]
    require(len(obs) == 4762 and len(ids) == 9524, "members")
    require({e["dr3_source_id"] for e in cross} == ids, "old coverage")
    require(set(src) == set(agis) == {r["source_id"] for r in cross}, "new coverage")
    require(
        all(t["astro_pipeline"] == "3" and t["in_gaia_source"] == "true" for t in agis.values()),
        "AGIS",
    )
    edge = lambda t: (t["dr3_source_id"], t["source_id"])
    forward = {edge(t): t for t in cross}
    back = {edge(t): t for t in reverse}
    require(len(cross) == len(forward) and len(reverse) == len(back), "duplicate edges")
    require({k: r for k, r in back.items() if k[0] in ids} == forward, "asymmetric lookup")
    require(set(old) == {e["dr3_source_id"] for e in reverse}, "reverse DR3")
    info.update(
        old_sources=len(ids),
        forward_edges=len(cross),
        new_sources=len(src),
        reverse_edges=len(reverse),
        extra_old=len(set(old) - ids),
    )
    compare_old(obs, old, info)
    fix = nss(src, tables, info)
    full = src | fix
    official = set()
    repaired = set()
    via_old = set()
    ds = {}
    df = {}
    dg = {}
    dcheck = []
    gcheck = []
    for (i, j), m in back.items():
        a, b = old[i], src[j]
        prop = m["proper_motion_propagation"] == "true"
        require(prop == motion(b), "propagation flag")
        dist = separation(shifted(a), shifted(b, -1.5))
        g = float(m["magnitude_difference"]) if m["magnitude_difference"] else math.inf
        reported = float(m["angular_distance"])
        is_match = m["probable_match"] == "true"
        require(is_match == accept(reported, g) == accept(dist, g), "reproduce flags")
        dcheck.append(abs(reported - dist))
        if math.isfinite(g):
            dd = float(b["phot_g_mean_mag"]) - float(a["phot_g_mean_mag"])
            gcheck.append(abs(g - dd))
            require(accept(dist, g) == accept(dist, dd), "magnitude precision")
        if is_match:
            official.add((i, j))
        # The literal version changes only the previously unpropagated affected sources.
        ds[i, j] = separation(shifted(a), shifted(full[j], -1.5)) if j in fix else dist
        df[i, j] = separation(shifted(a, 1.5), shifted(b)) if motion(a) else math.inf
        dg[i, j] = g
        if accept(ds[i, j], g) if j in fix else is_match:
            repaired.add((i, j))
        if accept(df[i, j], g):
            via_old.add((i, j))
    info["max_separation_reproduction_mas"] = max(dcheck)
    info["max_G_difference_roundoff_mag"] = max(gcheck)
    info["min_official_distance_margin_mas"] = min(
        abs(float(r["angular_distance"]) - 60) for r in reverse
    )
    info["min_official_G_margin_mag"] = min(min(abs(t + 0.25), abs(t - 0.35)) for t in dg.values())
    info["n_external_no_G_edges"] = sum(not math.isfinite(t) for t in dg.values())
    require(max(dcheck) < 0.001 and max(gcheck) < 0.00001, "cross-check")
    variants = {"official": official, "reverse": official, "repair": repaired, "forward": via_old}
    for rad in (10, 30):
        variants["back" + str(rad)] = {k for k in back if accept(ds[k], dg[k], rad)}
        variants["forward" + str(rad)] = {k for k in back if accept(df[k], dg[k], rad)}
    matches = {}
    summary = []
    for name, eligible in variants.items():
        inside = [(i, j) for i, j in eligible if i in ids]
        n_old = Counter(i for i, j in inside)
        n_new = Counter(j for i, j in inside)
        outside = Counter(j for i, j in eligible)
        unique_in = {(i, j) for i, j in inside if n_old[i] == 1 and n_new[j] == 1}
        clean = {(i, j) for i, j in unique_in if outside[j] == 1}
        pairs = unique_in if name == "official" else clean
        matches[name] = dict(pairs)
        summary.append(
            {
                "rule": name,
                "old": len(ids),
                "edges": len(inside),
                "no_match": len(ids) - len(n_old),
                "old_multi": sum(v > 1 for v in n_old.values()),
                "new_multi": sum(v > 1 for v in n_new.values()),
                "conflicts_outside": len(unique_in - clean),
                "paired_sources": len(pairs),
                "same_id": sum(i == j for i, j in pairs),
                "max_back_mas": max(ds[k] for k in pairs),
                "max_forward_mas": max(df[k] for k in pairs),
                "min_other_back_mas": min(ds[k] for k in forward if k not in pairs),
                "min_other_forward_mas": min(df[k] for k in forward if k not in pairs),
            }
        )
    chosen = set(matches["repair"].items())
    added = chosen - official
    info["new_matches"] = len(added)
    info["lost_official"] = len(set(matches["official"].items()) - chosen)
    info["new_matches_missing_motion"] = sum(j in fix for i, j in added)
    info["min_pre_repair_added_mas"] = min(float(forward[k]["angular_distance"]) for k in added)
    info["max_pre_repair_added_mas"] = max(float(forward[k]["angular_distance"]) for k in added)
    info["max_DR4_back_corrected_mas"] = max(ds[k] for k in added)
    info["max_DR3_forward_added_mas"] = max(df[k] for k in added)
    info["min_nonchosen_back_mas"] = min(ds[k] for k in forward if k not in chosen)
    info["min_nonchosen_forward_mas"] = min(df[k] for k in forward if k not in chosen)
    require(
        set(matches["repair"]) == ids and len(chosen) == len({j for i, j in chosen}),
        "coverage after repair",
    )
    for label in ("back10", "back30", "forward10", "forward30", "forward"):
        require(matches[label] == matches["repair"], ("not robust", label))
    require(matches["official"] == matches["reverse"] and info["lost_official"] == 0, "official")
    require(all(j in fix for i, j in added), "unexpected new match")
    return info, summary, matches, src, full, agis
