"""Validate the fixed sample; keep pipeline provenance and missing values distinct.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import math
import struct
from collections import Counter, defaultdict
from dataclasses import dataclass

import obtain as o
from model import A, need

RVS = "all_source_rvs"
NSS = "nss_two_body_orbit"
LIA = "rvs_two_body_orbit"
TAGS = {RVS: "single", NSS: "NSS", LIA: "LIA"}


def value(r, name):
    """Only finite speeds with positive errors. Both empty is missing."""
    if r is None:
        return None
    v, e = r[name], r[name + "_error"]
    need(bool(v) == bool(e), ("partial RV", name))
    if v == "":
        return None
    v, e = float(v), float(e)
    need(math.isfinite(v) and math.isfinite(e) and e > 0, name)
    return A(v), A(e)


def same_float(v, w):
    return all(
        struct.pack(">f", float(a)) == struct.pack(">f", float(b)) for a, b in zip(v, w, strict=True)
    )


@dataclass
class Data:
    main: tuple | None
    single: tuple | None
    nss: tuple | None
    amp: A | None
    lia: tuple | None
    valid_lia: bool
    tag: str
    nss_type: str
    method: str
    astro_nss: bool
    deblend: float | None
    variable: bool | None
    old: tuple | None
    old_method: str
    mag: float | None
    score: float | None


def validated(s, r, n, j, old, q):
    main = value(s, "radial_velocity")
    raw = value(r, "radial_velocity_single")
    single = raw if r["radial_velocity_single_is_valid"] == "true" else None
    need((main is None) == (single is None), "coverage differs")
    need(r["radial_velocity_single_is_valid"] in ("true", "false"), "validity")
    gamma = [t for t in n if t["center_of_mass_velocity"]]
    need(len(gamma) <= 1, "multiple NSS gamma")
    nss = value(gamma[0], "center_of_mass_velocity") if gamma else None
    nss_type = gamma[0]["solution_type"] if gamma else ""
    amp = None
    if nss:
        need(nss_type in ("SB1", "AstroSpectroSB1", "EclipsingSpectroSB1"), "unhandled model")
        amp = A(float(gamma[0]["semi_amplitude_primary"]))
        need(amp > 0, "semi-amplitude")
    lia = value(j, "center_of_mass_velocity")
    need((r["has_systemic_rv"] == "true") == (lia is not None), "LIA flag")
    need(value(r, "radial_velocity_sys") == lia, "LIA mismatch")
    ok = False
    if lia is not None:
        choices = [t for t in n if t["solution_type"] in ("Orbital", "AstroSpectroSB1")]
        need(len(choices) <= 1, "ambiguous main orbit")
        if choices:
            t = choices[0]
            ok = all(
                abs(A(float(j[k])) - A(float(t[k]))) < 3 * A(float(t[k + "_error"]))
                for k in ("period", "eccentricity")
            )
    if main:
        tag = TAGS[s["radial_velocity_origin"]]
        if tag == "NSS":
            need(nss is not None and same_float(nss, main), "NSS provenance")
        else:
            need(main == {"single": single, "LIA": lia}[tag], "exact provenance")
    else:
        tag = "invalid" if raw is not None else "missing"
    cnt = int(r["rv_nb_transits"] or 0)
    deb = int(r["rv_nb_deblended_transits"] or 0)
    need(0 <= deb <= cnt and (cnt > 0 or main is None), "transits")
    variable = None
    if (
        r["rv_chisq_pvalue"]
        and r["rv_renormalised_gof"]
        and int(r["rv_nb_stat_transits_robust"] or 0) >= 10
    ):
        variable = float(r["rv_chisq_pvalue"]) < 0.01 and float(r["rv_renormalised_gof"]) > 4
    previous = value(old, "radial_velocity")
    method = r["rv_single_method_used"]
    if main:
        need(method in ("1", "2"), "unexpected combined method")
    if previous:
        need(old["rv_method_used"] in ("1", "2"), "unexpected DR3 method")
    score = (
        float(q["rv_single_outlier_probability"]) if q and q["rv_single_outlier_probability"] else None
    )
    need(score is None or 0 <= score <= 1, "exceptional score")
    return Data(
        main,
        single,
        nss,
        amp,
        lia,
        ok,
        tag,
        nss_type,
        method,
        s["astrometry_origin"] != "all_source_astrometry",
        deb / cnt if cnt else None,
        variable,
        previous,
        old["rv_method_used"] if previous else "",
        float(q["external_apparent_grvs"]) if q else None,
        score,
    )


def load(path):
    tabs = {}
    for rec in o.read(o.HERE / "inputs.csv"):
        name = rec["key"]
        f = path / (name + ".csv")
        need(
            o.digest(f) == rec["sha256"] and f.stat().st_size == int(rec["bytes"]),
            ("changed input", name),
        )
        tabs[name] = o.read(f)
        need(len(tabs[name]) == int(rec["n"]), ("length", name))
    rows, stars = o.sample()
    src = o.unique(tabs["source"])
    mapped, official, nearest, other = o.match(tabs["cross"], src, stars)
    single, lia, quality, dr3 = [o.unique(tabs[k]) for k in ("single", "lia", "quality", "dr3")]
    nss = defaultdict(list)
    for r in tabs["nss"]:
        nss[r["source_id"]].append(r)
    members = set(mapped.values())
    # In this sample the multiple-orbit table has only astrometric models.
    wider = o.unique(tabs["multiple"])
    need(
        set(wider) == {j for j in members if src[j]["astrometry_origin"] == "nss_multiple_orbits"},
        "multiple provenance",
    )
    need(
        all(
            t["solution_type"] in ("OrbitalAlternativeAcceleration", "OrbitalAlternativeJerk")
            for t in wider.values()
        ),
        "spectroscopic multiple model",
    )
    need(set(single) == members and set(lia) <= members and set(nss) <= members, "spectroscopy keys")
    both = set()
    for r in rows:
        ks = [r["source_id" + i] for i in "12"]
        if all(src[mapped[k]]["radial_velocity"] for k in ks):
            both.update(ks)
    need(both == set(dr3) and {mapped[k] for k in both} == set(quality), "control keys")
    data = {
        k: validated(src[j], single[j], nss.get(j, []), lia.get(j), dr3.get(k), quality.get(j))
        for k, j in mapped.items()
    }
    for f, h in (
        (o.OLD / "results.csv", "81b71fa5c21beda974bf62b0bbe7c0b5dd1ce129786e15a1907de99c1140691e"),
        (o.PAIR / "pairs.csv", "146980c73967c147ff176cc3d43b535af6e3307e26a2199bf8195c62ac0a9d5f"),
    ):
        need(o.digest(f) == h, "prior labels")
    past = o.unique(o.read(o.OLD / "results.csv"), "row1")
    stages = o.unique(o.read(o.PAIR / "pairs.csv"), "row1")
    for r in rows:
        keys = [r["source_id" + i] for i in "12"]
        matched = all((k, mapped[k]) in official for k in keys)
        need(matched == (stages[r["row1"]]["stage"] != "propagated"), "paired stage")
    counts = {
        "edges": len(tabs["cross"]),
        "candidates": len(src),
        "old_stars": len(stars),
        "matches": len(mapped),
        "official": len(official),
        "changed_id": sum(k != j for k, j in mapped.items()),
        "max_mas": round(nearest, 6),
        "min_other_mas": round(other, 6),
        "two_body_rows": len(tabs["nss"]),
        "two_body_stars": len(nss),
        "valid_single": sum(v.single is not None for v in data.values()),
        "nss_gamma": sum(v.nss is not None for v in data.values()),
        "lia": sum(v.lia is not None for v in data.values()),
        "lia_pass": sum(v.valid_lia for v in data.values()),
        "lia_used_fail": sum(v.tag == "LIA" and not v.valid_lia for v in data.values()),
        "nss_and_lia": sum(v.lia is not None and v.nss is not None for v in data.values()),
        "nss_used": sum(v.tag == "NSS" for v in data.values()),
        "alt_nss": sum(v.tag != "NSS" and v.nss is not None for v in data.values()),
    }
    counts.update({"main_" + k: v for k, v in Counter(t.tag for t in data.values()).items()})
    counts.update(
        {"nss_" + k: v for k, v in Counter(t.nss_type for t in data.values() if t.nss).items()}
    )
    counts.update(
        {"multiple_" + k: v for k, v in Counter(t["solution_type"] for t in wider.values()).items()}
    )
    counts.update(
        {"valid_method_" + k: v for k, v in Counter(t.method for t in data.values() if t.single).items()}
    )
    basic = o.unique(tabs["agis"])
    need(set(basic) == members and all(t["astro_pipeline"] == "3" for t in basic.values()), "all AGIS-4")
    return data, past, stages, counts, {k: basic[j] for k, j in mapped.items()}


def update(row, basic):
    r = dict(row)
    for i in "12":
        t = basic[r["source_id" + i]]
        for field in o.FIELDS["agis"][1].split()[1:-1]:
            need(field + i in r and math.isfinite(float(t[field])), field)
            r[field + i] = t[field]
    return r
