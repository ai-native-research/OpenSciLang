"""Reconstruct the EDR3 normalisation, then vary only the specified DR4 inputs.
CC BY 4.0 for this code. dainuofei with OpenAI Codex (GPT-6).
"""

import math
from collections import Counter, defaultdict

from match import (
    ACC,
    BINS,
    CAPS,
    GM,
    JOINT,
    ORIGINS,
    PRIOR,
    SINGLE,
    K,
    files,
    match,
    motion,
    read,
    require,
    separation,
    shifted,
    unique,
    write,
)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    x, y, z = a
    r, s, t = b
    return (y * t - z * s, z * r - x * t, x * s - y * r)


def vector(r):
    a, d = shifted(r)
    c, s = math.cos(a), math.sin(a)
    b, t = math.cos(d), math.sin(d)
    u, v = float(r["pmra"]), float(r["pmdec"])
    return (b * c, b * s, t), (-s * u - c * t * v, c * u - s * t * v, b * v)


def transport(two):
    """Components along the directed short arc and its pole, star 2 minus 1."""
    (a, u), (b, v) = map(vector, two)
    n = cross(a, b)
    scale = math.hypot(*n)
    require(scale > 0 and dot(a, b) > 0, "sky positions")
    n = tuple(x / scale for x in n)
    return (dot(v, cross(n, b)) - dot(u, cross(n, a)), dot(v, n) - dot(u, n))


def sectors(r):
    i = math.floor((float(r["ra"]) % 360) / 30)
    j = math.floor(3 * (1 + math.sin(math.radians(float(r["dec"])))))
    return int(i + 12 * min(max(j, 0), 5))


def plx(two):
    a, b = two
    p, q = float(a["parallax"]), float(b["parallax"])
    x, y = float(a["parallax_error"]), float(b["parallax_error"])
    require(min(p, q, x, y) > 0, "parallax")
    return (p * y * y + q * x * x) / (x * x + y * y)


def old_scale(rows, obs, ref):
    p = plx(rows)
    s = float(obs["pairdistance"]) * 3600000 / p
    mass = 0
    for i, r in enumerate(rows, 1):
        m = float(r["phot_g_mean_mag"]) + 5 * math.log10(p / 100)
        require(6.2 <= m <= 10.8, "calibration window")
        x = 10 ** (3.129 + m * (-1.5406 + m * (0.27513 + m * (-0.021661 + m * 0.0005991))))
        require(abs(x - float(ref["m" + str(i)])) < 1e-10, "old mass")
        mass += x
    vc = math.sqrt(GM * mass / s)
    require(
        abs(s - float(ref["s_au"])) < 1e-8 and abs(vc - float(ref["vc_kms"])) < 1e-10, "old scale"
    )
    return p, s, mass, K / p / vc


def good(row):
    return row["unreliable_astrometry"] == "false"


def strict(row):
    return (
        good(row)
        and bool(row["ruwe"])
        and 0 < float(row["ruwe"]) < 1.2
        and bool(row["ipd_frac_multi_peak"])
        and 0 <= float(row["ipd_frac_multi_peak"]) <= 2
        and float(row["parallax"]) / float(row["parallax_error"]) > 50
    )


def gap(two):
    a, b = two
    return (float(a["parallax"]) - float(b["parallax"])) / math.hypot(
        float(a["parallax_error"]), float(b["parallax_error"])
    )


def which(s):
    return ("below", *BINS, "above")[sum(s >= v for v in (250, 500, 1000, 1500))]


def nss_index(tables):
    sets = {k: {r["source_id"] for r in tables[k]} for k in ("acc", "orbit", "multiple", "multi")}
    multi = {r["source_id"] for r in tables["multi"] if int(r["number_of_pairs"]) > 1}
    res = {}
    friends = defaultdict(set)
    for r in tables["resolved"] + tables["res2"]:
        a, b = r["source_id"], r["source_id_secondary"]
        k = frozenset((a, b))
        require(a != b and (k not in res or res[k] == r), "resolved codes")
        res[k] = r
        friends[a].add(b)
        friends[b].add(a)

    def tags(keys):
        found = {k: bool(keys & v) for k, v in sets.items()}
        direct = res.get(keys, {})
        kind = direct.get("solution_type", "none")
        found.update(
            any_trajectory=found["acc"] or found["orbit"] or found["multiple"],
            multigroup=bool(keys & multi),
            resolved=keys in res,
            other_resolved=any(friends[k] - keys for k in keys),
            diverse=kind.startswith("Diverse"),
            resolved_type=kind,
        )
        return found

    return tags, len(res)


def native(o, i):
    return {
        k: o[k + i]
        for k in (
            "source_id",
            "ra",
            "dec",
            "pmra",
            "pmdec",
            "parallax",
            "parallax_error",
            "phot_g_mean_mag",
        )
    }


def make(path, out):
    tables = files(path)
    obs = read(JOINT / "sample.csv")
    ref = unique(read(PRIOR / "pairs.csv"), "row1")
    previous = unique(read(JOINT / "results.csv"), "row1")
    info, summary, links, src, fixed, agis = match(tables, obs)
    write(out, "matching", summary)
    tag, info["resolved_unique_edges"] = nss_index(tables)
    work = []
    index = []
    kinematics = []
    gaps = []
    origins = Counter()
    nss_hits = Counter()
    old_errors = []
    paired = []
    for o in obs:
        i = o["row1"]
        r = ref[i]
        old = [native(o, z) for z in "12"]
        ids = [z["source_id"] for z in old]
        require(ids == [r["source_id" + z] for z in "12"], "pair")
        keys = [links["repair"][k] for k in ids]
        require(keys[0] != keys[1], "self pair")
        b = [src[k] for k in keys]
        restored = [fixed[k] for k in keys]
        basic = [agis[k] for k in keys]
        require(all(map(motion, restored + basic)), "incomplete after repair")
        agree = all(z in links["official"] for z in ids)
        available = agree and all(map(motion, b))
        stage = "direct" if available else ("filled" if agree else "propagated")
        for j, (q, a, ik) in enumerate(zip(b, basic, ids, strict=True), 1):
            origin = ORIGINS[q["astrometry_origin"]]
            status = (
                "unmatched" if ik not in links["official"] else ("ok" if motion(q) else "missing")
            )
            origins[(j, origin, status)] += 1
            if q["astrometry_origin"] == SINGLE:
                require(
                    all(a[k] == q[k] for k in ("ra", "dec", "pmra", "pmdec", "parallax")),
                    "AGIS values",
                )
            if not motion(q):
                nss_hits[origin] += 1
        p, s, mass, scale = old_scale(old, o, r)
        u0, u4, ua = (scale * math.hypot(*transport(x)) for x in (old, restored, basic))
        old_errors.append(abs(u0 - float(r["u"])))
        require(
            (u0 > 1.2) == bool(int(r["above12"]))
            and (u0 > math.sqrt(2)) == bool(int(r["above_sqrt2"])),
            i,
        )
        require(which(s) == r["bin_au"] == o["bin_au"], i)
        p4 = plx(restored)
        sep = separation(*map(shifted, restored))
        s4 = sep / p4
        ud = K / p4 * math.hypot(*transport(restored)) * math.sqrt(s4 / (GM * mass))
        ns = any(z["astrometry_origin"] != SINGLE for z in b)
        features = tag(frozenset(keys))
        resolved_type = features.pop("resolved_type")
        labels = {
            **features,
            "used_nss": ns,
            "used_acc": any(t["astrometry_origin"] == ACC for t in b),
            "used_orbit": any(ORIGINS[t["astrometry_origin"]] == "orbit" for t in b),
            "used_multiple": any(ORIGINS[t["astrometry_origin"]] == "multiple" for t in b),
            "no_trajectory": not features["any_trajectory"],
            "agis_origin": not ns,
            "excluded35": previous[i]["main"] == "N",
            "equal_distance_excluded39": previous[i]["same"] == "N",
            "free12": previous[i]["free"] == "N",
            "both_G_ge13": previous[i]["both_G_ge13"] == "1",
            "changed_id": ids != keys,
        }
        require(not ns or labels["any_trajectory"], "missing table for NSS")
        if not ns:
            require(u4 == ua, "same motion")
        valid = all(map(good, b))
        quality = all(map(strict, b))
        require(not quality or valid, "quality")
        if available:
            require(restored == b, "direct comparison must not change")
        row = {
            "row1": int(i),
            "bin_au": r["bin_au"],
            "stage": stage,
            "sector": sectors(old[0]),
            "excluded35": int(labels["excluded35"]),
            "u_old": u0,
            "u_new": u4,
            "u_agis": ua,
            "u_revised_distance": ud,
            "bin_new": which(s4),
        }
        index.append(row)
        gaps.append({"row1": int(i), "old": gap(old), "new": gap(restored), "agis": gap(basic)})
        require(abs(gaps[-1]["old"] - float(previous[i]["d0"])) < 1e-9, "gap")
        require(valid == (not ns), "unreliable flag and origin no longer agree in sample")
        # Retain a separate local-only table to enable exact independent checks.
        # No fields from the new archive are redistributed in this table in the repository.
        work.append(
            dict(
                row,
                good=valid,
                strict=quality,
                tags=labels,
                resolved_type=resolved_type,
                origin1=ORIGINS[b[0]["astrometry_origin"]],
                origin2=ORIGINS[b[1]["astrometry_origin"]],
            )
        )
        paired.append((keys[0], keys[1]))
        kinematics.append(
            dict(
                row1=i,
                **{f"dr4_id{j}": k for j, k in enumerate(keys, 1)},
                p=p,
                s=s,
                mt=mass,
                p4=p4,
                s4=s4,
                good=int(valid),
                strict=int(quality),
                resolved_model=resolved_type,
                **{k: int(v) for k, v in labels.items()},
            )
        )
    info["max_abs_old_u_error"] = max(old_errors)
    info["n_moved"] = sum(z["bin_au"] != z["bin_new"] for z in work)
    info["n_no_motion_acc"] = nss_hits["acc"]
    info["n_no_motion_orbit"] = nss_hits["orbit"]
    info["min_threshold_gap"] = min(
        abs(z[k] - t)
        for z in index
        for k in ("u_old", "u_new", "u_agis", "u_revised_distance")
        for _, t in CAPS
    )
    info["n_sectors"] = len({t["sector"] for t in index})
    no_conflict = {k for pair in paired for k in pair}
    require(len(no_conflict) == 9524 and len(index) == 4762, "coverage")
    require(info["max_abs_old_u_error"] < 1e-8 and info["min_threshold_gap"] > 1e-9, "accuracy")
    require(sum(q["excluded35"] for q in index) == 35, "previous")
    require(sum(origins.values()) == 9524, "origins")
    write(out, "pairs", index)
    write(out, "local", kinematics)
    write(out, "cases", [e for r, e in zip(work, gaps, strict=True) if r["tags"]["excluded35"]])
    checks = []
    for stage in ("direct", "all"):
        data = [
            g for r, g in zip(work, gaps, strict=True) if stage == "all" or r["stage"] == "direct"
        ]
        for col in ("new", "agis"):
            for level in (3, 5, 8):
                h = [(abs(d["old"]) > level, abs(d[col]) > level) for d in data]
                checks.append(
                    {
                        "stage": stage,
                        "variant": col,
                        "limit": level,
                        "n": len(data),
                        "old": sum(x for x, _ in h),
                        "new": sum(y for _, y in h),
                        "both": sum(x and y for x, y in h),
                    }
                )
    write(out, "parallax", checks)
    write(out, "checks", [{"item": k, "value": v} for k, v in info.items()])
    write(
        out,
        "origins",
        [
            {"star": j, "origin": o, "official": status, "n": n}
            for (j, o, status), n in sorted(origins.items())
        ],
    )
    return work
