"""Check secondary bounds with second.py geometry and direct vector calculations.
Run after audit.py and information.py. No import of model.py or run.py.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
from collections import Counter
from pathlib import Path

from audit import (
    B,
    alt,
    axes,
    checked_ids,
    dot,
    grav,
    k,
    observation,
    pc_mas,
    plus,
    read,
    rebuild,
    require,
    scaled,
)


def inputs(row, a, b, width, widen=False):
    """Endpoint masses use the polynomial from second.py, with full 3D PM vectors."""
    _, _, _, s, c = axes(a, b)
    lo = hi = s
    if widen:
        angular = B(0)
        for n in "12":
            dec = B(float(row["dec" + n])) * alt.rad
            angular += B(float(row["ra_error" + n])) / dec.cos() + B(float(row["dec_error" + n]))
        lo = s - angular * width / (2 * pc_mas)
        hi = s + angular * width / (2 * pc_mas)
        c = (1 - hi * hi).sqrt()
    d = []
    T = M = B(0)
    for j, star in zip("12", (a, b)):
        p, sig, _, mu, _, _, mass = star
        pl = p - width * sig
        M += mass(pl, B(width))
        err2 = sum(B(float(row[field + "_error" + j])) ** 2 for field in ("pmra", "pmdec"))
        T += hi * k * (dot(mu, mu).sqrt() + width * err2.sqrt()) / (c * pl)
        d.append(pc_mas / (p + width * sig))
    dist = lo * sum(d)
    require(dist > 0 and c > 0, "geometry")
    g = grav * M * (B(2) if widen else B(11) / 10)
    return c, T, 2 * g, T + (2 * g / dist).sqrt() / c, dist, d


def close(x, y):
    return abs(x - B(float(y))) < (1 + abs(x)) * B("1e-9")


def indicator(x):
    require(x > 0 or x < 0, "threshold")
    return "1" if x > 0 else "0"


def travel(row, a, b):
    _, _, twice, cap, scale, distances = inputs(row, a, b, 8, True)
    tau = 6 / k
    # Speed on r >= scale/2. No crossing during the observed baseline.
    half = scale / 2
    travel_limit = tau * (twice / half).sqrt()
    require(travel_limit < half, "distance")
    delta = tau * twice / (2 * (scale - travel_limit) ** 2)
    persp = []
    for d in distances:
        require(d > tau * 1000, "near observer")
        persp.append(tau * 1000000 / (d - tau * 1000))
    return cap, delta, persp


def independent_time_check(r, a, b, obs, single, old, detail, repeat, same):
    """Compare the two signed velocity gaps directly, by subtracting intervals."""
    cap, delta, persp = travel(r, a, b)
    motion = delta + sum(persp)
    require(
        close(delta, detail["orbital"])
        and close(sum(persp), detail["perspective"])
        and close(cap, detail["wide_max"]),
        "six-year motion",
    )
    for key, mult, bias in (("wide3", 3, 0.5), ("wide5", 5, 0.5), ("wide5big", 5, 5)):
        lhs = abs(obs[0][0] - obs[1][0]) - sum(mult * e + bias for _, e in obs)
        require(detail[key] == indicator(lhs - cap - motion), key)
    for i, (prev, current) in enumerate(zip(old, single)):
        if prev is None:
            continue
        t = same[(r["row1"], str(i + 1))]
        require(close(delta + persp[i], t["motion"]), "one motion")
        for mult in (3, 5):
            gap = abs(prev[0] - current[0]) - mult * (prev[1] + current[1]) - 1
            require(
                close(gap, t["residual" + str(mult)])
                and indicator(gap) == indicator(B(float(t["residual" + str(mult)]))),
                "star contrast",
            )
    if None in old:
        return
    t = repeat[r["row1"]]
    require(close(motion, t["motion"]), "motion")
    for mult in (3, 5):
        for bias, label in ((0.5, "conflict"), (5, "big")):
            # Use intervals for star-by-star changes, intersect after granting motion.
            gaps = []
            for prev, current in zip(old, single):
                mid = prev[0] - current[0]
                side = mult * (prev[1] + current[1]) + 2 * bias
                gaps.append((mid - side, mid + side))
            (l, u), (v, w) = gaps
            gap = (v - u).max(l - w)
            require(t[label + str(mult)] == indicator(gap - motion), "release contrast")
            if bias == 0.5:
                require(close(gap, t["residual" + str(mult)]), "signed difference")


def before(row, a, b, entry):
    top = int(entry["upper_au"])
    # Old construction at zero arithmetic mean. Reconstruct the separation
    # from the parallax perturbations rather than using a trial depth formula.
    t = tuple(B(float.fromhex(entry[x])) for x in ("x", "y", "b1", "c1", "b2", "c2", "f1", "f2"))
    g, _, h, lim, _, z = rebuild(row, t, (a, b))
    m = plus(g, h, z / 2)
    require(dot(m, m) < lim, "before velocities")
    x, y = t[:2]
    p, q, dp, dq = a[0], b[0], a[1], b[1]
    sig = (dp**2 + dq**2).sqrt()
    y -= (p - q) / sig
    pa = p + dp * (dq * x + dp * y) / sig
    pb = q + dq * (dp * x - dq * y) / sig
    sep = plus(scaled(b[2], pc_mas / pb), a[2], -pc_mas / pa)
    dist = dot(sep, sep).sqrt()
    require(dist > top and close(dist, entry["old_r_au"]), "old witness farther")


def verify_separation(row, a, b, obs, entry):
    c, T, gm, max_delta, _, _ = inputs(row, a, b, 5)
    (v1, s1), (v2, s2) = obs
    d = v2 - v1
    w = 3 * (s1 + s2) + 1
    floor = c * (abs(d) - w - T)
    top = int(entry["upper_au"])
    require(floor > 0 and (top - 1) * floor**2 < gm < top * floor**2, "integer separation bound")
    require(close(floor, entry["bisector_floor"]), "velocity floor")
    before(row, a, b, entry)
    v, u, h, lim, avg, diff = rebuild(row, (B(0),) * 8, (a, b))

    def passes(width, restrict):
        mean = avg.min(B(50)).max(B(-50)) if restrict else avg
        choose = diff.min(d + width).max(d - width)
        m = plus(plus(v, u, mean), h, choose / 2)
        return dot(m, m) < lim

    def width(key):
        rho = B(round(float(entry[key]) * 100000)) / 100000
        return 3 * ((s1 - s2) ** 2 + 2 * (1 - rho) * s1 * s2).sqrt() + 1

    require(passes(w, True), "holding cap50 and adding difference")
    require(passes(width("rho_ok"), False), "lower rho feasible")
    require(abs(d) - width("rho_no") > max_delta, "higher rho impossible")


def grade(c, w, T, bound):
    lo, hi = c - w, c + w
    if lo > bound or hi < -bound:
        return "out"
    if lo < -bound and hi > bound:
        return "cover"
    if lo < -T and hi > T:
        return "cancel"
    if lo > T or hi < -T:
        return "forced"
    return "intermediate"


def verify(data, out):
    def table(place, name, key="source_id"):
        rows = read(place / (name + ".csv"))
        result = {r[key]: r for r in rows}
        require(len(result) == len(rows), "duplicate")
        return result

    rows = alt.read("sample")
    src, mapping = checked_ids(data, rows)
    agis = table(data, "agis")
    info = table(out, "information", "row1")
    detail = table(out, "differential", "row1")
    common = table(out, "both_releases", "row1")
    single = table(data, "single")
    old = table(data, "dr3")
    same = {(t["row1"], t["star"]): t for t in read(out / "same_star.csv")}
    widths = read(out / "widths.csv")
    seven = {(t["era"], t["row1"]): t for t in read(out / "seven.csv")}
    depth = {(t["era"], t["row1"]): t for t in read(out / "depth.csv")}
    counts = Counter()
    boxes = 0
    for era, file in [("EDR3", "decisions"), ("AGIS", "agis_rv")]:
        labels = table(out, file, "row1")
        for row in rows:
            r = dict(row)
            j = r["row1"]
            ids = [r["source_id" + i] for i in "12"]
            js = [mapping[key] for key in ids]
            if j not in info and (era, j) not in depth:
                continue
            if era == "AGIS":
                for num, star in zip("12", js):
                    for key, y in agis[star].items():
                        if key != "source_id" and key + num in r:
                            r[key + num] = y
            a, b = [alt.star(r, i) for i in (1, 2)]
            obs = [observation(src[i]) for i in js]
            _, T, _, maximum, scale, _ = inputs(r, a, b, 5)
            if (era, j) in depth:
                d = depth[(era, j)]
                cap = int(d["limit"]) if d["limit"] else None
                if cap:
                    require(
                        min(abs(v) + 3 * e + B(1) / 2 + maximum / 2 for v, e in filter(None, obs)) < cap,
                        "depth cap",
                    )
                else:
                    require(not any(obs), "no velocities")
                for k0 in (0, 14):
                    require(d["exclude" + str(k0)] == "1", "depth floor")
                    boxes += alt.verify(r, 5, 11, cap, k0)
                if d["exclude_pc"] == "1":
                    n = int(d["pc_test"])
                    require(n * scale > pc_mas / 1000, "depth limit")
                    boxes += alt.verify(r, 5, 11, cap, n)
            if j not in info:
                continue
            c = obs[1][0] - obs[0][0]
            e = obs[0][1] + obs[1][1]
            for t in widths:
                if t["era"] != era:
                    continue
                key = grade(c, int(t["k"]) * e + 2 * float(t["b"]), T, maximum)
                counts[era, t["k"], t["b"], key] += 1
            label = grade(c, 3 * e + 1, T, maximum)
            target = info[j][era]
            require(label == target, "grading")
            cap = labels[j]["cap50"] == "1" or label == "out"
            require(int(info[j][era + "_cap50_delta"]) == int(cap), "cap50 control")
            if label == "forced":
                verify_separation(r, a, b, obs, seven.pop((era, j)))
            if era == "EDR3":
                x = [observation(single[i], "radial_velocity_single") for i in js]
                y = [observation(old[i]) for i in ids]
                independent_time_check(r, a, b, obs, x, y, detail[j], common, same)
    require(not seven, "unused bounds")
    for t in widths:
        for label in ("cover", "cancel", "intermediate", "forced", "out"):
            col = "cancel_only" if label == "cancel" else label
            require(counts[t["era"], t["k"], t["b"], label] == int(t[col]), ("width test", t, label))
    print(
        "verified both astrometries,",
        len(info),
        "double RVs,",
        len(depth),
        "depth cases,",
        boxes,
        "depth boxes and",
        len(common),
        "release contrasts",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    verify(args.data, args.out)
