"""Optional controls on depth, using the independent verifier's coordinates.
Run audit.py and verify_bounds.py first for the unconstrained decisions and
depth exclusions. CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
from pathlib import Path

from audit import (
    B,
    alt,
    axes,
    bands,
    both,
    checked_ids,
    dot,
    grav,
    k,
    observation,
    pc_mas,
    plus,
    read,
    require,
    scaled,
)


def q_extreme(r, a, b, box):
    """Maximum parallax ratio when p1/p2=1 is unreachable from below."""
    P, e = a[:2]
    Q, f = b[:2]
    q = (P * Q + 5 * ((P * f) ** 2 + (Q * e) ** 2 - 25 * (e * f) ** 2).sqrt()) / (
        Q**2 - 25 * f**2
    )
    require(Q > 5 * f and P < q * Q and q < 1, "upper endpoint")
    norm = (e**2 + (q * f) ** 2).sqrt()
    # Analytically, z1^2+z2^2 is exactly 25. No spare budget.
    z1, z2 = 5 * e / norm, -5 * q * f / norm
    x, y = P + z1 * e, Q + z2 * f
    s, c = axes(a, b)[3:]
    D = c * (1 - q) / (s * (1 + q))
    pos = plus(scaled(b[2], pc_mas / y), a[2], -pc_mas / x)
    dist = dot(pos, pos).sqrt()
    # Conditional means, fixed flux, and no residual proper-motion changes.
    mu1, mu2 = plus(a[3], a[4], z1), plus(b[3], b[4], z2)
    v = plus(scaled(mu2, k / y), mu1, -k / x)
    M = B(0)
    for i, p in enumerate((x, y), 1):
        mag = B(float(r["phot_g_mean_mag" + str(i)])) + 5 * (p / 100).log() / alt.log
        require(6 < mag < B(27) / 2, "photometry")
        poly = 31290000 - 15406000 * mag + 2751300 * mag**2 - 216610 * mag**3 + 5991 * mag**4
        M += (alt.log * poly / 10000000).exp()
    # Choose the RV difference first, then the mean within its legal interval.
    g, h = plus(b[2], a[2], -1), plus(a[2], b[2])
    lo, hi = both(box)
    delta = (-2 * dot(v, h) / dot(h, h)).max(lo).min(hi)
    r1, r2 = box
    lower = (r1[0] + delta / 2).max(r2[0] - delta / 2)
    upper = (r1[1] + delta / 2).min(r2[1] - delta / 2)
    require(lower < upper, "interior difference")
    mean = (-dot(v, g) / dot(g, g)).max(lower).min(upper)
    rel = plus(plus(v, g, mean), h, delta / 2)
    factor = dist * dot(rel, rel) / (2 * grav * M)
    require(B("14.68352012") < D < B("14.68352013"), "depth")
    require(B("4028.1874") < dist < B("4028.1875"), "separation")
    require(factor < B("0.631"), "energy")
    print("1765948: q+, min |D|, separation (au), sufficient lambda >")
    print(q, D, dist, factor, sep="\n")


def radius(a, b, point):
    p, e = a[:2]
    q, f = b[:2]
    x, y = point
    L = (e**2 + f**2).sqrt()
    diff = y - (p - q) / L
    p1 = p + e * (f * x + e * diff) / L
    p2 = q + f * (e * x - f * diff) / L
    vec = plus(scaled(b[2], pc_mas / p2), a[2], -pc_mas / p1)
    return dot(vec, vec).sqrt()


def main(data, out):
    rows = alt.read("sample")
    src, match = checked_ids(data, rows)
    agis = {t["source_id"]: t for t in read(data / "agis.csv")}
    w = {(t["era"], t["row1"]): t for t in read(out / "witnesses.csv") if t["model"] == "main"}
    depth = {(t["era"], t["row1"]): t for t in read(out / "depth.csv")}
    for era, name in (("EDR3", "decisions"), ("AGIS", "agis_rv")):
        table = {t["row1"]: t["main"] for t in read(out / (name + ".csv"))}
        different = set()
        positive = set()
        far = set()
        for old in rows:
            r = dict(old)
            j = r["row1"]
            ids = [match[r["source_id" + i]] for i in "12"]
            if era == "AGIS":
                for num, star in zip("12", ids, strict=True):
                    for key, v in agis[star].items():
                        if key != "source_id" and key + num in r:
                            r[key + num] = v
            a, b = [alt.star(r, num) for num in (1, 2)]
            t = (a[0] - b[0]) ** 2 - 25 * (a[1] ** 2 + b[1] ** 2)
            require(t > 0 or t < 0, "parallax boundary")
            if t > 0:
                different.add(j)
            if table[j] not in ("Z", "W"):
                continue
            positive.add(j)
            point = (B(0), B(0))
            if table[j] == "W":
                row = w.pop((era, j))
                point = tuple(B(float.fromhex(row[c])) for c in ("x", "y"))
            d = radius(a, b, point)
            if point[1] != 0:
                item = depth.pop((era, j))
                require(item["exclude0"] == "1", "zero-depth exclusion")
                if item["exclude_pc"] == "1":
                    far.add(j)
            else:
                require(t < 0, "equal parallaxes")
            require(d > pc_mas / 1000 if j in far else d < pc_mas / 1000, "1 pc witness")
            if j == "1765948" and era == "AGIS":
                q_extreme(r, a, b, bands([observation(src[t]) for t in ids]))
        rejected = len(rows) - len(positive)
        print(
            era,
            "no common parallax",
            len(different),
            "still possible",
            sorted(different & positive),
        )
        neq = sum(t["era"] == era for t in read(out / "depth.csv"))
        print(
            "rejected: unrestricted, at most 1 pc, equal parallaxes",
            rejected,
            rejected + len(far),
            rejected + neq,
        )
    require(not depth and not w, "unused witnesses")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    main(a.data, a.out)
