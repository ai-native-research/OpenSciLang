"""Second proof of the full coverage comparisons, using audit.py.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
from collections import Counter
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
    loose,
    observation,
    pc_mas,
    proves_possible,
    read,
    reader,
    require,
    trial,
)


def excess(r, a, b, limits):
    """Test the specified global threshold (mass evaluated at the bright endpoints)."""
    if None in limits:
        return False
    _, _, _, s, c = axes(a, b)
    dist = mass = proj = B(0)
    for i, (p, e, _, mu, _, _, light) in enumerate((a, b), 1):
        dist += pc_mas * s / (p + 5 * e)
        mass += light(p - 5 * e, B(5))
        err = sum(B(float(r[q + str(i)])) ** 2 for q in ("pmra_error", "pmdec_error")).sqrt()
        proj += s * k * (dot(mu, mu).sqrt() + 5 * err) / (p - 5 * e)
    d = ((B(22) / 10 * grav * mass / dist).sqrt() + proj) / c
    x, y = both(limits)
    g = B(0).max(x).max(-y)
    require(g > d or g < d, "threshold")
    return g > d


def tests(x, y):
    """Rebuild intervals starting from the available side(s) separately."""
    out = {"all3": bands(x), "all4": bands(y)}
    for name, center, width in (("c33", x, x), ("c34", x, y), ("c43", y, x), ("c44", y, y)):
        limits = []
        for i in range(2):
            if x[i] is None or y[i] is None:
                limits.append(None)
            else:
                v = center[i][0]
                h = width[i][1] * 3 + B(1) / 2
                limits.append((v - h, v + h))
        out[name] = tuple(limits)
    return out


def verify(data, out):
    rows = alt.read("sample")
    src, mapping = checked_ids(data, rows)
    old = read(data / "extra" / "dr3.csv") + read(data / "dr3.csv")
    rv = {t["source_id"]: observation(t) for t in old}
    require(len(old) == len(rv) == 9524, "unique DR3 keys")
    agis = {t["source_id"]: t for t in read(data / "agis.csv")}
    records = read(out / "coverage.csv")
    flags = {(t["era"], t["row1"]): t for t in records}
    require(len(records) == len(flags) == 9524, "pairs")
    states = read(out / "coverage_states.csv")
    witness = {(t["era"], t["row1"], t["model"]): t for t in states}
    require(len(states) == len(witness), "unique witnesses")
    counts = Counter()
    for era in ("EDR3", "AGIS"):
        for row in rows:
            r = dict(row)
            j = r["row1"]
            record = flags.pop((era, j))
            ids = [r["source_id" + i] for i in "12"]
            x = [rv[i] for i in ids]
            y = [observation(src[mapping[i]]) for i in ids]
            if era == "AGIS":
                for num in "12":
                    for key, val in agis[mapping[r["source_id" + num]]].items():
                        if key != "source_id" and key + num in r:
                            r[key + num] = val
            if j == "445339" and era == "EDR3":
                alt.verify(r, 5, 11, 100000, None)
            a, b = [alt.star(r, idx) for idx in (1, 2)]
            constraints = tests(x, y)
            for col, name in (("n3", "all3"), ("n4", "all4"), ("shared", "c34")):
                require(
                    int(record[col]) == sum(z is not None for z in constraints[name]), (j, col)
                )
            for suffix in "34":
                require(
                    int(record["excess" + suffix])
                    == excess(r, a, b, constraints["all" + suffix]),
                    (j, "global", suffix),
                )
            state_for = reader(r, a, b, witness, era, j)
            dmax = loose(r, a, b)
            done = set()
            for (name, d), code in zip(constraints.items(), record["proof"], strict=True):
                counts[code] += 1
                fail = code in "FMSD"
                require(int(record[name]) == fail, (j, name, "flag"))
                if code in "ZW":
                    st = state_for(name, code == "Z")
                    require(proves_possible(st, d), (era, j, name, "witness"))
                elif code == "D":
                    l, u = both(d)
                    require(l > dmax or u < -dmax, (j, name, "difference"))
                elif code in "FM":
                    cap = None
                    if code == "M":
                        lim = min(max(abs(t).upper() for t in v) + dmax / 2 for v in d if v)
                        cap = next(t for t in (50, 100, 500, 1000) if lim <= t)
                    if cap not in done:
                        alt.verify(r, 5, 11, cap, None)
                        done.add(cap)
                elif code == "S":
                    counts["boxes"] += trial(r, a, b, d)
                else:
                    raise ValueError(code)
        print(era, "cumulative", dict(counts), flush=True)
    require(not witness and not flags, "unused data")
    print("Confirmed all", sum(counts[c] for c in "ZWDFMS"), "coverage decisions")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    verify(args.data, args.out)
