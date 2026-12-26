"""Post hoc DR3/DR4 coverage and paired centre/width replacements.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
Only --fetch may issue a new TAP request. Requires the original nine caches.
"""

import argparse
import sys
from collections import Counter
from contextlib import redirect_stdout
from pathlib import Path

import obtain
from catalogue import load, update, value
from model import Evaluate, gap, m, need, search, stars
from run import NO, coordinates, write

EXTRA_SHA = "98f493d5dc5187927107b169d4d295754b5c5ba4cf0ce67a082cbf58d2bb9baf"


def supplement(data, fetch):
    _, all_stars = obtain.sample()
    first = obtain.unique(obtain.read(data / "dr3.csv"))
    extra = set(all_stars) - first.keys()
    need(len(extra) == 3910, "supplement")
    folder = data / "extra"
    f = folder / "dr3.csv"
    if fetch:
        folder.mkdir(exist_ok=True)
        with redirect_stdout(sys.stderr):
            obtain.request(folder, "dr3", extra, None)
    need(obtain.digest(f) == EXTRA_SHA, "supplement cache")
    other = obtain.unique(obtain.read(f))
    need(set(other) == extra, "DR3 coverage")
    return {j: value(r, "radial_velocity") for j, r in {**first, **other}.items()}


def mix(centres, widths, mask):
    return tuple(
        (c[0], w[1]) if both else None for c, w, both in zip(centres, widths, mask, strict=True)
    )


def compare(E, u, v, mask, reference, witnesses, tag, j):
    # Keep each original sample pair. Drop a constraint only for an unavailable
    # measurement OR a deliberate restriction to stars measured in BOTH releases.
    q = {"all3": u, "all4": v}
    for a, x in enumerate((u, v), 3):
        for b, y in enumerate((u, v), 3):
            q[f"c{a}{b}"] = mix(x, y, mask)
    result = {}
    labels = []
    for name, obs in q.items():
        r = stars(obs)
        label, state = E.run(r)
        labels.append(label)
        if label == "W":
            witnesses.append(dict(era=tag, row1=j, model=name, **coordinates(state.point)))
        result[name] = int(label in NO)
        if name in ("all3", "all4"):
            g = gap(r)
            need(g > E.dmax or g < E.dmax, "ambiguous global test")
            result["excess" + name[-1]] = int(g > E.dmax)
    for a in ("3", "4"):
        need(result["c" + a + a] <= result["all" + a], "nested mask")
        if sum(mask) == sum(t is not None for t in q["all" + a]):
            need(result["c" + a + a] == result["all" + a], "equal masks")
        need(result["excess" + a] <= result["all" + a], "necessary condition")
    for name, key in (("all3", "dr3"), ("all4", "main")):
        if reference.get(key):
            need(result[name] == int(reference[key] in NO), "locked result")
    result["proof"] = "".join(labels)
    return result


def summarize(rows):
    for tag in ("EDR3", "AGIS"):
        r = [v for v in rows if v["era"] == tag]
        need(len(r) == 4762, "full cohort")
        print(
            tag,
            "stars with speeds in DR3, DR4, both",
            *(sum(v[k] for v in r) for k in ("n3", "n4", "shared")),
        )
        print("n3 n4 pairs excess3 excess4 all3 all4")
        for i in range(3):
            for j in range(3):
                group = [v for v in r if v["n3"] == i and v["n4"] == j]
                print(
                    i,
                    j,
                    len(group),
                    *(sum(v[k] for v in group) for k in ("excess3", "excess4", "all3", "all4")),
                )
        print("before after both lost added before_total after_total")
        for a, b in (
            ("all3", "all4"),
            ("all3", "c33"),
            ("c33", "c44"),
            ("c44", "all4"),
            ("c33", "c43"),
            ("c43", "c44"),
            ("c33", "c34"),
            ("c34", "c44"),
        ):
            x, y = ({v["row1"] for v in r if v[k]} for k in (a, b))
            print(a, b, len(x & y), len(x - y), len(y - x), len(x), len(y))
        hist = Counter("".join(str(v[k]) for k in ("c33", "c43", "c34", "c44")) for v in r)
        print("common stars, pattern c33 c43 c34 c44", *sorted(hist.items()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--bits", type=int, default=192)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    m.constants(args.bits)
    data, past, _, _, basic = load(args.data)
    dr3 = supplement(args.data, args.fetch)
    refs = [
        obtain.unique(obtain.read(args.out / (f + ".csv")), "row1")
        for f in ("decisions", "agis_rv")
    ]
    rows, witnesses = [], []
    stats = Counter()
    for r, old in m.data():
        j = r["row1"]
        ids = [r["source_id" + i] for i in "12"]
        u, v = tuple(dr3[k] for k in ids), tuple(data[k].main for k in ids)
        mask = tuple(x is not None and y is not None for x, y in zip(u, v, strict=True))
        n3, n4 = (sum(t is not None for t in row) for row in (u, v))
        for h, tag in enumerate(("EDR3", "AGIS")):
            E = (
                Evaluate(update(r, basic), None, None, stats, agis=True)
                if h
                else Evaluate(r, old, past[j], stats)
            )
            if j == "445339" and not h:
                need(n4 == 0 and not E.no[None], "depth diagnostic")
                need(
                    search.Decision(E.a, 5, 11, cap=100000).run() is None, "high mean diagnostic"
                )
                print("445339 EDR3 fails even with mean speed cap 100000")
            res = compare(E, u, v, mask, refs[h][j], witnesses, tag, j)
            rows.append(dict(row1=j, era=tag, n3=n3, n4=n4, shared=sum(mask), **res))
    write(args.out, "coverage", rows)
    write(args.out, "coverage_states", witnesses)
    summarize(rows)


if __name__ == "__main__":
    main()
