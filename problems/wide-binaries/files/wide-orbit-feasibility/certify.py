"""Solve, verify and summarize all 4762 pairs. No network or random numbers.
Original work by dainuofei with OpenAI Codex (GPT-6). CC BY 4.0.
"""

import argparse
import csv
import hashlib
from collections import Counter
from functools import lru_cache
from pathlib import Path

import box
import cartesian
import orbit as m
from orbit import BINS, HERE, A, need, norm
from search import ZERO, Decision

# radius, mass in tenths, maximum absolute mean RV (km/s), maximum |depth|/s
GRID = {
    "r3": (3, 10, 50, None),
    "r3plus": (3, 11, 50, None),
    "r5": (5, 10, 50, None),
    "main": (5, 11, 50, None),
    "r8": (8, 10, 50, None),
    "r8plus": (8, 11, 50, None),
    "same3": (3, 11, 50, 0),
    "same": (5, 11, 50, 0),
    "same8": (8, 11, 50, 0),
    "depth10": (5, 11, 50, 10),
    "depth100": (5, 11, 50, 100),
    "rv0": (5, 11, 0, None),
    "rv100": (5, 11, 100, None),
    "rv500": (5, 11, 500, None),
    "rv1000": (5, 11, 1000, None),
    "free3": (3, 11, None, None),
    "free": (5, 11, None, None),
    "free8": (8, 11, None, None),
}
TIGHT = {205511: 1637, 733730: 729, 771672: 451, 911596: 714}
NAMES = ("x", "y", "b1", "c1", "b2", "c2", "f1", "f2")
FROZEN = "4355065f34b9f12cb8c1f5aaea0f5c4402510dc242609a06ca3d5a8512b895c6"


def fmt(x):
    return format(float(x), ".12g")


def write(out, name, records):
    path = out / (name + ".csv")
    with path.open("x", encoding="ascii", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(records)


def diagnostics():
    need(hashlib.sha256((HERE / "design.md").read_bytes()).hexdigest() == FROZEN, "design")
    path = HERE.parent / "wide-high-acc" / "pair_bounds.csv"
    need(
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "87071cbdd31873700559c1268f1491370978fca6af1132a6fa751c484de79ea4",
        "old bounds",
    )
    with path.open(encoding="ascii") as f:
        return {int(r["row1"]): r for r in csv.DictReader(f)}


def main(out):
    out.mkdir(exist_ok=False, parents=True)
    oldbound = diagnostics()
    rows, examples, depths, corners = [], [], [], []
    results = {k: set() for k in GRID}
    stats = {k: Counter() for k in GRID}
    totals = Counter()
    largest = A(0)
    colmax = A(0)

    def native(pt):
        return cartesian.native(row, pair, pt)

    for row, old in m.data():
        pair = m.Pair(row, old)
        i = pair.i
        totals[pair.bin] += 1
        previous = A(oldbound[i]["u_lower_r5"])
        need(abs(previous**2 - A(11) / 5) > A("1e-8"), "old rounding")
        answer = {
            "row1": i,
            "bin_au": row["bin_au"],
            "above12": old["above12"],
            "above_sqrt2": old["above_sqrt2"],
            "d0": fmt(pair.d0),
            "old_lower": int(previous**2 > A(11) / 5),
            "both_G_ge13": oldbound[i]["both_G_ge13"],
        }

        @lru_cache(None)
        def cart_origin(cap):
            c, w, z = native(ZERO)
            return c, w, *cartesian.check(z, cap)

        for name, (R, F, V, D) in GRID.items():
            job = Decision(pair, R, F, V, D)
            pt = job.run()
            book = stats[name]
            book.update(job.stats)
            book["peak"] = max(book["peak"], job.stats["visited"])
            book["level"] = max(book["level"], job.max_level)
            if pt is None:
                results[name].add(i)
                answer[name] = "N"
                book[pair.bin] += 1
                book["fast"] += int(old["above12"])
                book["tail"] += int(old["above_sqrt2"])
                book["faint"] += int(oldbound[i]["both_G_ge13"])
                continue

            if pt == ZERO:
                answer[name] = "Z"
                cost, maxz, req, d, sep, avg, dif = cart_origin(V)
            else:
                answer[name] = "W"
                cost, maxz, state = native(pt)
                req, d, sep, avg, dif = cartesian.check(state, V)
                exact = [float(v).hex() for v in pt]
                need(
                    all(A(float.fromhex(t)) == u for t, u in zip(exact, pt, strict=True)),
                    "round trip",
                )
                examples.append(
                    {
                        "row1": i,
                        "model": name,
                        **dict(zip(NAMES, exact, strict=True)),
                        "norm2": fmt(cost),
                        "D": fmt(0 if pt[1] == 0 else d),
                        "r_au": fmt(sep),
                        "rv_mean": fmt(avg),
                        "rv2_rv1": fmt(dif),
                        "mass_needed": fmt(req),
                    }
                )
            c0, d0, h0 = pair.witness(pt, V)
            need(
                abs(cost - c0) < A("1e-17")
                and abs(d0 - d) < A("1e-17")
                and abs(h0 - req) < A("1e-17"),
                ("coordinate agreement", i, name),
            )
            need(cost < R**2 and req < job.factor and maxz < R, (i, name, req, cost, maxz))
            if D == 0:
                need(pt[1] == 0 and abs(d) < A("1e-17"), "sky plane")
            elif D is not None:
                need(abs(d) < D, "depth")
            if name == "same":
                largest = largest.max(sep)
            if name == "free8":
                colmax = colmax.max(maxz)
        rows.append(answer)
        if i in TIGHT:
            lower = TIGHT[i]
            no = Decision(pair, 5, 11, 50, lower, stop=200000)
            yes = Decision(pair, 5, 11, 50, lower + 1, stop=200000)
            need(no.run() is None, "depth floor")
            pt = yes.run()
            need(pt is not None, "depth ceiling")
            cost, z, state = native(pt)
            req, d, sep, avg, dif = cartesian.check(state, 50)
            need(cost < 25 and req < A(11) / 10 and lower < abs(d) < lower + 1, "depth witness")
            rmin = (
                m.D0
                * pair.sh
                * (1 / (pair.l.p + 5 * pair.l.e) + 1 / (pair.r.p + 5 * pair.r.e))
                * norm(A(1), A(lower))
            )
            need(rmin > 356000, "separation")
            exact = [float(v).hex() for v in pt]
            need(all(A(float.fromhex(t)) == u for t, u in zip(exact, pt, strict=True)), i)
            depths.append(
                {
                    "row1": i,
                    "D_excluded_through": lower,
                    "D_witness": fmt(d),
                    "r_lower_au": fmt(rmin),
                    "r_witness_au": fmt(sep),
                    "mass_needed": fmt(req),
                    "norm2": fmt(cost),
                    "no_nodes": no.stats["visited"],
                    "yes_nodes": yes.stats["visited"],
                    **dict(zip(NAMES, exact, strict=True)),
                }
            )
        if i in box.OTHER:
            req, d, sep, avg, dif = cartesian.check(box.two_endpoints(pair, A(8)), None)
            need(req < A(11) / 10, ("box", i))
            print(
                "other", i, "mass factor sufficient if greater than", fmt(req), "mean RV", fmt(avg)
            )
        if i == box.LAST:
            for angles in (False, True):
                for which in ("radius", "factor"):
                    k, j, n, z, ceiling, pt = box.extremum(pair, angles, which)
                    req, d, sep, avg, dif = cartesian.check(pt, None)
                    need(abs(z - req) < A("1e-24") and req < ceiling, "extreme")
                    corners.append(
                        {
                            "row1": i,
                            "vary_sky": int(angles),
                            "threshold": which,
                            "lower_integer": k,
                            "decimal_places": j,
                            "nodes": n,
                            "D": fmt(d),
                            "r_au": fmt(sep),
                            "rv_mean": fmt(avg),
                            "rv2_rv1": fmt(dif),
                        }
                    )
    need(totals == {0: 1297, 1: 2308, 2: 1157}, "sample")
    need(results["same"] - results["main"] == set(TIGHT) and largest < 1600, "depth cases")
    need(results["free8"] == {box.LAST, *box.OTHER} and colmax < 8, "extreme cases")
    print("Max separation in equal-parallax construction", fmt(largest), "au")
    print("Max native coordinate for positive free8 rows", fmt(colmax))
    for a, (r, f, v, d) in GRID.items():
        for b, (rr, ff, vv, dd) in GRID.items():
            if (
                r <= rr
                and f <= ff
                and (vv is None or (v is not None and v <= vv))
                and (dd is None or (d is not None and d <= dd))
            ):
                need(results[b] <= results[a], ("nesting", a, b))

    summary = []
    for name, (R, F, V, D) in GRID.items():
        b = stats[name]
        k = len(results[name])
        need(k + b["origin"] + b["found"] == 4762, name)
        summary.append(
            {
                "model": name,
                "radius": R,
                "mass_tenths": F,
                "abs_rv": V,
                "abs_D": D,
                **{k: b[j] for j, k in enumerate(BINS)},
                "total": k,
                "old_above12": b["fast"],
                "old_above_sqrt2": b["tail"],
                "both_G_ge13": b["faint"],
                **{
                    s: b[s]
                    for s in (
                        "origin",
                        "found",
                        "visited",
                        "peak",
                        "level",
                        "budget",
                        "depth",
                        "escape",
                    )
                },
            }
        )
        print(name, k, [b[j] for j in range(3)], "old above sqrt2:", b["tail"])
    for name, table in (
        ("results", rows),
        ("witnesses", examples),
        ("depth", depths),
        ("extreme", corners),
        ("counts", summary),
    ):
        write(out, name, table)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--bits", type=int, default=192)
    args = cli.parse_args()
    m.constants(args.bits)
    main(args.out)
