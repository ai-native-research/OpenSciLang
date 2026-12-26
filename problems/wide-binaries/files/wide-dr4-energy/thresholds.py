"""Post hoc inflation test for the same 4,762 pairs. CC BY 4.0, dainuofei
with OpenAI Codex (GPT-6). See methods.md section 6. Without positional
arguments this only reconstructs the ordering and counts, not the physics.
"""

import argparse
import math
from fractions import Fraction
from pathlib import Path

import cases as c

BASE = 10**6
TOP = 8 * BASE // 5
VERSIONS = {"EDR3": (0, "e"), "AGIS": (63, "a")}


def check(valid, reason):
    if not valid:
        raise ArithmeticError(reason)


def changes():
    """The two endpoints already tested in energy.py suffice to select events."""
    keys = set()
    all_rows = c.read(c.HERE / "results.csv")
    check(len(all_rows) == len({r["row1"] for r in all_rows}) == 4762, "members")
    pairs = c.read(c.HERE.parent / "wide-high-acc" / "pairs.csv")
    check(
        {r["row1"] for r in pairs} == {r["row1"] for r in all_rows}
        and len(pairs) == 4762
        and len({r[k] for r in pairs for k in ("source_id1", "source_id2")}) == 9524,
        "pairs must have distinct sources",
    )
    for release, (j, prefix) in VERSIONS.items():
        end = c.NAMES.index(prefix + "_f160")
        before, after = 0, 0
        for row in all_rows:
            s = row["states"]
            check(len(s) == len(c.NAMES) and not (set(s) - set("NZW")), "codes")
            left, right = (s[k] == "N" for k in (j, end))
            check(left >= right, "monotonicity")
            before += left
            after += right
            if left != right:
                keys.add((release, row["row1"]))
        check((before, after) == ((35, 23) if j == 0 else (50, 32)), release)
    check(len(keys) == len({i for _, i in keys}) == 30, "shared event")
    return keys


def read_events(folder):
    records = c.read(folder / "thresholds.csv")
    keys = changes()
    previous = BASE
    for r in records:
        keys.remove((r["release"], r["row1"]))
        for field in ("coarse", "lo", "hi"):
            r[field] = int(r[field])
        check(previous < r["coarse"] <= r["lo"] < r["hi"] < TOP, "ambiguous order")
        check(r["hi"] - r["lo"] == 2 and r["lo"] - r["coarse"] <= 400, "width")
        previous = r["hi"]
        point = tuple(float.fromhex(r[k]) for k in c.POINT)
        check(all(math.isfinite(u) for u in point), "nonfinite point")
    check(not keys, "missing event")
    return records


def endpoints(events):
    remaining = {"EDR3": 35, "AGIS": 50}
    net = [15]
    for r in events:
        remaining[r["release"]] -= 1
        net.append(remaining["AGIS"] - remaining["EDR3"])
    check((min(net), max(net)) == (9, 17), "common scale")
    print("Net, common scale, initial then after each crossing:", net)

    def group(name):
        return [r for r in events if r["release"] == name]

    a, e = group("AGIS"), group("EDR3")
    print("EDR3 fixed, AGIS 15th & 16th:", [(r["row1"], r["lo"], r["hi"]) for r in a[14:16]])
    for side in ("coarse", "lo"):
        for reverse in (0, 1):
            ratios = [
                (Fraction(r[side], s["hi"]), Fraction(r["hi"], s[side]))
                for r, s in zip(a[14 + reverse :], e[: 4 - reverse], strict=True)
            ]
            lo, hi = ratios[0]
            check(hi < min(x for x, _ in ratios[1:]), "which pair of crossings?")
            print(
                "net <=",
                -reverse,
                side,
                "ratio infimum between",
                lo,
                "and",
                hi,
                "or approximately",
                float(lo),
                float(hi),
            )
    # The changing pairs have disjoint keys across the releases. No star is
    # repeated across pairs in P. Assign endpoints pair by pair.
    possible = {15}
    for r in events:
        step = 1 if r["release"] == "EDR3" else -1
        possible |= {x + step for x in possible}
    check(possible == set(range(-3, 28)), "pair-specific")
    print("Net, pair-specific, all integers:", min(possible), "to", max(possible))


def test_margin(e, solver, lower, record, pt):
    """Every rectangle containing a positive point must survive both exclusions."""
    p = solver.a
    x, y = pt[:2]
    cost, depth, factor = p.witness(pt, 50)
    check(cost < 25 and factor < e.A(11) / 10, record["row1"])
    # The same physical state at lo is outside the total budget.
    adjusted = tuple(u * record["hi"] / record["lo"] if j < 6 else u for j, u in enumerate(pt))
    c2, d2, m2 = lower.witness(adjusted, 50)
    check(
        c2 > 25 and abs(d2 - depth) < e.A("1e-39") and abs(m2 - factor) < e.A("1e-39"),
        "coordinate scaling",
    )
    a, b, _, v = e.search.velocity(p, x, y)
    n, _ = solver.guess(x, y, 25 - x * x - (y - p.d0) ** 2, a, b, v)
    axes = [(i, j) for i in (-1.0, 0.0, 1.0) for j in (-1.0, 0.0, 1.0) if i or j]
    for step in (e.A(0), e.A("1e-7")):
        z, w = (x - step).union(x + step), (y - step).union(y + step)
        spare = (25 - z.abs_lower() ** 2 - (w - p.d0).abs_lower() ** 2).upper()
        depmin = p.yfac * w.abs_lower() / (p.p0 + p.px * z + p.pm * w).upper()
        for direction in [n, *axes]:
            check(not solver.exclude(z, w, spare, depmin, direction), "rejected positive box")


def primary(events, archive, bits):
    import energy as e
    from centered import Tight

    e.m.constants(bits)
    groups, _ = e.load_inputs(archive)
    source = {info["row1"]: (row, data) for row, _, data, info, *_ in groups}
    visited = []
    for r in events:
        mask = VERSIONS[r["release"]][0]
        columns = e.columns(*source[r["row1"]], c.CASES[mask])
        pair = e.Joint(columns, 5, e.A(r["lo"]) / BASE)
        solver = Tight(pair, 5, 11, 50, None, stop=50000)
        solver.run()  # Any unfinished box raises an error.
        visited.append(solver.stats["visited"])
        upper = e.Joint(columns, 5, e.A(r["hi"]) / BASE)
        pt = tuple(e.real(float.fromhex(r[k])) for k in c.POINT)
        test_margin(e, Tight(upper, 5, 11, 50, None), pair, r, pt)
    print(
        bits,
        "bits. Lower endpoints and upper witnesses verified:",
        len(events),
        "boxes:",
        sum(visited),
        "peak:",
        max(visited),
    )


def secondary(events, archive):
    import independent as iv

    samples, digest = iv.inputs(archive)
    metric = {r["metric"]: r["value"] for r in c.read(c.HERE / "checks.csv")}
    check(metric["link_digest"] == digest, "cross-match")
    source = {info["row1"]: (old, new) for old, new, info, _ in samples}
    visits = []
    for r in events:
        inputs = source[r["row1"]]
        mask = VERSIONS[r["release"]][0]
        skies = tuple(iv.Sky(s) for s in inputs[int(mask != 0)])
        for field in ("coarse", "hi"):
            model = c.Case("threshold", mask, numerator=r[field] ** 2, denominator=BASE**2)
            stars = tuple(iv.Source(j, inputs, skies[j], model, None) for j in range(2))
            if field == "coarse":
                visits.append(iv.exclusion(stars, model))
            else:
                pt = tuple(iv.exact(float.fromhex(r[k])) for k in c.POINT)
                iv.ensure_point(iv.positive(stars, pt, 50), model, pt)
    print(
        "Coarse lower endpoints and upper witnesses verified:",
        len(events),
        "boxes:",
        sum(visits),
        "peak:",
        max(visits),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path, nargs="?")
    p.add_argument("--table", type=Path, default=c.HERE)
    p.add_argument("--second", action="store_true")
    p.add_argument("--bits", type=int, default=224, choices=(192, 224, 256))
    args = p.parse_args()
    records = read_events(args.table)
    endpoints(records)
    if args.second:
        if args.archive is None or args.bits != 224:
            p.error("--second requires archive and uses 224 bits")
        secondary(records, args.archive)
    elif args.archive is not None:
        primary(records, args.archive, args.bits)


if __name__ == "__main__":
    main()
