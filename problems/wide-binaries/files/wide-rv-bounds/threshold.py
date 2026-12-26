"""A pair requiring nonzero depth, selected after seeing the data.
Bisection with certified endpoints, and a near-depth witness. CC BY 4.0,
dainuofei with OpenAI Codex (GPT-6). Use --audit for the second calculation.
"""

import argparse
from pathlib import Path

import obtain as o

GRID = 1024


def target(out):
    rows = [r for r in o.read(out / "depth.csv") if r["n4"] == "2" and r["era"] == "AGIS"]
    o.check(len(rows) == 1 and rows[0]["exclude14"] == "1", "target")
    return rows[0]["row1"]


def first(data, out, bits):
    from collections import Counter

    from catalogue import load, update
    from model import (
        A,
        State,
        Updated,
        certify_cartesian,
        limits,
        m,
        search,
        split,
        stars,
    )
    from run import coordinates, write

    m.constants(bits)
    j = target(out)
    dat, _, _, _, astro = load(data)
    row = update(next(r for r in o.sample()[0] if r["row1"] == j), astro)
    a = Updated(row)
    obs = tuple(dat[row["source_id" + i]].main for i in "12")
    d = limits(a)
    o.check(all(abs(v) + 3 * s + A(1) / 2 + d / 2 < 50 for v, s in obs), "mean bound")
    o.check(search.Decision(a, 5, 11, 50, depth=14).run() is None, "depth floor")

    def record(mode, state, reg, lo, hi, boxes):
        o.check(state.fits(a, reg), "bound witness")
        certify_cartesian(a, row, state, reg)
        x, y = state.point[:2]
        p, q, _, _ = a.parameters(x, y)
        D = 2 * a.yfac * y / (p + q)
        r = m.D0 * a.sh * (1 / p + 1 / q) * (1 + D * D).sqrt()
        if mode == "depth":
            o.check(14 < abs(D) < 15, "depth bracket")
        return dict(
            row1=j, mode=mode, low=lo, high=hi, boxes=boxes, depth=D, r_au=r, **coordinates(state.point)
        )

    t = search.Decision(a, 5, 11, 50, depth=15).run()
    rows = [record("depth", State(a, t), stars(obs), 14, 15, 0)]
    for mode in ("k", "b"):

        def region(n, mode=mode):
            x = A(n) / GRID
            return stars(obs, x, 0) if mode == "k" else stars(obs, 0, x)

        stats = Counter()
        # Even if a lower trial lies on the boundary, only exclusion advances it.
        low, high = 0, 2 * GRID
        o.check(split(a, region(low), stats) is None, "point velocities")
        state = split(a, region(high), stats)
        o.check(state is not None, "starting upper bound")
        while high - low > 1:
            mid = (low + high) // 2
            pt = split(a, region(mid), stats)
            if pt is None:
                low = mid
            else:
                high, state = mid, pt
        rows.append(record(mode, state, region(high), low / GRID, high / GRID, stats["boxes"]))
    # Store bisection endpoints as exact binary fractions.
    for r in rows:
        r["low"], r["high"] = str(r["low"]), str(r["high"])
    write(out, "boundary", rows)
    print(j, [(r["mode"], r["low"], r["high"]) for r in rows])


def second(data, out):
    from audit import (
        B,
        alt,
        bands,
        checked_ids,
        loose,
        observation,
        proves_possible,
        rebuild,
        trial,
    )

    j = target(out)
    rows = alt.read("sample")
    src, mapped = checked_ids(data, rows)
    r = next(t for t in rows if t["row1"] == j)
    agis = o.unique(o.read(data / "agis.csv"))
    js = [mapped[r["source_id" + i]] for i in "12"]
    obs = tuple(observation(src[t]) for t in js)
    for i, t in zip("12", js):
        for key, val in agis[t].items():
            if key != "source_id" and key + i in r:
                r[key + i] = val
    a, b = alt.star(r, 1), alt.star(r, 2)
    d = loose(r, a, b)
    o.check(all(abs(v) + 3 * s + B(1) / 2 + d / 2 < 50 for v, s in obs), "mean bound")
    boxes = 0
    for spec in o.read(out / "boundary.csv"):
        mode = spec["mode"]
        l, u = B(float(spec["low"])), B(float(spec["high"]))
        t = tuple(B(float.fromhex(spec[k])) for k in ("x", "y", "b1", "c1", "b2", "c2", "f1", "f2"))
        st = rebuild(r, t, (a, b))
        if mode == "depth":
            o.check(l == 14 and u == 15, "depth")
            boxes += alt.verify(r, 5, 11, 50, 14)
            z = bands(obs)
            err = (a[1] ** 2 + b[1] ** 2).sqrt()
            move = t[1] - (a[0] - b[0]) / err
            p = a[0] + a[1] * (b[1] * t[0] + a[1] * move) / err
            q = b[0] + b[1] * (a[1] * t[0] - b[1] * move) / err
            x = alt.plus(alt.scaled(b[2], 1 / q), a[2], -1 / p)
            D = alt.dot(x, alt.normal(st[2])) / alt.dot(x, alt.normal(st[1]))
            o.check(l < abs(D) < u, "second depth")
        else:
            o.check(mode in ("k", "b") and u - l == B(1) / GRID, "grid")
            region = lambda h, mode=mode: bands(obs, h, 0) if mode == "k" else bands(obs, 0, h)
            boxes += trial(r, a, b, region(l))
            z = region(u)
        o.check(proves_possible(st, z), ("second proof", mode))
    print(j, "verified three brackets, boxes", boxes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--bits", type=int, default=192)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.audit:
        second(args.data, args.out)
    else:
        first(args.data, args.out, args.bits)
