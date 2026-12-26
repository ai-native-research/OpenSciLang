#!/usr/bin/env python3
"""Timing constraints for the original IOP Table 1, using exact rational arithmetic.

Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Input: local unchanged rnaasae244dt1_mrt.txt. Python 3.9+, standard library.
No MESA or third-party code is imported. This is a feasibility test, not an
evolution calculation. Line numbers count 22 header lines.
"""
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import argparse

DIGEST = "998525b4f4ecf7379e47b2221218401a723becc58cffe3da867ca29e16c1b64f"
HALF = F(1, 2)
LO, HI = F(4, 5), F(6, 5)
NORMAL = (LO, HI)
ONCE = (LO / 2, HI / 2)
TWICE = (LO / 4, HI / 4)
TOL = F(499999, 10**6)
LICENSE = "dainuofei | OpenAI Codex (GPT-6) | CC BY 4.0"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    raw = path.read_bytes()
    check(sha256(raw).hexdigest() == DIGEST, "different Table 1 bytes")
    groups = defaultdict(list)
    age, unit = {}, {}
    for i, line in enumerate(raw.splitlines()[22:], 23):
        value = Decimal(line[5:17].decode("ascii").replace("D", "E"))
        age[i] = F(value)
        unit[i] = F(10)**value.as_tuple().exponent
        groups[line[:4].decode("ascii").strip()].append(i)
    return groups, age, unit


def box(t, u, e):
    return t-e*u, t+e*u


def ratio_range(a, b, c):
    """Outer range of (z-y)/(y-x) from three ordered age bins."""
    check(b[1] > a[0] and c[1] > b[0], "no possible forward step")
    low = max(F(0), c[0]-b[1]) / (b[1]-a[0])
    high = (c[1]-b[0]) / (b[0]-a[1]) if b[0] > a[1] else None
    return low, high


def possible(r, band):
    return r[0] <= band[1] and (r[1] is None or r[1] >= band[0])


def ordinary(r):
    # Even with unbounded halvings, a gap between successive bands is real.
    check(r[0] > 0, "positive lower bound needed")
    k = 0
    answers = []
    while r[0]*2**k <= HI:
        if possible(r, (LO/2**k, HI/2**k)):
            answers.append(k)
        k += 1
    return answers


def hull(points):
    """Counterclockwise convex hull, including degenerate segments and points."""
    pts = sorted(set(points))
    if len(pts) <= 2:
        return pts

    def chain(seq):
        out = []
        for x, y in seq:
            while len(out) >= 2:
                a, b = out[-2]
                c, d = out[-1]
                if (c-a)*(y-b) > (d-b)*(x-a):
                    break
                out.pop()
            out.append((x, y))
        return out

    return chain(pts)[:-1] + chain(reversed(pts))[:-1]


def section(poly, x):
    """Vertical section of a closed convex polygon at a given age."""
    result = [v for t, v in poly if t == x]
    for (a, u), (b, v) in zip(poly, poly[1:]+poly[:1]):
        if a < x < b or b < x < a:
            result.append(u + (x-a)*(v-u)/(b-a))
    return result


def clip(poly, left, right):
    points = [(t, d) for t, d in poly if left <= t <= right]
    for edge in (left, right):
        points.extend((edge, d) for d in section(poly, edge))
    return hull(points)


def feasible(rows, boxes, rule, targets=None):
    """Forward reachable polygons (t_i, d_i), then a verified rational path."""
    a, b = (boxes[i] for i in rows[:2])
    check(a[1] < b[0], "strictly ordered first two bins required")
    polygons = [hull((t, t-s) for s in a for t in b)]
    for i, j in zip(rows[1:-1], rows[2:]):
        lo, hi = rule[i]
        check(0 < lo <= hi, "bad chosen band")
        # For each old (t,d), new d' is in [lo*d,hi*d]. All these constraints
        # are linear. Map (t,d,d') to (t+d',d'), then clip to the new age bin.
        new = hull((t+r*d, r*d) for t, d in polygons[-1] for r in {lo, hi})
        poly = clip(new, *boxes[j])
        check(poly, "empty reachable polygon at line "+str(j))
        polygons.append(poly)

    # One vertex is enough. Work backwards, keeping denominators small when
    # possible. The checks below do not depend on the polygon construction.
    t, d = min(polygons[-1], key=lambda pair: sum(x.denominator for x in pair))
    if targets is not None:
        x = [p[0] for p in polygons[-1]]
        t = min(max(targets[rows[-1]], min(x)), max(x))
        values = section(polygons[-1], t)
        d = min(max(t-targets[rows[-2]], min(values)), max(values))
    answer = {rows[-1]: t}
    for prev, i, poly in zip(reversed(rows[:-2]), reversed(rows[1:-1]), reversed(polygons[:-1])):
        t -= d
        answer[i] = t
        candidates = section(poly, t)
        check(candidates, ("missing section", i))
        lo, hi = rule[i]
        lower = max(min(candidates), d/hi)
        upper = min(max(candidates), d/lo)
        check(lower <= upper, ("backtracking", i))
        d = min((lower, upper), key=lambda v: v.denominator)
        if targets is not None:
            d = min(max(t-targets[prev], lower), upper)
    answer[rows[0]] = t-d
    check(set(answer) == set(rows), "coverage")
    for i in rows:
        check(boxes[i][0] <= answer[i] <= boxes[i][1], ("outside bin", i))
    for a, b, c in zip(rows, rows[1:], rows[2:]):
        x, y = answer[b]-answer[a], answer[c]-answer[b]
        lo, hi = rule[b]
        check(0 < lo*x <= y <= hi*x, ("bad durations", a, b, c))
    return answer


def report(groups, age, unit):
    counts = Counter()
    forced = {}
    boxes = {i: box(age[i], unit[i], HALF) for i in age}
    boxes[23] = (age[23]-unit[23]/20, age[23]+unit[23]/2)
    for track, ids in groups.items():
        lines = [i for i in ids if i != 625]
        for a, b, c in zip(lines, lines[1:], lines[2:]):
            r = ratio_range(boxes[a], boxes[b], boxes[c])
            choices = tuple(k for k, band in enumerate((NORMAL, ONCE, TWICE))
                            if possible(r, band))
            counts[choices] += 1
            if 0 not in choices:
                forced[b] = choices
                check(ordinary(r) == list(choices), ("extra halvings", b))
                print("exception to no-halving band", a, b, c,
                      *(f"{float(x):.12f}" for x in r), choices)
    print("pointwise outer tests at half-unit tolerance", sorted(counts.items()))
    check(sum(counts.values()) == 19489 and forced == {
        624: (), 630: (1,), 631: (1,), 8337: (1,), 11105: (1,)}, "control cases")
    return {i: ONCE if i in forced and forced[i] else NORMAL for i in age}


def all_tracks(groups, age, unit, rules, cap=HI, fixed=True, normalized=True):
    # Choose no halving wherever locally allowed. The large step is f times
    # its predecessor. Use f/5 for 624->626 and four equal steps thereafter.
    rules = {i: (a, cap*b/HI) for i,(a,b) in rules.items()}
    rules[624] = (LO/5, LO/5 if fixed else cap/5)
    for i in range(626, 630):
        rules[i] = (F(1),)*2
    pad = TOL if cap == HI else F("0.499999999999")
    boxes = {i: box(age[i], unit[i], pad) for i in age}
    # At 1.000000D+05 the lower neighbor is only 0.01 yr away.
    if normalized:
        boxes[23] = (age[23]-pad*unit[23]/10, age[23]+pad*unit[23])
    tested = 0
    for track, ids in groups.items():
        lines = [i for i in ids if i != 625]
        t = feasible(lines, boxes, rules)
        tested += len(lines)-2
        if track == "1.0":
            reprinted = Decimal(format(Decimal(t[23].numerator)/Decimal(t[23].denominator), ".6E"))
            print("row 23", "normalized" if normalized else "symmetric control only",
                  "reprinted", reprinted)
            check(not normalized or reprinted == 100000, "age at decade transition")
        if track == "1.5":
            t[625] = t[630]
            f = (t[625]-t[624])/(t[624]-t[623])
            check(LO <= f <= (LO if fixed else cap), "large step")
            print("large-step multiplier", f"{float(f):.15f}")
            check(t[625]-t[624] == 5*(t[626]-t[624]), "same end age")
        minimum = min(t[j]-t[i] for i, j in zip(lines, lines[1:]))
        check(all(abs(t[i]-age[i]) < HALF*unit[i] for i in ids), "strict bins")
        print("joint", track, "states", len(t), "ratios on main path", len(lines)-2,
              "min dt [yr]", f"{float(minimum):.7f}")
    expected = 19489 if len(groups) == 10 else 794 if "1.5" in groups else 545
    check(tested == expected, "joint coverage")


def tight_cap(groups, age, unit, rules):
    # A necessary chord inequality for arbitrary positive, growth-limited
    # steps. No assumed zero point before the first printed row.
    for normalized, fixed, digits, i, j, k in (
            (False,False,1199999998254481,570,580,621),
            (True,False,1199999998333517,23,30,64),
            (True,True,1199999998751378,570,580,630)):
        a = age[i]-unit[i]/(20 if i == 23 and normalized else 2)
        b = age[j]+unit[j]/2
        lower = F(digits, 10**15)
        upper = F(digits+1, 10**15)
        # Adjacent slopes on x_i=c**i do not increase. Bound a late age by
        # extrapolating the first secant, using low then high age endpoints.
        if fixed:
            # T630 = T624 + 0.8*(T624-T623) for this additional hypothesis.
            num = lower**54-1 + LO*(lower**54-lower**53)
        else:
            num = lower**(k-i)-1
        late_max = a+(b-a)*num/(lower**(j-i)-1)
        gap = age[k]-unit[k]/2-late_max
        check(gap > 0, "lower bracket")
        print("infeasible cap", f"{digits/10**15:.15f}", "normalized", normalized,
              "fixed f", fixed, "rows", i,j,k, "shortfall [yr]", f"{float(gap):.12g}")
        # All ten tracks were tested in the first case. Only row 23 needs
        # a new witness for normalized printing. For fixed f only the 1.5
        # track changes. Previously verified ceilings are both smaller.
        subset = ({"1.5": groups["1.5"]} if fixed else
                  {"1.0": groups["1.0"]} if normalized else groups)
        all_tracks(subset, age, unit, rules, upper, fixed, normalized)
        print("feasible cap", f"{(digits+1)/10**15:.15f}", "normalized", normalized,
              "fixed f", fixed)

def where_inserted(groups, age, unit, rules, table_mass):
    # Replace 629->630 by 629->625->630, completely freeing 625's age.
    # For each ratio select all band possibilities using successively tightened
    # OUTER bounds. Exclude branches only with strict disjoint inequalities.
    rows = [i for i in groups["1.5"] if i != 625]
    rows.insert(rows.index(630), 625)
    for e in (HALF, F(1)):
        boxes = {i: box(age[i], unit[i], e) for i in rows}
        def interval(i, j):
            return boxes[j][0]-boxes[i][1], boxes[j][1]-boxes[i][0]
        u, v, z = interval(628, 629), interval(629, 630), interval(630, 631)
        # x=629->625, y=625->630. x+y=v, y<=HI*x, z<=HI*y.
        x = (v[0]/(1+HI), v[1]-z[0]/HI)
        cand1 = ordinary((x[0]/u[1], x[1]/u[0]))
        check(cand1 == [1], "629->625 band")
        xmax = min(x[1], u[1]*HI/2)
        cand2 = ordinary((v[0]/xmax-1, HI))
        cand3 = ordinary((z[0]/(v[1]-x[0]), HI))
        check(cand2 == cand3 == [0], "next two bands")
        r, b, s = boxes[629], boxes[630], boxes[631]
        earliest = b[0]-(s[1]-b[0])/LO       # z >= LO*y
        latest = (b[1]+LO*r[1])/(1+LO)        # y >= LO*x
        print("insertion e", e, "halvings", cand1, cand2, cand3, "bounds [yr]",
              earliest, latest, f"{float(earliest):.6f}", f"{float(latest):.6f}")
        if e != HALF:
            continue
        dm = {i:F(table_mass[i]) for i in (629,625,630,631)}
        first = (dm[625]-dm[630]+1)/(dm[629]-dm[625]-1)/LO
        second = (dm[630]-dm[631]-1)/(dm[625]-dm[630]+1)*LO/(1+LO)*v[0]/z[1]
        print("rate ratio upper, lower",first,second,
              f"{float(first):.12f}",f"{float(second):.12f}")
        selected = rules.copy()
        # Permit an exceptional step at 624. This controls only timing, and
        # avoids silently assuming a regular step across the .16 ratio.
        selected[624] = (F(4, 25),)*2
        selected.update({629: ONCE, 625: NORMAL, 630: NORMAL})
        for fixed in (earliest, latest, (earliest+latest)/2):
            pad = TOL if earliest < fixed < latest else HALF
            bounds = {i: box(age[i], unit[i], pad) for i in rows}
            bounds[625] = (fixed, fixed)
            feasible(rows, bounds, selected)
            print("verified 797 ages at", fixed, "other bins", pad)


def main(table):
    print(LICENSE)
    groups, age, unit = read(table)
    print("Table 1 SHA-256", DIGEST)
    check([i for i in age if age[i] == 10**6*unit[i]] == [23], "decade change")
    x = Decimal("99999.9500001")
    check(Decimal(format(x, ".6E")) != age[23], "symmetric lower trial")
    print("row 23 negative control", x, "at 7 significant figures", format(x, ".6E"),
          "normalized lower edge [yr]", age[23]-unit[23]/20)
    rules = report(groups, age, unit)
    all_tracks(groups, age, unit, rules)
    mass = {i: F(line.split()[5].decode("ascii"))*10**6 for i,line in
            enumerate(table.read_bytes().splitlines(),1) if i in (625,629,630,631)}
    where_inserted(groups, age, unit, rules, mass)
    tight_cap(groups, age, unit, rules)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", type=Path)
    main(parser.parse_args().table)
