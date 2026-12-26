#!/usr/bin/env python3
"""Additional, post-comparison test with no wind law. Python 3.9+, CC BY 4.0, dainuofei.
Use exact rational numbers throughout; float only for printing. The hypothesis is
one accepted step between rows, increasing by a factor of at most 6/5 per step.
"""
# Original work by dainuofei with OpenAI Codex (GPT-6).
# https://creativecommons.org/licenses/by/4.0/
import argparse
from fractions import Fraction as F
from pathlib import Path

import audit as a
from compare import get

CAP, HALF, MIC = F(6, 5), F(1, 2), F(1, 10**6)


def age_bin(r, e=HALF):
    """Nearest, normalized seven significant digits. Closed endpoints for bounds."""
    center, unit = F(r.age), F(r.unit)
    # At a decade the predecessor is only one tenth of the new unit away.
    left = unit/10 if center == 10**6*unit else unit
    return center-e*left, center+e*unit


def elapsed(x, y, e=HALF):
    a0, a1 = age_bin(x, e)
    b0, b1 = age_bin(y, e)
    return b0-a1, b1-a0


def loss(x, y):
    return (F(x.mass)-F(y.mass))/MIC


def triples(rows):
    return zip(rows, rows[1:], rows[2:])


def envelope(y, cap):
    """Interpolate segment endpoints with geometrically increasing steps."""
    def segment(i, j):
        f = (y[j]-y[i])*(cap-1)/(cap**(j-i)-1)
        return i, j, f, f*cap**(j-i-1)

    blocks = []
    for end in range(1, len(y)):
        block = segment(end-1, end)
        while blocks and block[2] > cap*blocks[-1][3]:
            block = segment(blocks.pop()[0], end)
        blocks.append(block)
    ages = [y[0]]
    for i, j, step, _ in blocks:
        for _ in range(i, j-1):
            ages.append(ages[-1]+step)
            step *= cap
        ages.append(y[j])
    return ages


def construct(rows, cap=CAP, fixed_age=None, closed=False):
    """Find a trial increasing concave curve in cap**index and verify it exactly.
    An n-step segment has steps f, cap*f, ..., cap**(n-1)*f. Merge adjacent
    segments when the slope increases. A failed trial would NOT prove exclusion.
    """
    margin = HALF if closed else F(499999, 10**6)
    y = [age_bin(r,margin)[0] for r in rows]
    if rows[0].line == 23:
        y[0] = F(rows[0].age)  # choose the center 100000, then recompute the envelope

    if fixed_age is not None:
        k = next(i for i, r in enumerate(rows) if r.line == 625)
        y[k] = fixed_age

    ages = envelope(y, cap)
    a.require(len(ages) == len(rows), "omitted an age")
    for r, t in zip(rows, ages):
        if r.line == 625 and fixed_age is not None:
            a.require(t == fixed_age, "changed the imposed age")
        else:
            lo, hi = age_bin(r)
            a.require((lo <= t <= hi) if closed else (lo < t < hi), f"age bin {r.line}")
            if not closed:
                printed = format(a.D(t.numerator)/a.D(t.denominator), ".6E")
                a.require(a.D(printed) == r.age, f"reprinted age {r.line}")
    dt = [y-x for x, y in a.pairs(ages)]
    a.require(min(dt) > 0 and all(v <= cap*u for u, v in a.pairs(dt)), "growth or order")
    return min(dt)


def all_tracks(groups):
    print("Omit 625. Track, rows, adjacent step ratios checked jointly, minimum trial step [yr]")
    first = groups[a.D("1.0")][0]
    turns = [r.line for rows in groups.values() for r in rows if F(r.age)==10**6*F(r.unit)]
    a.require(turns == [23] and age_bin(first) == (F("99999.995"), F("100000.05")),
              "normalized age boundary")
    old = first.age-a.D("0.499999")*first.unit
    a.require(a.D(format(old, ".6E")) != first.age, "symmetric-bin negative control")
    print("row 23: rejected", old, "which prints as", format(old, ".6E"),
          "using", format(first.age, ".6E"))
    count = 0
    minima = []
    for tr, source in groups.items():
        rows = [x for x in source if x.line != 625]
        dt = construct(rows)
        print(tr, len(rows), len(rows)-2, f"{float(dt):.8f}")
        count += len(rows)-2
        for x, y, z in triples(rows):
            high = elapsed(x, y)[1]
            low = elapsed(y, z)[0]
            a.require(high > 0, "no forward time allowed")
            minima.append((low/high, y.line))
    a.require(count == len(minima) == 19489, "triple count")
    bound, center = max(minima)
    print("joint count, local lower bound on cap, center line, violations at 1.19",
          count, f"{float(bound):.12f}", center, sum(x > F(119, 100) for x, _ in minima))
    a.require(F(119, 100) < bound <= CAP and sum(x>F(119,100) for x,_ in minima)==370,
              "cap control")


def rate_bounds(rows):
    # Average positive losses per year. Require both losses and both durations
    # strictly positive even after half-unit errors on each input.
    usable = []
    for x, y, z in triples(rows):
        if not (z.line < 624 or x.line > 631):
            continue
        dm1, dm2 = loss(x, y), loss(y, z)
        a1, b1 = elapsed(x, y)
        a2, b2 = elapsed(y, z)
        if min(dm1, dm2) <= 1 or min(a1, a2) <= 0:
            continue
        lower = (dm2-1)*a1/((dm1+1)*b2)
        upper = (dm2+1)*b1/((dm1-1)*a2)
        usable.append((min(dm1, dm2), lower, upper))
    for threshold in (2, 10, 100):
        selected = [(lo, hi) for dm, lo, hi in usable if dm >= threshold]
        low, high = min(lo for lo, _ in selected), max(hi for _, hi in selected)
        print("1.5 unaffected triples, min loss [micro-Msun], n, rate ratio envelope",
              threshold, len(selected), f"{float(low):.9f}", f"{float(high):.9f}")
    return min(lo for _, lo, _ in usable), max(hi for _, _, hi in usable)


def inserted(rows):
    data = {x.line: x for x in rows}
    r, m, b, c = (data[i] for i in (629, 625, 630, 631))
    ref_low, ref_high = rate_bounds(rows)
    print("Insert 625 between 629 and 630, with age unconstrained.")
    for e in (HALF, F(1)):
        bc_lo, bc_hi = elapsed(b, c, e)
        ab_lo = bc_lo/CAP
        ra_hi = elapsed(r, b, e)[1]-ab_lo
        earliest = (F(b.age)-e*F(b.unit)+CAP*(F(r.age)-e*F(r.unit)))/(1+CAP)
        latest = F(b.age)+e*F(b.unit)-ab_lo
        a.require(0 < ab_lo and 0 < ra_hi and earliest < latest, "ordered bounds")
        v_ab = (loss(m, b)+2*e)/ab_lo
        v_ra = (loss(r, m)-2*e)/ra_hi
        v_bc = (loss(b, c)-2*e)/bc_hi
        print("allowance, age bounds [yr], min 625->630 [yr], max rate ratio then min ratio",
              float(e), *(f"{float(x):.3f}" for x in (earliest, latest, ab_lo)),
              *(f"{float(x):.9f}" for x in (v_ab/v_ra, v_bc/v_ab)))
        if e == HALF:
            a.require(v_ab/v_ra < ref_low and v_bc/v_ab > ref_high, "overlap with controls")
            endpoints = (earliest, latest)
    # Sorting alone leaves at most one printed unit between the two end states.
    print("minimum growth after sorted tie", float(elapsed(b, c)[0]/elapsed(m, b)[1]))
    for key in ("mass", "grav"):
        x, y, z = (F(getattr(row, key)) for row in (r, m, b))
        target = F(r.age)+(F(b.age)-F(r.age))*(y-x)/(z-x)
        needed = elapsed(b, c)[0]/(F(b.age)+HALF*F(b.unit)-target)
        print("if setting exact interpolated age", key, f"{float(target):.2f}",
              "growth at least", f"{float(needed):.8f}")
        a.require(needed > CAP, "interpolated age control")
    # Counterexample to excluding every insertion by the growth cap alone.
    modified = [x for x in rows if x.line != m.line]
    modified.insert(modified.index(b), m)
    for trial in endpoints:
        construct(modified, fixed_age=trial, closed=True)
        print("797 ages fit at endpoint with closed bins [yr]", trial)
    # With open bins, combine this strict solution with either limiting solution.
    midpoint = sum(endpoints)/2
    construct(modified, fixed_age=midpoint)
    print("797 ages fit at midpoint with open bins [yr]", midpoint)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", nargs="?", type=Path)
    groups = a.parse(get(cli.parse_args().table, a.URL, a.SHA))
    all_tracks(groups)
    inserted(groups[a.D("1.5")])


if __name__ == "__main__":
    main()
