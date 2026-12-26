"""Exact sign certificates for two TX2011 reconstructions on the native grid.

Only windows.load uses NumPy and netCDF4. Read grid coordinates and field
values as exact binary numbers. All subsequent comparisons use integers
and fractions, including equality at the strict mask threshold.
By dainuofei, CC BY 4.0. See joint_signs.md.
"""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import groupby, product
from pathlib import Path

from layers import check, mass
from windows import load

S = 10**30  # angular units per globe
Z = 2**42  # exact binary velocity units per percentage point
DEN = 10 * Z * S * S  # signed numerator units
ERR = DEN // 10**22  # absolute error per unit radial mass
JUMP = F(499055, 16278161)
SHIFTS = range(-10, 11, 2)


def pi40():
    """Machin formula and two successive alternating sums for each term."""

    def arctan(q, n):
        terms = [F((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(n + 1)]
        return sorted((sum(terms), sum(terms[:-1])))

    a, b = arctan(5, 35)
    c, d = arctan(239, 12)
    scale = 10**40
    k = int((16 * a - 4 * d) * scale)
    check(k == int((16 * b - 4 * c) * scale), "pi enclosure")
    return F(k, scale)


def areas():
    """Round area fractions per two-degree longitude cell by latitude."""

    pi = pi40()

    @lru_cache(None)
    def sine(deg):
        if deg < 0:
            return -sine(-deg)
        if deg == 90:
            return F(1)
        x = pi * deg / 180
        term = total = x
        for j in range(1, 23):
            term = -term * x * x / (2 * j * (2 * j + 1))
            total += term
        check(abs(term) < F(1, 10**40), "sine truncation")
        return total

    edges = [-90, *range(-87, 88, 2), 90]
    w = [round((sine(b) - sine(a)) * S / 360) for a, b in zip(edges, edges[1:])]
    check(len(w) == 89 and min(w) > 0 and abs(180 * sum(w) - S) <= 16020, "areas")
    return w


def speed(v):
    n, d = (-float(v)).as_integer_ratio()
    check(Z % d == 0 and abs(n) < 4 * d, "exact velocity")
    return n * (Z // d)


def blocks(grid):
    weights = areas()
    for k, field in enumerate(grid.v):
        data = sorted(
            (
                (speed(v), int(lon), w)
                for w, row in zip(weights, field)
                for lon, v in zip(grid.lon, row)
            ),
            reverse=True,
        )
        check(len(data) == 16020, "grid size")
        total = sum(w * u for u, _, w in data)
        check(total < -Z * S // 10000, "global mean of -v")
        # Collapse tied velocities before constructing prefixes.
        groups = [(u, list(ties)) for u, ties in groupby(data, key=lambda t: t[0])]
        yield k, groups, total


def intervals(groups, delta, right=False):
    """Allowed factors for the prefix through group k. Endpoints are limits.

    If right, add limiting prefixes that become feasible as delta decreases
    to this value from above. Only a new equality at 1 + delta can enter.
    """
    check(0 <= delta <= F(1, 10), "factor range")
    L, U = 1 - delta, 1 + delta
    check(groups[0][0] * L > F(4, 5) * Z, "empty prefix")
    for k, ((u, _), (v, _)) in enumerate(zip(groups, groups[1:])):
        if u * U < Z // 2 or (u * U == Z // 2 and not right):
            return
        check(u > v > 0, "prefix endpoint")
        lo, hi = max(L, F(Z, 2 * u)), min(U, F(4 * Z, 5 * v))
        if lo <= hi:
            new = 2 * u * U == Z
            check(2 * u * hi > Z or (right and new and 5 * v * U < 4 * Z), "unattainable endpoints")
            yield k, lo, hi, new
    raise ValueError("prefix enumeration did not terminate")


def extrema(grouped, delta, offset=0, right=False, collect=None):
    """One independent upper bound on each of Africa, -Pacific per row.
    Tuple reported for each extremum: value, last u, next u, a, new event.
    """
    out = {(i, j): [] for i in (0, 1) for j in (0, 1)}
    for k, groups, total in grouped:
        options = list(intervals(groups, delta, right))
        check(len(options) > 0, "empty choice set")
        p, z = [0, 0], [0, 0]
        best = {}
        start = 0
        for stop, lo, hi, event in options:
            for u, ties in groups[start : stop + 1]:
                for _, lon, w in ties:
                    i = int(not (-80 + offset <= lon < 100 + offset))
                    p[i] += w
                    z[i] += w * u
            start = stop + 1
            check(min(p) > S // 10000 and sum(p) < S, "sector denominator")
            for i, a in enumerate((lo, hi)):
                diff = z[i] * S - p[i] * total
                comp = p[i] * (S - sum(p)) * Z
                check(diff > 0, "thermal slope")
                for basal in [True, False] if k == 0 else [False]:
                    r, first, second = (1, 10, 8) if basal else (4, 0, 2)
                    for j, c in enumerate((first, second)):
                        key = i, j, basal
                        # Positive score means the requested sign fails.
                        num = (1 - 2 * i) * (c * comp * a.denominator - r * diff * a.numerator)
                        if collect is not None:
                            # Offsets and indices are fixed within this list. Prefixes
                            # with the same sector area have the very same sector cells.
                            signature = (p[i], sum(p) if c else None)
                            index = (offset, i, j, 0 if basal else k + 1)
                            collect.setdefault(index, []).append(
                                (F(num, a.denominator), signature, groups[stop][0])
                            )
                        if key not in best or num > best[key][0] * a.denominator:
                            best[key] = (
                                F(num, a.denominator),
                                groups[stop][0],
                                groups[stop + 1][0],
                                a,
                                event,
                            )
        for (i, j), sequence in out.items():
            if k == 0:
                sequence.append(best[i, j, True])
            sequence.append(best[i, j, False])
    return out


@lru_cache(None)
def corners(h):
    check(391 < h < 540, "height outside tested block")
    return [
        (e, tuple(mass(a, b) for a, b in zip(e, e[1:])))
        for e in ((0, 191, x, y, h) for x, y in product((240, 241), (390, 391)))
    ]


def score(seq, h):
    """Largest score at height h divided by full shell mass (always positive)."""
    check(len(seq) == 7, "layer count")
    scores = [
        (sum(r[0] * v for r, v in zip(seq, weights)) / sum(weights), e[2:4])
        for e, weights in corners(h)
    ]
    return max(scores)


def report(label, bound, offset, i, j, h, edges):
    print(
        f"{label} {float(h):.12f} km {'AF' if i == 0 else '-PA'} F10V{j + 1} "
        f"shift {offset:+d}, jumps {edges}, signed score {float(bound / DEN):+.12e}"
    )


def prove(bounds, h):
    rows = []
    for off, maps in bounds.items():
        for (i, j), seq in maps.items():
            val, edges = score(seq, h)
            check(val < -ERR, "opposite signs not certified")
            rows.append((val, off, i, j, h, edges))
    report(f"PASS ({len(rows)} tests)", *max(rows))


def obstruction(two, h, split=True):
    # For split=True, prove that every height in (0,891] fails for
    # at least one profile. Profiles may be different. See joint_signs.md.
    for off, i, j, seq in two:
        val, edges = score(seq, h)
        check(val > ERR, "missing obstruction")
        if split:
            check(
                seq[0][0] * (1 - 2 * i) > ERR and all(s[0] * (1 - 2 * i) < -ERR for s in seq[1:]),
                "witness monotonicity",
            )
        report("LIMIT witness", val, off, i, j, h, edges)
        for n, (_, u, v, a, event) in enumerate(seq):
            print("  ", n, F(u, Z), F(v, Z), a, "right limit" if event else "")


def crossing(grouped, wide):
    """Certify a continuous crossing of two *attained* worst-case zeros."""
    dl, du = F("0.02401964890"), F("0.02401964892")
    hl, hm, hu = map(F, ("482.58861908", "482.588619093", "482.58861911"))
    active = {(-8, 0, 1): (240, 390), (-10, 1, 0): (241, 391)}
    raw, gaps = {}, []
    for off in SHIFTS:
        at_u = extrema(grouped, du, off, collect=raw if off in (-8, -10) else None)
        for (i, j), seq in at_u.items():
            if (off, i, j) not in active:
                # Affine in shell mass on this height interval.
                check(max(score(seq, h)[0] for h in (hl, hu)) < -ERR, "third active profile")
                continue
            edge = active[off, i, j]
            at_l = wide[off][i, j]
            for t, (a, b) in enumerate(zip(at_l, seq)):
                # Same winning prefix, extreme amplitude, attained at both ends.
                check(a[1:3] == b[1:3], "prefix change")
                for row, d in ((a, dl), (b, du)):
                    n, u, v, amp, event = row
                    check(amp == 1 + (2 * i - 1) * d and not event, "endpoint factor")
                    check(2 * u * amp > Z and 5 * v * amp <= 4 * Z, "open mask endpoint")
                    check(n * (1 - 2 * i) * (1 if t == 0 else -1) > ERR, "radial sign")
                check(b[0] > a[0] + 2 * ERR, "strict increase in factor radius")
                if t < 4:
                    candidates = raw[off, i, j, t]
                    (win,) = [sig for _, sig, u in candidates if u == b[1]]
                    loss = max(num for num, sig, _ in candidates if sig != win)
                    check(loss + 2 * ERR < a[0], "competitor near crossing")
                    gaps.append((a[0] - loss) / DEN)
            for profile in (at_l, seq):
                # Signed derivative w.r.t. increasing each jump's enclosed mass.
                for e, t in zip(edge, (1, 2)):
                    check(
                        (profile[t][0] - profile[t + 1][0]) * (1 if e in (241, 391) else -1)
                        > 2 * ERR,
                        "moving boundary",
                    )
                check(score(profile, hm)[1] == edge, "wrong active corner")
            check(score(at_l, hm)[0] < -ERR and score(seq, hm)[0] > ERR, "crossing")
            check(score(at_l, hu if i else hl)[0] > ERR, "outer zero on low side")
            check(score(seq, hl if i else hu)[0] < -ERR, "outer zero on high side")
    check(len(gaps) == 8, "crossing coverage")
    print(
        "PASS continuous crossing, 42 inactive, 2 active; minimum prefix gap",
        f"{float(min(gaps)):.10g}",
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("tx", type=Path)
    grid = load(ap.parse_args().tx)
    grouped = list(blocks(grid))
    critical = [
        (k, int(lat), int(lon))
        for k, layer in enumerate(grid.v)
        for lat, row in zip(grid.lat, layer)
        for lon, v in zip(grid.lon, row)
        if speed(v) * (1 + JUMP) == Z // 2
    ]
    check(critical == [(2, -38, -162)], "critical cell")
    print("Native sectors, delta", JUMP, float(JUMP), "event", critical)
    fixed = extrema(grouped, JUMP)
    beyond = extrema(grouped, JUMP, right=True)
    check(not any(s[-1] for seq in fixed.values() for s in seq), "strict cut")
    check(beyond[1, 0][3][-1] and not beyond[0, 1][3][-1], "one-sided change")
    for h in ("486.21", "486.22"):
        prove({0: fixed}, F(h))
    obstruction([(0, 0, 1, fixed[0, 1]), (0, 1, 0, beyond[1, 0])], F("486.19"))

    print("Native sectors, height fixed to 480")
    prove({0: extrema(grouped, F("0.02326296341"))}, F(480))
    obstruction([(0, 0, 1, extrema(grouped, F("0.02326296342"))[0, 1])], F(480), split=False)

    print("Allow shift in [-10,10], common height")
    wide = {off: extrema(grouped, F("0.02401964890"), off) for off in SHIFTS}
    for h in ("482.588619089", "482.588619095"):
        prove(wide, F(h))
    crossing(grouped, wide)
    d = F("0.02401964892")
    obstruction(
        [(-8, 0, 1, extrema(grouped, d, -8)[0, 1]), (-10, 1, 0, extrema(grouped, d, -10)[1, 0])],
        F("482.588619093"),
    )
    print("Allow shift in [-10,10], delta 0.02")
    ordinary = {off: extrema(grouped, F("0.02"), off) for off in SHIFTS}
    for h in (480, 485):
        prove(ordinary, F(h))


if __name__ == "__main__":
    main()
