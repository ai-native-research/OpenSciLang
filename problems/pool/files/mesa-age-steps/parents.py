#!/usr/bin/env python3
"""Enumerate predecessor trees in Claret & Torres (2025), IOP Table 1 revision1.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Standard library, Python 3.9+. Pass the unchanged local Table 1 as sole argument.
No coefficients, stellar parameters, assumptions on the number of forks, or
ordering by file position enter the first enumeration. All tests use fractions.
"""
import argparse
from decimal import Decimal as D
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import factorial
from pathlib import Path

DIGEST = "998525b4f4ecf7379e47b2221218401a723becc58cffe3da867ca29e16c1b64f"
HALF, C = F(1, 2), F(6, 5)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def data(file):
    raw = file.read_bytes()
    require(sha256(raw).hexdigest() == DIGEST, "wrong table or changed bytes")
    time, mass, unit = {}, {}, {}
    for i, line in enumerate(raw.splitlines()[22:], 23):
        fields = line.decode("ascii").split()
        if fields[0] != "1.5":
            continue
        a = D(fields[1].replace("D", "E"))
        time[i] = F(a)/1000                  # kyr
        mass[i] = F(fields[5])*10**6         # 10^-6 solar masses
        unit[i] = F(10)**a.as_tuple().exponent / 1000
    return time, mass, unit


def collinear(i, j, k, t, m):
    # All three coordinates have the same tolerance e (in their own units).
    # For slope -v, intersect intercept intervals m+v*t +/- e*(1+v).
    # The smallest required e occurs at the line slope through i,k (see text).
    a, b = t[j]-t[i], t[k]-t[i]
    x, y = m[i]-m[j], m[i]-m[k]
    require(b >= a >= 0 and b > 0 and y > x > 0, "ordered triplet expected")
    return abs(x*b-y*a)/(2*(b+y))


def rate_spread(i, j, k, t, m, e):
    # A lower bound on the factor between larger and smaller sibling rates.
    # With g=v_ik/v_ij, g is smallest at i,k high, j low (time and mass).
    # For the reverse bound where needed, j precedes k even after rounding.
    a, b = t[j]-t[i], t[k]-t[i]
    x, y = m[i]-m[j], m[i]-m[k]
    lower = y*(a-2*e)/(b*(x+2*e))
    if lower > 1:
        return lower
    require(b-a > 2*e, "reverse endpoint ordering")
    return max(F(1), b*(x-2*e)/(y*(a+2*e)))


def local(t, m, unit, e):
    order = tuple(sorted(range(623, 632), key=lambda i: -m[i]))
    require(all(unit[i] == 1 for i in order), "unequal last age units")
    require(min(m[i]-m[j] for i, j in zip(order, order[1:])) > 2*e, "mass ambiguity")
    triples = list(combinations(order, 3))
    need = {z: collinear(*z, t, m) for z in triples}
    spread = {z: rate_spread(*z, t, m, e) for z in triples}
    bound = {(i,j,k): max(0, t[k]-t[j]-2*e)/(t[j]-t[i]+2*e)
             for i, j, k in triples}
    ranked = sorted((v, z) for z, v in need.items())
    print("tolerance", e, "order by decreasing mass", *order)
    print("sibling triples", len(triples), "within tolerance", sum(v <= e for v in need.values()))
    for v, z in ranked[:2]:
        print("e_min", z, v, f"{float(v):.12f}")

    # Every earlier-in-mass vertex is considered as a parent. In particular the
    # tie 625->630 may be a finite positive step. Do not drop that edge.
    total = by_slope = by_cap = 0
    retained = []
    nearest = []
    for parents in product(*(order[:j] for j in range(1, len(order)))):
        p = dict(zip(order[1:], parents))
        total += 1
        children = {}
        siblings = []
        paths = []
        for j, i in p.items():
            if i in p:
                paths.append((p[i], i, j))
            sibs = children.setdefault(i, [])
            siblings.extend((i, old, j) for old in sibs)
            sibs.append(j)
        slope_ok = all(need[z] <= e for z in siblings)
        cap_ok = all(bound[z] <= C for z in paths)
        by_slope += slope_ok
        by_cap += cap_ok
        if slope_ok:
            worst = max((bound[z], z) for z in paths)
            print("sibling survivor", parents, "growth lower bound",
                  f"{float(worst[0]):.9f}", worst[1], "passes cap screen", cap_ok)
            if cap_ok:
                retained.append(p)
        elif cap_ok:
            nearest.append((max(spread[z] for z in siblings), parents, len(siblings)))
    print("total / cap screen / slope screen / both", total, by_cap, by_slope, len(retained))
    require(total == factorial(len(order)-1), "incomplete enumeration")
    require((total, by_cap, by_slope, len(retained)) == (40320, 15641, 5, 2), "counts")
    for subset in (nearest, [w for w in nearest if w[-1] == 1]):
        v, p, count = min(subset)
        print("sibling spread needed for other tree, lower bound",
              f"{float(v):.12f}", "parent vector", p, "sibling pairs", count)

    # Common-age witness for EACH survivor, with unaltered printed masses.
    # No beta, luminosity, gravity or temperatures are used.
    chosen = dict(t)
    for n, i in enumerate(range(626, 631), 1):
        chosen[i] = t[624]+n*(t[625]-t[624])/5
    error = max(abs(chosen[i]-t[i]) for i in order)
    require(error < HALF, "not in open bins")
    for p in retained:
        verify(p, chosen, m, True)
        i = p[631]
        dt_ratio = (chosen[631]-chosen[i])/(chosen[i]-chosen[p[i]])
        low = (t[631]-t[i]-2*e)/(t[i]-t[p[i]]+2*e)
        high = (t[631]-t[i]+2*e)/(t[i]-t[p[i]]-2*e)
        require(low > 0, "finite positive ratio needed")
        band = [k for k in range(20) if low*2**k <= C and high*2**k >= F(4,5)]
        require(low*2**20 > C, "too few bands")
        print("joint witness, parent of 631", i, "max age error [kyr]", error,
              "step ratio", f"{float(dt_ratio):.9f}", "outer interval",
              f"{float(low):.12f}", f"{float(high):.12f}", "possible halvings", band)
        require((i, band) in [(625, []), (630, [1])], "last step screen")

    # Swap the two endpoints AND their places in the tree. Times still fit,
    # including the one-halving continuation. The two sibling rates now differ.
    p = next(p for p in retained if p[631] == 630)
    def swap(i):
        return {625: 630, 630: 625}.get(i, i)
    swapped = {swap(j): swap(i) for j, i in p.items()}
    verify(swapped, chosen, m, False)
    factor = (m[624]-m[630])/(m[624]-m[625])
    require(chosen[625] == chosen[630] and factor > 1, "negative control")
    print("exchanged endpoints pass timing only; sibling rate factor", factor, f"{float(factor):.9f}")


def verify(p, t, m, same):
    rates = {}
    for j, i in p.items():
        dt = t[j]-t[i]
        require(dt > 0 and m[i] > m[j], "sign")
        if i in p:
            require(dt <= C*(t[i]-t[p[i]]), "growth")
        rate = (m[i]-m[j])/dt
        if same and i in rates:
            require(rate == rates[i], "two different rates from one parent")
        rates[i] = rate


def whole_track(t, m, unit, e):
    # For a step d ending at j, the preceding n steps sum to at least
    # d*(1-c**(-n))/(c-1). Nonnegative starting age bounds this by t_i.
    order = sorted(range(625, 632), key=lambda i: -m[i])
    def limit(n):
        return 1+(C-1)/(1-C**(-n))
    early = max(t[i]+e*unit[i] for i in t if i <= 623)
    first = min(t[j]-e*unit[j] for j in order)
    require(limit(11)*early < first <= limit(10)*early, "history length test")
    print("latest age from <=623 with 11 prior steps [yr]",
          f"{float(1000*limit(11)*early):.6f}", "vs", 1000*first)
    options = []
    for j in order:
        choices = [i for i in t if i != j
                   and m[i]+e > m[j]-e and t[i]-e*unit[i] < t[j]+e*unit[j]
                   and (t[i]+e*unit[i])*limit(11) >= t[j]-e*unit[j]]
        require(set(choices) == {624, *order[:len(options)]}, ("parent domain", j))
        options.append(choices)
    allowed = {z for z in combinations([624]+order, 3) if collinear(*z, t, m) <= e}
    cap = {(i,j,k) for i,j,k in combinations([624]+order, 3)
           if t[k]-t[j]-2*e <= C*(t[j]-t[i]+2*e)}
    total = by_time = 0
    valid = []
    for ps in product(*options):
        total += 1
        p = dict(zip(order, ps))
        if not all((p[i], i, j) in cap for j, i in p.items() if i in p):
            continue
        by_time += 1
        if all((p[j], j, k) in allowed for j,k in combinations(order, 2) if p[j] == p[k]):
            valid.append(tuple(p[j] for j in range(625, 632)))
    print("whole track: initial edges, vectors, time screen, both screens",
          (len(t)-1)*len(order), total, by_time, valid)
    require((total, by_time, len(valid)) == (5040, 359, 2), "whole-track counts")


def expanded(t, m, unit, e):
    # Try a wider window. Enlarge age error to e kyr even when the printed
    # age has a smaller unit. Only failures of necessary conditions prune.
    order = sorted(range(611, 636), key=lambda i: -m[i])
    require(max(unit[i] for i in order) <= 1, "age unit")
    require(min(m[i]-m[j] for i, j in zip(order, order[1:])) > 2*e, "mass order")
    eligible = {z for z in combinations(order, 3) if collinear(*z, t, m) <= e}
    p, child, survivors = {}, {}, []
    def search(n):
        if n == len(order):
            survivors.append(p.copy())
            return
        j = order[n]
        for i in order[:n]:
            if i in p and t[j]-t[i]-2*e > C*(t[i]-t[p[i]]+2*e):
                continue
            if not all((i, k, j) in eligible for k in child.get(i, [])):
                continue
            p[j] = i
            child.setdefault(i, []).append(j)
            search(n+1)
            child[i].pop()
            p.pop(j)
    search(1)
    print("611..635, relaxed e [kyr and micro-Msun]", e, "trees before pruning",
          factorial(len(order)-1), "eligible triples", sorted(eligible))
    print("survivors (necessary screens only)", len(survivors))
    require(survivors and all(tuple(p[i] for i in range(625,631)) ==
                              (624,624,626,627,628,629) for p in survivors), "expanded core")
    for j in range(624, 636):
        print("child", j, "candidate parents", sorted({p[j] for p in survivors}))


def main(table):
    t, m, u = data(table)
    print("dainuofei | OpenAI Codex (GPT-6) | CC BY 4.0")
    print("Table 1 SHA-256", DIGEST)
    for e in (HALF, F(1)):
        local(t, m, u, e)
        whole_track(t, m, u, e)
        expanded(t, m, u, e)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path)
    main(cli.parse_args().table)
