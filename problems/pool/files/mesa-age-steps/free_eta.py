#!/usr/bin/env python3
"""All 796 possible parents per target, with an unknown common scale.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Use the local IOP revision1 table as the only argument. Python 3.9+, stdlib.
All exclusion comparisons use outward rational bounds. Float is for display.
No source or execution of MESA, no reference track and no timestep constraint.
"""
from decimal import Decimal as D
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import isqrt, prod
from pathlib import Path
import argparse

DIGEST = "998525b4f4ecf7379e47b2221218401a723becc58cffe3da867ca29e16c1b64f"
G, MS, RS, LS, SIG, PI = map(F, (
    "6.67428e-8", "1.9892e33", "6.9598e10", "3.8418e33", "5.670400e-5",
    "3.141592653589793115997963468544185161590576171875"))
TARGET = tuple(range(625, 632))
MICRO = F(1, 10**6)
S = 10**32


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def down(x):
    return F((x*S)//1, S)


def up(x):
    return -down(-x)


def log_ratio(q):
    # ln((q+1)/(q-1)) = 2 sum_{j>=0} q^(-2j-1)/(2j+1).
    # Bound the tail by the first omitted term times a geometric series.
    n = 36
    value = sum(F(2, (2*j+1)*q**(2*j+1)) for j in range(n))
    tail = F(2, (2*n+1)*q**(2*n+1))/(1-F(1, q*q))
    return value, value+tail


# ln(10) = 3 ln(2) + ln(5/4)
A, B = log_ratio(3)
C, E = log_ratio(9)
LN10 = (down(3*A+C), up(3*B+E))


def pow10(q, upper):
    x = q*LN10[upper]
    check(0 < x < 3, "unexpected exponent; check the source window")
    term = total = F(1)
    n = 40
    for k in range(1, n+1):
        term *= x/k
        total += term
    tail = term*x/(n+1)/(1-x/(n+2))
    return up(total+tail) if upper else down(total)


def root(q, upper):
    a = isqrt((q*S*S)//1)
    return F(a+int(upper), S)


def read(table):
    raw = table.read_bytes()
    check(sha256(raw).hexdigest() == DIGEST, "different table")
    data = {}
    for i, line in enumerate(raw.splitlines()[22:], 23):
        track, age, lum, grav, temp, m, _ = line.decode("ascii").split()
        if track == "1.5":
            a = D(age.replace("D", "E"))
            data[i] = (F(a), F(10)**a.as_tuple().exponent, F(m), F(lum), F(grav), F(temp))
    check(len(data) == 797, "track")
    return data


def bounds(data, e, rule, targets=TARGET):
    delta = e*MICRO

    @lru_cache(None)
    def speed(i, upper):
        _, _, m, l, g, tau = data[i]
        h = delta if upper else -delta
        if rule == "gravity":
            # Alternative elimination of R via g, without Teff.
            exponent = l-g/2+F(3, 2)*h
            return F("4e-13")*root(G*MS/(m-h), upper)*pow10(2+exponent, upper)/(100*RS)
        # Eliminate R via Teff, without g.
        exponent = F(3, 2)*l-2*tau+F(7, 2)*h
        return F("4e-13")*root(LS/(4*PI*SIG*RS**2), upper)*pow10(7+exponent, upper)/((m-h)*10**7)

    def rate(i, j, upper):
        if rule == "end":
            return speed(j, upper)
        if rule == "mean":
            return (speed(i, upper)+speed(j, upper))/2
        return speed(i, upper)

    edges = {}
    for j in targets:
        t, u, m = data[j][:3]
        choices = []
        for i in data:
            if i == j:
                continue
            ti, ui, mi = data[i][:3]
            dt, pad, dm = t-ti, e*(u+ui), mi-m
            if dt+pad <= 0 or dm+2*delta <= 0:
                continue
            low = max(0, dm-2*delta)/((dt+pad)*rate(i, j, True))
            high = ((dm+2*delta)/((dt-pad)*rate(i, j, False)) if dt > pad else None)
            # Round OUTWARD again, shortening large intermediate fractions.
            choices.append((i, down(low), up(high) if high is not None else None))
        edges[j] = choices
    return edges


def screen(edges):
    # None stands for +infinity. Distinct assignments are NEVER merged.
    live = [((), F(0), None)]
    sizes = []
    for j in TARGET:
        new = []
        for parents, left, right in live:
            for i, low, high in edges[j]:
                a = max(left, low)
                b = min((x for x in (right, high) if x is not None), default=None)
                if b is None or a <= b:
                    new.append((parents+(i,), a, b))
        live = new
        sizes.append(len(live))
    return live, sizes


def spread_bound(edges, base):
    # Each edge can now have its own scale. For every possible largest lower
    # endpoint H, keep only edges with low<=H. Maximize the smallest available
    # upper endpoint, forcing at least one parent to differ from base. Requiring
    # the edge attaining H is unnecessary for this lower bound.
    cutoffs = {lo for j in TARGET for i, lo, hi in edges[j]}
    best = None
    for h in sorted(cutoffs):
        cap, other = [], []
        for j, parent in zip(TARGET, base):
            # Clamp unbounded or larger upper endpoints at h for max(1,H/U).
            values = [(min(h, b) if b is not None else h, i)
                      for i, a, b in edges[j] if a <= h]
            if not values:
                break
            cap.append(max(values)[0])
            other.append(max((v for v, i in values if i != parent), default=F(0)))
        if len(cap) == len(TARGET):
            u = min(min(cap), max(other))
            if u:
                best = min(best, h/u) if best is not None else h/u
    return best


def main(table):
    data = read(table)
    print("dainuofei | OpenAI Codex (GPT-6) | CC BY 4.0")
    print("Table 1 SHA-256", DIGEST)
    print("targets", *TARGET, "possible edges before signs", len(TARGET)*(len(data)-1))
    for e in (F(1, 2), F(1)):
        for rule in ("start", "gravity", "end", "mean"):
            edges = bounds(data, e, rule)
            survivors, sizes = screen(edges)
            print("tolerance", e, "rule", rule, "survivors after each target", *sizes)
            if rule == "start":
                counts = [len(edges[j]) for j in TARGET]
                print("sign-admissible counts", *counts, "vectors", prod(counts))
            if rule in ("start", "gravity"):
                check(len(survivors) == 1, "not unique")
                parents, a, b = survivors[0]
                print("parents", *parents, "common eta outer limits (approx.)",
                      f"{float(a):.12f}", f"{float(b):.12f}")
                check(parents == (624,624,626,627,628,629,630) and a < F("8.7") < b,
                      "unexpected parent or scale")
                if rule == "start":
                    ratio = spread_bound(edges, parents)
                    check(ratio > F("1.001"), "alternative not separated")
                    print("lower bound on eta_max/eta_min for any other vector (approx.)",
                          f"{float(ratio):.12f}")
            else:
                check(not survivors, "negative control failed")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path)
    main(cli.parse_args().table)
