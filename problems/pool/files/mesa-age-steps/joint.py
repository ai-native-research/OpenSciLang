#!/usr/bin/env python3
"""Post-comparison construction over both complete tracks. CC BY 4.0, dainuofei.
This fits unprinted digits. It does not solve the stellar structure equations.
Python 3.9+ standard library. Needs the three adjacent modules imported below.
"""
# Original work by dainuofei with OpenAI Codex (GPT-6).
# https://creativecommons.org/licenses/by/4.0/
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

import audit as a
from compare import get
from timing import envelope

ETA, U, HALF = D("8.7"), D("1e-6"), D(".5")
# Search parameters chosen after inspecting the data. None enters the final test.
PAD, CAP = D(".498"), D("1.19999999")


def initial(rows, solar):
    # One point of each feasible prefix. h for 1.5 rounded to 10 decimal places.
    count = 51 if solar else 55
    h = D(100000) if solar else D("18144.3684650606")
    m0 = rows[0].mass - U*D(".21" if solar else ".32")
    t = [h*(D("1.2")**k-1)/D(".2") for k in range(1, count+1)]
    if not solar:
        big = D(".8")*(t[-1]-t[-2])
        p = t[-1]
        t.extend(p+i*big/5 for i in range(1, 6))  # file lines 626 to 630
        t.append(rows[len(t)].age)  # keep the printed age at 631
    return t, m0


def walk(rows, times, start):
    masses = [start]
    rates = []
    for x, (t, s) in zip(rows, a.pairs(times)):
        rate = ETA*a.shifted(x, masses[-1])[1]
        rates.append(rate)
        masses.append(masses[-1]-rate*(s-t))
    return masses, rates


def update(rows, t, masses, rates):
    # Guess a useful age interval for each row from the mass error. In this
    # proposal only, hold its previous state fixed. Intervals may be empty.
    low, high, trial = [t[0]], [t[0]], [t[0]]
    n = len(rows)-1
    for i in range(1, n+1):
        x = rows[i]
        m = masses[i]-x.mass
        v = rates[i-1]
        low.append(max(x.age-PAD*x.unit, t[i]+(m-PAD*U)/v))
        high.append(min(x.age+PAD*x.unit, t[i]+(m+PAD*U)/v))
        target = x.age-x.unit*(n-i)/(6*n)
        trial.append(min(high[i], max(low[i], target)))
    # Repair excessive growth by lifting intermediate points. If this pushes
    # a point too high, lower nearby segment endpoints and retry.
    for _ in range(20):
        lifted = envelope(trial, CAP)
        outside = [i for i in range(n+1) if lifted[i] > high[i]]
        if not outside:
            break
        for i in outside:
            for step in (-1, 1):
                k = i+step
                if 0 <= k <= n:
                    while 0 < k < n and lifted[k] > trial[k]:
                        k += step
                    trial[k] = low[k]
    return lifted


def fit(rows, solar):
    front, m0 = initial(rows, solar)
    tail = rows[len(front)-1:]
    start = walk(rows, front, m0)[0][-1]
    times = [front[-1]]+[r.age for r in tail[1:]]
    for iteration in range(4):
        masses, rates = walk(tail, times, start)
        if iteration == 0:
            outside = sum(abs(m-x.mass) >= HALF*U for m, x in zip(masses, tail))
            print("before fitting late ages: out-of-bin masses", outside)
        times = update(tail, times, masses, rates)
    # Reintegrate without any of the local fixed-state approximations.
    times = front+[v.quantize(D("1e-6")) for v in times[1:]]
    masses = walk(rows, times, m0)[0]
    a.require(len(rows) == len(times) == len(masses), "path length")
    return {r.line: (t, m) for r, t, m in zip(rows, times, masses)}


def check(source, solution, paths):
    # Do not use the search intervals, shifts or cached wind factors here.
    # Independently calculate radii, accelerations and losses in solar units.
    a.require(len(solution) == len(source) and set(solution) == {x.line for x in source}, "coverage")
    errors, rates = {}, {}
    for x in source:
        t, m = solution[x.line]
        z = (a.K+m.log10()+4*x.temp-x.lum-x.grav)/6
        ell, tau, g = x.lum+z, x.temp-z, x.grav+z
        radius = (a.LS*D(10)**ell/(4*a.PI*a.SIG))**HALF / D(10)**(2*tau)
        gravity = (a.G*a.MS*m/radius**2).log10()
        a.require(abs(gravity-g) < D("1e-27"), f"geometry {x.line}")
        rates[x.line] = ETA*D("4e-13")*D(10)**ell*(radius/a.RS)/m
        errors[x.line] = (abs(t-x.age)/x.unit, abs(m-x.mass)/U, abs(z)/U)
        a.require(max(errors[x.line]) < HALF, f"rounding {x.line}")
        a.require(D(format(t, ".6E")) == x.age, f"age print {x.line}")
        a.require(all(D(format(u, ".6f")) == v for u,v in
                      zip((ell,g,tau,m), (x.lum,x.grav,x.temp,x.mass))),
                  f"surface print {x.line}")
    edges = set()
    gaps = {}
    for path in paths:
        previous = None
        for x, y in a.pairs(path):
            i, j = x.line, y.line
            edges.add((i, j))
            ti, mi = solution[i]
            tj, mj = solution[j]
            dt = F(tj)-F(ti)
            a.require(dt > 0 and (previous is None or 5*dt <= 6*previous), f"growth {i}->{j}")
            if previous is not None:
                ratio = dt/previous
                ordinary = ratio
                while ordinary < F(4,5):
                    ordinary *= 2
                if ordinary > F(6,5):
                    gaps[i,j] = ratio
            previous = dt
            a.require(abs(mi-mj-rates[i]*(tj-ti)) < D("1e-27"), f"mass balance {i}->{j}")
    a.require(len(edges) == len(source)-1, "missing edge")
    print("track, states, distinct edges", source[0].track, len(solution), len(edges))
    # This witness was constructed for a growth ceiling only. Do not reuse it
    # as a solution under an additional lower limit with optional halvings.
    for (i,j),ratio in gaps.items():
        print("growth-only witness outside ordinary halving bands",i,j,
              f"{float(ratio):.12f}")
    expected = ([79,81,82,85,87,89] if source[0].track == 1
                else [624,633,635,638,641])
    a.require([i for i,j in gaps] == expected, "growth-only negative control")
    for k, name in enumerate(("age", "mass", "logs")):
        peak, line = max((v[k], line) for line, v in errors.items())
        print(name, "max error [last digit], file line", f"{peak:.10f}", line)


def perturb(path, answer):
    # Keep both states in their rounding bins but deliberately disturb a
    # single balance by 0.0001 of one printed unit at the second state.
    x, y = path[136:138]
    t, m = answer[y.line]
    small = D("1e-4")
    for name, pair in (("age", (t+small*y.unit*(1 if t <= y.age else -1), m)),
                       ("mass", (t, m+small*U*(1 if m <= y.mass else -1)))):
        fake = {x.line: answer[x.line], y.line: pair}
        try:
            check([x, y], fake, [[x, y]])
        except ValueError as exc:
            if not str(exc).startswith("mass balance"):
                raise
        else:
            raise ValueError(f"missed perturbation in {name}")
    print("rejected within-bin age and mass changes separately at", y.line)


def run(groups):
    solar = groups[D("1.0")]
    sun = fit(solar, True)
    check(solar, sun, [solar])
    perturb(solar, sun)
    all_rows = groups[D("1.5")]
    kept = [x for x in all_rows if x.line != 625]
    big = [x for x in all_rows if x.line <= 625]
    answer = fit(kept, False)
    t624, m624 = answer[624]
    t630, m630 = answer[630]
    rate = ETA*a.shifted(big[-2], m624)[1]
    answer[625] = (t630, m624-rate*(t630-t624))
    check(all_rows, answer, [kept, big])
    perturb(kept, answer)
    print("625 minus 630 [micro-Msun]", f"{(answer[625][1]-m630)/U:.9f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 90
        cli = argparse.ArgumentParser(description=__doc__)
        cli.add_argument("table", nargs="?", type=Path)
        run(a.parse(get(cli.parse_args().table, a.URL, a.SHA)))
