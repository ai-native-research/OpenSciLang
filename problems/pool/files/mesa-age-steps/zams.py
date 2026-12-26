#!/usr/bin/env python3
"""A zero-age boundary condition and cumulative tests for IOP Table 1 revision1.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Python 3.9+ with bands.py and release.py. Numerical bounds, not formally
rounded intervals. This is surface bookkeeping, not a MESA run or an inlist.
"""
import argparse
from decimal import Decimal as D, localcontext
from pathlib import Path

from bands import DIGEST, LICENSE, check, read
from release import grid_rows, options, GRID, CATALOG

G, MS, RS, LS, SIGMA, PI = map(D, (
    "6.67428e-8", "1.9892e33", "6.9598e10", "3.8418e33", "5.670400e-5",
    "3.141592653589793115997963468544185161590576171875"))
ETA, MICRO, DELTA = D("8.7"), D("1e-6"), D("5e-7")
REIMERS = D("4e-13")
STOP = {"5.0": 8458, "7.0": 11220}


def dec(f):
    return D(f.numerator)/D(f.denominator)


def data_rows(table):
    return {i: tuple(map(D, row.decode("ascii").split()[2:6]))
            for i, row in enumerate(table.read_bytes().splitlines()[22:], 23)}


def surface(grid, mass, method="linear"):
    # Idealized interpolation at the surface (q=1) in real arithmetic.
    # For 'qtest', perturb only the zone interpolation weight as if using
    # binary64. This is a sensitivity check, not a Fortran emulation.
    n = next(j for j, row in enumerate(grid) if D(row[0]) >= mass)
    low, high = grid[n-1:n+1]
    a = (D(high[0])/mass).ln()/(D(high[0])/D(low[0])).ln()
    r1, l1, _ = (D(s.decode()) for s in low[2])
    r2, l2, dq = (D(s.decode()) for s in high[2])
    if method == "qtest":
        q = D.from_float((1.-(1.-float(dq)))/float(dq))
        r, l = (D(s.decode()) for s in high[3])
        r2, l2 = q*r2+(1-q)*r, q*l2+(1-q)*l
    r = (a*r1+(1-a)*r2).exp()/RS
    l = (a*l1+(1-a)*l2)/LS
    if method == "logL":
        l = (a*l1.ln()+(1-a)*l2.ln()).exp()/LS
    return l, r, low[1], high[1]


def initial(grid, mass, method="linear"):
    l, r, _, _ = surface(grid, mass, method)
    return REIMERS*l*r/mass


def speeds(data):
    # Rates without eta, using the interval for the printed mass.
    w = REIMERS*(LS/(4*PI*SIGMA*RS**2)).sqrt()
    pad = D(10)**(D("3.5")*DELTA)
    result = {}
    for i, (l, _, tau, m) in data.items():
        k = w*D(10)**(D("1.5")*l-2*tau)
        result[i] = (k, k/(pad*(m+DELTA)), k*pad/(m-DELTA))
    return result


def direct(ids, mass, w0, age, rates, data, eta=ETA):
    # No later printed mass is used to predict the next one.
    t0, m, w = D(0), mass, w0
    errors = []
    for i in ids:
        t = dec(age[i])
        m -= eta*w*(t-t0)
        errors.append((abs(m-data[i][-1])/MICRO, i))
        w = rates[i][0]/m
        t0 = t
    return errors


def prefixes(ids, mass, wind, age, unit, data, rates):
    # Positive durations let us replace each w by its one-sided bound.
    # Collect the coefficient of EACH age error before extremizing.
    lo, hi = prev_lo, prev_hi = wind
    lower = upper = t0 = e0 = D(0)
    for i in ids:
        t, e = dec(age[i]), dec(unit[i])/2
        lower += lo*(t-t0)-e0*abs(prev_lo-lo)
        upper += hi*(t-t0)+e0*abs(prev_hi-hi)
        qmin, qmax = lower-lo*e, upper+hi*e
        check(qmax >= qmin > 0, ("unresolved cumulative loss", i))
        dm = mass-data[i][-1]
        yield (max(D(0), dm-DELTA)/qmax, (dm+DELTA)/qmin, i)
        t0, e0, prev_lo, prev_hi = t, e, lo, hi
        _, lo, hi = rates[i]


def summarize(name, entries):
    low, a = max((lo, i) for lo, hi, i in entries)
    high, b = min((hi, i) for lo, hi, i in entries)
    fail = [i for lo, hi, i in entries if lo > ETA or hi < ETA]
    print(name, "prefixes", len(entries), "miss eta=8.7", len(fail),
          "max lower", f"{low:.12f}", "at", a, "min upper", f"{high:.12f}", "at", b)
    return fail, low, high


def missing_test(age, unit, data, rates):
    # One unprinted state H in 629->630, with the next point 631 printed.
    # dm/w629 = v + (wH/w629-1)*y, v=t630-t629 and y=t630-tH.
    # The next accepted step is at most 1.2*y. No halving bands needed.
    i,j,k = 629,630,631
    v = dec(age[j]-age[i])
    pad = dec(unit[i]+unit[j])/2
    y = (dec(age[k]-age[j])-dec(unit[k]+unit[j])/2)/D("1.2")
    dm = data[i][3]-data[j][3]
    low = (dm-MICRO)/(ETA*rates[i][2])-v-pad
    high = (dm+MICRO)/(ETA*rates[i][1])-v+pad
    check(low < 0 < high and y>0, "missing bound")
    ratio = rates[j][1]/rates[i][2]
    # y <= 1.2*(v-y) places H at least 1/2.2 through the interval.
    interp = ratio**(1/D("2.2"))
    check(interp > 1+high/y, "smooth interpolation control")
    print("one hidden H, necessary wH/w629", f"{1+low/y:.12f}", f"{1+high/y:.12f}",
          "min geometric midpoint", f"{ratio.sqrt():.12f}",
          "min log-linear in time", f"{interp:.12f}")


def tail_test(label, ids, age, unit, data, rates):
    # Any nonnegative coefficients on the printed steps are allowed here.
    # Summing the actual positive rates weights their average by w_i*dt_i.
    # Bounding that denominator from below bounds the weighted mean eta.
    start, stop = STOP[label], ids[-1]
    check(len({data[i][-1] for i in range(start,stop+1)}) == 1, "plateau")
    def dt(i, sign):
        return dec(age[i+1]-age[i]+sign*(unit[i+1]+unit[i])/2)
    check(dt(start,-1)>0, "first interval")
    prev = ((data[start-1][-1]-data[start][-1]-MICRO)
            /(rates[start-1][2]*dt(start-1,1)))
    nex = MICRO/(rates[start][1]*dt(start,-1))
    qmin = -(rates[start][1]*dec(unit[start])+rates[stop-1][1]*dec(unit[stop]))/2
    for i in range(start,stop):
        qmin += rates[i][1]*dec(age[i+1]-age[i])
        if i > start:
            qmin -= abs(rates[i][1]-rates[i-1][1])*dec(unit[i])/2
    check(prev>100*nex and qmin>0, "tail separation")
    print("tail", label, "steps", stop-start, "previous eta >=", f"{prev:.10f}",
          "next eta <=", f"{nex:.10f}", "min drop factor", f"{prev/nex:.7f}")
    print("tail", label, "min loss at eta=8.7 [Msun]", f"{qmin*ETA:.12f}",
          "weighted mean eta upper", f"{MICRO/qmin:.12g}")


def run(args, grid=None):
    print(LICENSE)
    groups, age, unit = read(args.table)
    print("Table 1 SHA-256", DIGEST)
    if grid is None:
        grid = grid_rows(args.zip, args.zams)
    print(GRID, "SHA-256", CATALOG[GRID][-1])
    data = data_rows(args.table)
    rates = speeds(data)
    missing_test(age,unit,data,rates)
    all_entries, filtered, branch = [], [], []
    tails = []
    perturb = []
    for method in ("linear", "logL", "first_L_T"):
        early = []
        errors = []
        for label, rows in groups.items():
            mass = D(label)
            ids = [i for i in rows if i != 625]
            if mass < 2 and method != "linear":
                continue
            if method == "first_L_T":
                w = rates[ids[0]][0]/mass
                pad = D(10)**(D("3.5")*DELTA)
                wind = w/pad, w*pad
            else:
                w = initial(grid, mass, method)
                wind = w, w
            if method == "linear":
                l, r, a, b = surface(grid, mass)
                h = D(100000)/mass**D("2.5")/(2 if label == "1.5" else 1)
                delta = w*ETA*h/MICRO
                check(abs(h-dec(age[ids[0]])) < dec(unit[ids[0]])/2, ("first step", label))
                print("ZAMS", label, "surface lines", a, b, "L R step(yr) loss(micro-Msun)",
                      *(f"{v:.12f}" for v in (l, r, h, delta)))
                perturb.append(abs(initial(grid,mass,"qtest")/w-1))
                entries = list(prefixes(ids, mass, wind, age, unit, data, rates))
                all_entries.extend(entries)
                stop = STOP.get(label, ids[-1])
                filtered.extend(s for s in entries if s[-1] <= stop)
                tails.extend(i for i in ids if i > stop)
                if label == "1.5":
                    branch.append(list(prefixes([i for i in rows if i <= 625],
                                                mass, wind, age, unit, data, rates))[-1])
            else:
                entries = list(prefixes(ids[:100], mass, wind, age, unit, data, rates))
            if mass >= 2:
                early.extend(entries[:100])
                errs = direct(ids[:100], mass, w, age, rates, data)
                errors.extend(errs)
                if method == "linear":
                    print("direct", label, "within half", sum(x < D(".5") for x,i in errs),
                          "of", len(errs), "max", f"{max(errs)[0]:.10f}", "at", max(errs)[1])
        ok = sum(x < D(".5") for x, i in errors)
        print(method, "direct, 2 to 20 Msun", ok, "/", len(errors),
              "max error [micro-Msun]", f"{max(errors)[0]:.10f}", "at", max(errors)[1])
        fail, low, high = summarize(method+" 2..20 first 100", early)
        check(len(errors) == len(early) == 800, "prefix count")
        if method == "linear":
            check(ok == 800 and not fail and low < ETA < high, "positive control")
        else:
            check(fail and low > high, "negative control")
    print("max relative initial rate change in zone-weight test", f"{max(perturb):.6E}")
    failed, _, _ = summarize("ten main paths", all_entries)
    check(len(all_entries) == 19509 and len(failed) == 533 and failed == tails,
          "failure locations")
    for label, stop in STOP.items():
        print("failure range incl.", label, stop+1, groups[label][-1])
        tail_test(label, groups[label], age, unit, data, rates)
    check(len(branch) == 1 and branch[0][2] == 625, "side branch")
    summarize("side branch", branch)
    fail, low, high = summarize("all except two tails, incl. side branch", filtered+branch)
    check(not fail and low < ETA < high, "cumulative control")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path)
    options(cli)
    with localcontext() as ctx:
        ctx.prec = 60
        run(cli.parse_args())
