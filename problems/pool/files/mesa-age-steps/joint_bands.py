#!/usr/bin/env python3
"""Check both time-step bounds, masses, and surface identities simultaneously.
Original implementation by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Use Python 3.9+ with bands.py, zams.py, release.py and the local IOP table.
The mass at the first printed row is predicted from a zero-age surface,
without fitting an offset. This solver uses reachable polygons in time
and step length. It does not call MESA or reconstruct a stellar interior.
"""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

from bands import DIGEST, HALF, HI, LICENSE, LO, NORMAL, ONCE, check, feasible, read

from controller import alternating, check_missing, independent_starts, temperature_test, verify as check_control
from release import grid_rows, options, GRID as ZAMS, CATALOG
from zams import G, MS, RS, LS, SIGMA, PI, ETA, MICRO, STOP, data_rows, dec, initial

# Only used in the search, never as tolerances in validation.
PAD = F(498, 1000)
GRID = 10**9


# Imposed geometric prefix lengths. A one-point prefix needs a virtual
# t=0 to constrain the second step.
LENGTH = dict(zip(("1.0","1.5","2.0","2.5","3.0","5.0","7.0","10.0","15.0","20.0"),
                  (51, 55, 24, 23, 1, 19, 1, 2, 1, 2)))
HALVED = (630, 631, 8337, 11105)


def prefix(rows, label):
    h = F(round(D(100000)/D(label)**D("2.5")/(2 if label == "1.5" else 1), 12))
    t = {i: h*(HI**n-1)/(HI-1) for n, i in enumerate(rows[:LENGTH[label]], 1)}
    if label == "1.5":
        for i in range(626, 631):
            t[i] = t[624]+(i-625)*F(4, 25)*(t[624]-t[623])
    return t, max(t)


def off(i):
    return STOP["5.0"] <= i < 8818 or STOP["7.0"] <= i < 11393


def logs(i, m, data, K):
    # Two corrections that preserve both surface equations. The second is
    # a fitted fraction of spare space in the L and g bins for 7 and 20.
    l, g, tau, _ = data[i]
    z = (K+m.log10()+4*tau-l-g)/6
    f = 0
    if 8819 <= i <= 11393:
        f = D("-0.10")
    if 16522 <= i <= 19532:
        f = D("0.03") if i < 18600 else D("-0.14") if i < 19150 else 0
    v = f*(MICRO/2-abs(z))*2/3  # log10(rate) changes by 1.5*v
    return l+z+v, g+z-v, tau-z


def rate(i, m, data, K, eta, tail_eta=D(0)):
    # Search by the radius implied by g. The independent check uses T.
    if off(i):
        eta = tail_eta
        if eta == 0:
            return D(0)
    l, g, _ = logs(i, m, data, K)
    radius = (G*MS*m/D(10)**g).sqrt()
    return eta*D("4e-13")*D(10)**l*(radius/RS)/m


def solve(rows, label, age, unit, data, K, mass0):
    front, anchor = prefix(rows, label)
    virtual = anchor == rows[0]
    tail = ([0]+rows) if virtual else rows[rows.index(anchor)-1:]
    bands = {i: ONCE if i in HALVED else NORMAL for i in rows}
    t = {i: front.get(i, age[i]) for i in rows}
    # Small linear preference inside a bin for the backwards path search.
    bias = F(-18, 100) if label == "1.5" else F(0)
    target = {i: age[i]+bias*unit[i]*F(rows[-1]-i, rows[-1]-anchor) for i in rows}
    if virtual:
        target[0] = front[0] = F(0)
    # Given provisional t, m, hold each start point fixed to propose an end
    # window. A failed search is not a proof of exclusion.
    steps = {"10.0": 10, "15.0": 12, "20.0": 8}.get(label, 5)
    for _ in range(steps):
        m = mass0
        limits = {i: (v, v) for i, v in front.items()}
        for i, j in zip(rows, rows[1:]):
            w = rate(i, m, data, K, ETA)
            m -= w*dec(t[j]-t[i])
            if j <= anchor:
                continue
            err = m-data[j][3]
            lo, hi = age[j]-PAD*unit[j], age[j]+PAD*unit[j]
            if w == 0:
                limits[j] = lo, hi
                continue
            a = max(lo, t[j]+F((err-dec(PAD)*MICRO)/w))
            b = min(hi, t[j]+F((err+dec(PAD)*MICRO)/w))
            a, b = (F(round(v*GRID), GRID) for v in (a, b))
            if a > b:
                a = b = min(hi, max(lo, (a+b)/2))
            limits[j] = (a, b)
            # Reduce alternating step noise near coarse printed intervals.
            if 13400 <= j <= 13550:
                target[j] = (age[j-1]+2*age[j]+age[j+1])/4+unit[j]/25
            if 15770 <= j <= 16160:
                target[j] = (a+b)/2
        t.update(feasible(tail, limits, bands, target))
    t.pop(0, None)
    if label == "1.5":
        t[625] = t[630]
    return t


def forward(rows, t, data, K, mass0, eta, tail_eta=D(0)):
    masses = {rows[0]: mass0}
    for i, j in zip(rows, rows[1:]):
        m = masses[i]
        masses[j] = m-rate(i, m, data, K, eta, tail_eta)*dec(t[j]-t[i])
    if 625 in t:
        masses[625] = masses[624]-rate(624, masses[624], data, K, eta)*dec(t[625]-t[624])
    return masses


def validate(ids, t, masses, data, age, unit, K, eta, tail_eta=D(0)):
    check(set(ids) == set(t) == set(masses), "coverage")
    winds, errors = {}, []
    for i in ids:
        m = masses[i]
        printed = data[i][3]
        l, g, tau = logs(i, m, data, K)
        # Second computation: Stefan-Boltzmann radius, derived gravity and
        # Reimers loss directly. No proposed time or mass window is reused.
        lum = D(10)**l
        r = (LS*lum/(4*PI*SIGMA*D(10)**(4*tau))).sqrt()
        check(abs((G*MS*m/(r*r)).log10()-g) < D("1e-55"), ("radius", i))
        winds[i] = (tail_eta if off(i) else eta)*D("4e-13")*lum*r/(RS*m)
        age_err = abs(t[i]-age[i])/unit[i]
        mass_err = abs(m-printed)/MICRO
        log_err = max(abs(a-b) for a,b in zip((l,g,tau), data[i]))/MICRO
        check(age_err < HALF and max(mass_err, log_err) < D("0.5"), ("bin", i, age_err, mass_err, log_err))
        check(D(format(dec(t[i]), ".6E")) == dec(age[i]), ("printed age", i))
        check(all(D(format(x, ".6f")) == y for x, y in zip((l,g,tau,m), data[i])),
              ("printed surface", i))
        errors.append((dec(age_err), mass_err, log_err))
    paths = [[i for i in ids if i != 625]]
    if 625 in t:
        paths.append([i for i in ids if i <= 625])
    edges, counts = set(), {}
    for path in paths:
        prev = None
        for i, j in zip(path, path[1:]):
            dt = t[j]-t[i]
            check(dt > 0 and (masses[i] == masses[j] if off(i) and not tail_eta else masses[i] > masses[j]),
                  ("order", i, j))
            check(abs(masses[i]-masses[j]-winds[i]*dec(dt)) < D("1e-55"),
                  ("wind", i, j))
            if prev is not None:
                ratio = dt/prev
                if (i, j) == (624, 626):
                    name = "reset"
                    check(ratio <= HI, "reset growth")
                else:
                    name = "normal" if LO <= ratio <= HI else "half"
                    if name == "half":
                        check(LO <= 2*ratio <= HI, ("ordinary bands", i, j))
                    if 626 <= i <= 629:
                        check(ratio <= 1, "holding cannot increase dt")
                counts[i, j] = name
            prev = dt
            edges.add((i, j))
    check(len(edges) == len(ids)-1 and len(counts) == len(ids)-2, "edge total")
    if 625 in t:
        big = t[625]-t[624]
        proposed = 4*(t[626]-t[624])
        check(big == LO*(t[624]-t[623]) and LO*big <= proposed <= HI*big,
              "hypothesized first backup")
    return [max(column) for column in zip(*errors)], counts


def printed_fields(time, l, g, tau, m):
    # IOP columns 6..56 inclusive, including four spaces separating fields.
    # Decimal's E formatting does not zero-pad the exponent as the table does.
    a, b = format(time, ".6E").split("E")
    return (f"{a}D{int(b):+03d} {l:9.6f} {g:9.6f} "
            f"{tau:8.6f} {m:9.6f}").encode("ascii")


def byte_check(raw, ids, t, masses, data, K):
    for i in ids:
        m = masses[i]
        fields = printed_fields(dec(t[i]), *logs(i,m,data,K), m)
        check(len(fields)==51 and fields==raw[i-1][5:56], ("printed bytes 6..56",i))


def surface_limits(groups,data):
    # Check three r7385 soft limits using the most permissive endpoints of
    # the printed bins. The default hard limits for these tests are off.
    edges = [(i,j) for ids in groups.values() for i,j in zip(ids,ids[1:]) if i!=625]
    edges.append((624,626))
    temp, lum, mass = [], [], []
    for i,j in edges:
        l,_,a,m = data[i]
        h,_,b,n = data[j]
        temp.append(((abs(a-b)+MICRO)/D(".01"),i,j))
        lum.append(((abs(l-h)+MICRO)/D(".1"),i,j))
        change = ((max(m,n)+MICRO/2)/(min(m,n)-MICRO/2)).log10()
        mass.append((change/D(".005"),i,j))
    temp.sort(reverse=True)
    check(len(edges)==19500 and temp[0]==(D("1.2925"),623,624)
          and temp[1][0]<1 and max(lum)[0]<1 and max(mass)[0]<1,
          "surface soft limits")
    print("soft limits, edges",len(edges),"Teff only exceedance 623->624",
          "range 1.2923..1.2925")
    print("max upper ratio logL, logT (other), logM",
          *(f"{r[0]:.9f}" for r in (max(lum),temp[1],max(mass))))


def free_age_branch(t, masses, data, K):
    # Counterfactual: forget ONLY t625 and permit an earlier-in-file child
    # of 629. Keep every other state, and all the surface fields of 625.
    # This replaces one edge. It does not insert 625 into a serial path.
    i,a,b = 629,625,630
    v = rate(i,masses[i],data,K,ETA)
    d = (F(masses[i])-F(masses[a]))/F(v)
    tstar = t[i]+d
    f = d/(t[i]-t[628])
    check(LO <= f <= HI and t[i]<tstar<t[b], "terminal sibling order")
    check(abs(masses[i]-masses[a]-v*dec(d))<D("1e-55"),"terminal sibling loss")
    check(abs(masses[i]-masses[b]-v*dec(t[b]-t[i]))<D("1e-55"),"sibling reference")
    # 624->626 now requires its own reset or externally supplied first step.
    # The extra 629->625 is a separate continuation from 629.
    print("FREE AGE ONLY: 629 -> (625,630), age625 [yr]", f"{dec(tstar):.8f}",
          "factor after 629",f"{float(f):.10f}","difference from printed [yr]",
          f"{dec(tstar)-D(2328205000):.3f}")


def missing_row(t, masses, data, K):
    # Counterexample when ONE unprinted intermediate state is allowed.
    # Split 629->630 into two equal durations. Keep every printed state.
    i, j = 629, 630
    time = (t[i]+t[j])/2
    m = (masses[i]+masses[j])/2
    q = (m/masses[i]).log10()
    l, g, tau = logs(i, masses[i], data, K)
    # L scales as Q^(3/5), R as Q^(2/5), where Q=m/m_i. This keeps LR/m
    # constant while g scales as Q^(1/5) and Teff scales as Q^(-1/20).
    lh, gh, th = l+3*q/5, g+q/5, tau-q/20
    r = (D(10)**lh*LS/(4*PI*SIGMA*D(10)**(4*th))).sqrt()
    check(abs((G*MS*m/r**2).log10()-gh) < D("1e-55"), "hidden gravity")
    wh = ETA*D("4e-13")*D(10)**lh*r/(RS*m)
    wi = rate(i, masses[i], data, K, ETA)
    check(abs(masses[i]-m-wi*dec(time-t[i])) < D("1e-55"), "hidden first half")
    check(abs(m-masses[j]-wh*dec(t[j]-time)) < D("1e-55"), "hidden second half")
    _, gj, tj = logs(j, masses[j], data, K)
    check(g > gh > gj and tau < th < tj and lh < l,
          "hidden state directions")
    points = [t[628], t[i], time, t[j], t[631]]
    steps = [b-a for a, b in zip(points, points[1:])]
    ratios = [b/a for a, b in zip(steps, steps[1:])]
    for v, (lo, hi) in zip(ratios, (ONCE, NORMAL, NORMAL)):
        check(lo <= v <= hi, "hidden timing band")
    check_missing(t, time)
    print("ONE hidden row: 629 -> H -> 630. No change to printed states.")
    print("H age [yr], mass [Msun], logL, logg, logT",
          f"{dec(time):.6f}", *(f"{x:.12f}" for x in (m, lh, gh, th)))
    print("H logL minus 629 [dex]", f"{lh-l:.12f}",
          "successive step ratios", *(f"{float(v):.10f}" for v in ratios))


def run(args, grid=None):
    table = args.table
    groups, age, unit = read(table)
    if grid is None:
        grid = grid_rows(args.zip, args.zams)
    data = data_rows(table)
    K = (4*PI*SIGMA*G*MS/LS).log10()
    print(LICENSE)
    print("Table 1 SHA-256", DIGEST)
    print(ZAMS, "SHA-256", CATALOG[ZAMS][-1])
    alternating()
    surface_limits(groups,data)
    pair = ("1.0", "1.5")
    totals = [0, 0, 0]
    for label in (pair if args.pair else groups):
        ids = groups[label]
        fork = label == "1.5"
        rows = [i for i in ids if i != 625]
        w0 = initial(grid, D(label))
        h = dec(prefix(rows, label)[0][ids[0]])
        m0 = D(label)-w0*ETA*h
        print("first printed mass from ZAMS", label, f"{m0:.15f}")
        times = solve(rows, label, age, unit, data, K, m0)
        check(LO <= (times[rows[1]]-times[rows[0]])/times[rows[0]] <= HI,
              "step ratio at first row")
        totals[0] += len(ids)
        totals[1] += len(ids)-1
        totals[2] += sum(off(i) for i in rows[:-1])
        for offset in ([0, -30, 30] if fork else [0]):
            # A smaller fifth step or a larger first step. Preserve the common
            # prefix, the large step, and every age at and after 631.
            t = times.copy()
            if fork:
                for i in range(626, 631):
                    if offset > 0 or i == 630:
                        t[i] += offset
                check(t[630]-t[625] == offset, "true end-time difference")
            masses = forward(rows, t, data, K, m0, ETA)
            peaks, counts = validate(ids, t, masses, data, age, unit, K, ETA)
            print("track", label, "states", len(t), "edges", len(ids)-1,
                  "normal", list(counts.values()).count("normal"),
                  "halved", [k for k,v in counts.items() if v == "half"],
                  "reset", [k for k,v in counts.items() if v == "reset"])
            check_control(ids, t, HALVED)
            print("max |offset| in age, mass and logs [last digit]",
                  *(f"{x:.10f}" for x in peaks))
            if fork:
                p = 4*(t[626]-t[624])/(t[625]-t[624])
                print("t630-t625 [yr]", offset, "p/D", f"{float(p):.12f}",
                      "m625-m630 [micro-Msun]", f"{(masses[625]-masses[630])/MICRO:.9f}")
                if offset == 0:
                    teff = [logs(i,masses[i],data,K)[2] for i in (623,624)]
                    temperature_test(t, float(abs(teff[0]-teff[1])*100))
                    free_age_branch(t, masses, data, K)
                    independent_starts(t)
                    missing_row(t, masses, data, K)
                    for i in range(623,632):
                        print("witness", i, "age [yr]", f"{dec(t[i]):.8f}",
                              "mass [Msun]", f"{masses[i]:.13f}")
            if label in STOP:
                # The same ages also admit a strictly positive tail loss.
                weak = D("1e-8")
                alt = forward(rows, t, data, K, m0, ETA, weak)
                validate(ids, t, alt, data, age, unit, K, ETA, weak)
                lost = alt[STOP[label]]-alt[rows[-1]]
                print("also passed with tail eta", weak, "loss [Msun]", f"{lost:.10E}")
                check(0 < lost < MICRO, "positive loss")
            # Confirm that even a common scale is not uniquely recovered.
            if label not in pair:
                continue
            for other in (D("8.69999999"), D("8.70000001")):
                m = forward(rows, t, data, K, D(label)-w0*other*h, other)
                validate(ids, t, m, data, age, unit, K, other)
        if label in pair:
            print("also passed eta=8.69999999 and 8.70000001 at the same times")
    check(totals == ([1344, 1342, 0] if args.pair else [19510, 19500, 533]), "total coverage")
    print("matched IOP bytes 6..56 on every base row; fields, bytes", 5*totals[0], 51*totals[0])
    print("distinct printed states, edges, zero-loss edges", *totals)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path)
    cli.add_argument("--pair", action="store_true", help="only 1.0 and 1.5")
    options(cli)
    with localcontext() as ctx:
        ctx.prec = 80
        run(cli.parse_args())
