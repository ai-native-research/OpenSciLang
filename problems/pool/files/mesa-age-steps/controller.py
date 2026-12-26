#!/usr/bin/env python3
"""Numerical inversion of the scalar order-one H211B filter in MESA r7385.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
The maximum incoming error ratio is free except for explicit test pins.
This does not show that a stellar calculation would produce the required
inputs, or that any actual attempt failed.
"""
from fractions import Fraction as F
from math import atan, exp, log, pi, tan

from bands import LO, HI, check


def limit(x):
    return 1+10*atan((x-1)/10)


def inverse(z):
    return 1+10*tan((z-1)/10)


def alternating():
    # An interior factor admits neither halving nor clipping in this model.
    # With alternating 1.19, 1/1.19 the two alternating right-hand sides
    # differ by far more than the bounded y range after nine pairs.
    a = 1.19
    c = 4*log(inverse(a))-log(a)
    d = 4*log(inverse(1/a))+log(a)
    available = log(1+5*pi)-log(limit(0))
    check(9*(c-d) > available, "negative control")
    print("alternating factors 1.19, 1/1.19; 9 interior pairs require span",
          f"{9*(c-d):.9f}", "vs available", f"{available:.9f}")


def block(rows, t, first_dt, half, hold, fixed=None):
    # rows lists the decision points, with 'first_dt' ending at rows[0].
    # The first controller in each block uses the no-history law.
    lower, upper = log(limit(1/100)), log(limit(100))
    windows, record = [], []
    prev = first_dt
    for n, i in enumerate(rows):
        if i == 625:
            step = 4*(t[626]-t[624])       # proposed, failed beyond row 625
        else:
            step = t[i+1]-t[i]
        f = step/prev*(2 if i in half else 1)
        ceiling = F(1) if i in hold else HI
        check(LO <= f <= ceiling, ("proposal", i))
        below, above = f == LO, f == ceiling
        if n == 0:
            h = log(limit(float(f)))
            history = None
            left, right = (lower if below else h), (upper if above else h)
        else:
            history = float(prev/older)
            h = 4*log(inverse(float(f)))+log(history)
            l, r = windows[-1]
            left = lower if below else max(lower,h-r)
            right = upper if above else min(upper,h-l)
        if fixed and i in fixed:
            pin = log(limit(1/fixed[i]))
            left, right = max(left,pin), min(right,pin)
        check(left <= right+1e-12, ("empty controller window",i))
        windows.append((left,right))
        record.append((i,h,history,below,above,float(f),float(ceiling)))
        older, prev = prev, step

    y = sum(windows[-1])/2
    selected = [y]
    for rec, (l, r) in zip(reversed(record[1:]), reversed(windows[:-1])):
        i, h, _, below, above, _, _ = rec
        if not below:
            l = max(l,h-y)
        if not above:
            r = min(r,h-y)
        check(l <= r+1e-11, ("controller backtrack",i))
        y = (l+r)/2
        selected.append(y)
    ratio = [1/inverse(exp(y)) for y in reversed(selected)]
    check(min(ratio)>=0.01-1e-12 and max(ratio)<100.0001, "error ratio out of range")
    if fixed:
        check(all(abs(ratio[rows.index(i)]-v)<1e-10 for i,v in fixed.items()),
              "fixed controller input")
    error = []
    for n, (i, _, history, _, _, requested, ceiling) in enumerate(record):
        if not n:
            suggested = 1/ratio[n]
        else:
            # Forward formula, using the reconstructed positive scalar inputs.
            suggested = limit(limit(1/ratio[n])**.25 * limit(1/ratio[n-1])**.25
                              * history**(-.25))
        clipped = min(ceiling,max(.8,suggested))
        error.append(abs(clipped-requested))
    check(max(error)<1e-10, "scalar forward test")
    return ratio, error


def temperature_test(t, e):
    # At 624 let the Teff limit alone supply the maximum input ratio.
    # Compare to the equally possible case where a different test dominates.
    rows = list(range(570,626))
    def run(pins):
        return block(rows,t,t[570],set(),set(),pins)[0]
    current = rows.index(624)
    free = run(None)
    fixed = run({624:e})
    history = float((t[624]-t[623])/(t[623]-t[622]))
    need = 1/inverse(inverse(.8)**4*history/limit(1/e))
    factor = limit((limit(1/e)/history)**.25)
    check(1.2923 < e < 1.2925 and free[current]>e and
          fixed[current-1]>=need-1e-10 and .896<factor<.897, "temperature control")
    try:
        run({623:1.,624:e})
    except ValueError as exc:
        if exc.args != (("empty controller window",624),):
            raise
    else:
        raise ValueError("missed contradictory temperature test")
    print("E624 from Teff only", f"{e:.10f}", "requires E623 >=",
          f"{need:.10f}", "example E623",f"{fixed[current-1]:.10f}")
    print("with E623=1, predicted factor", f"{factor:.10f}", "cannot give 0.8",
          "alternative E624 (other constraint)",f"{free[current]:.10f}")


def independent_starts(t):
    # First segment ends at 625. In an independent continuation from
    # 624, prescribe the small initial step externally. Require no backup,
    # no failed proposal beyond 625, and no artificial hold after 626.
    r1,e1 = block(list(range(570,625)),t,t[570],set(),set())
    r2,e2 = block(list(range(626,1366)),t,t[626]-t[624],{630,631},set())
    check(len(r1)+len(r2)==795 and all(abs(v-1)<1e-12 for v in r2[:4]),
          "two continuations")
    print("independent continuation from 624: supplied dt [yr]",
          f"{float(t[626]-t[624]):.6f}", "first four scalar inputs 1",
          "no backup hold, max factor residual < 1e-10")


def check_missing(t, hidden):
    # Insert H after 629. Renumber the old rows 630..1366 by +1 here only.
    # Keep 626..629 under backup hold. Move a halving from 630 to 629.
    path = {i+(i>=630): v for i,v in t.items()}
    path[630] = hidden
    r,e = block(list(range(626,1367)),path,t[626]-t[624],
                {629,632},set(range(626,630)))
    print("hidden-row scalar controller after backup", len(r), "max factor residual < 1e-10")


def verify(ids, times, halved):
    half = set(halved)
    if 625 in times:
        r, e = block(list(range(570,626)),times,times[570],half,set())
        # After backup, dt_limit_ratio_old=0 and the first step is reset.
        r2, e2 = block(list(range(626,1366)),times,times[626]-times[624],
                       half,set(range(626,630)))
        r.extend(r2)
        e.extend(e2)
    else:
        r,e = block(ids[:-1],times,times[ids[0]],half,set())
    check(len(r)==len(ids)-1, "controller coverage")
    print("scalar controller proposals", len(r), "input range",
          f"{min(r):.8f}", f"{max(r):.8f}", "max factor residual < 1e-10")


if __name__ == "__main__":
    alternating()
