#!/usr/bin/env python3
"""Rounded versus truncated fields of the IOP Table 1 revision1.
Original work by dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Python 3.9+ with adjacent bands.py, free_eta.py, zams.py and release.py.
No external data other than the local table. Two exclusions use fractions.
"""
import argparse
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from bands import DIGEST, HI, LICENSE, check, read
from free_eta import LN10, log_ratio
from zams import G, LS, MS, PI, SIGMA, MICRO, data_rows


def ages(groups, t, u):
    # Ages are positive. Truncate to the precision of each normalized field.
    # Work with closed intervals for necessary inequalities.
    outside = []
    for label, ids in groups.items():
        path = [i for i in ids if i != 625]
        for i,j,k in zip(path,path[1:],path[2:]):
            long_first = t[j]+u[j]-t[i]
            short_next = t[k]-t[j]-u[j]
            excess = short_next-HI*long_first
            if excess > 0:
                outside.append(j)
                print("truncated ages", label, i,j,k, "max first", long_first,
                      "min next", short_next, "excess [yr]", excess,
                      "growth >=", f"{float(short_next/long_first):.12f}")
    check(620 in outside, "age counterexample")
    print("failing centers", outside)


def logs(groups, data):
    # A column-wide rule, nearest (N) or toward zero (Z), for each of
    # log(L), log(g), log(T). Allow a full last mass unit in either direction.
    k = (4*PI*SIGMA*G*MS/LS).log10()
    print("K (r7385 constants)", f"{k:.15f}")
    bounds = {}
    for i, (l,g,t,m) in data.items():
        check(l*g != 0 and t > 0, "zero or negative temperature log")
        h = l+g-4*t-k
        lower = (h-(m+MICRO).log10())/MICRO-3
        upper = (h-(m-MICRO).log10())/MICRO+3
        bounds[i] = lower,upper,(1 if l>0 else -1),(1 if g>0 else -1)
    for a,b,c in product((0,1),repeat=3):
        parts = []
        for i,(lo,hi,s,r) in bounds.items():
            shift = D(s*a+r*b-4*c)/2
            parts.append((lo+shift,hi+shift,i))
        x, ix = max((l,i) for l,h,i in parts)
        y, iy = min((h,i) for l,h,i in parts)
        fail = [i for l,h,i in parts if l > 0 or h < 0]
        focus = [i for i in fail if 570 <= i <= 1366]
        print("".join("NZ"[j] for j in (a,b,c)), "K offsets [micro-dex] max lower",
              f"{x:.10f}", ix, "min upper", f"{y:.10f}", iy,
              "miss r7385", len(fail), "on 1.5", len(focus))
        check(bool(focus) == bool(a or b or c), "fixed K result")
        check((x>y) == bool(a or b), "common K result")
    for i in (976,770):
        lo, hi, s, r = bounds[i]
        check(s == r == 1, "signs")
        print("NNN offset range", i, f"{lo:.12f}", f"{hi:.12f}")

    # Constant-free, rational check at two 20 Msun rows. With Z for g
    # they shift apart by one unit, regardless of the choices for L and T.
    i,j = 17651,19494
    check(i in groups["20.0"] and j in groups["20.0"], "track")
    a,b,c,m = map(F,data[i])
    x,y,z,n = map(F,data[j])
    check(a>0 and b>0 and c>0 and x>0 and y<0 and z>0 and m>n, "signs")
    ma, mb = m+F(MICRO), n-F(MICRO)
    ln_lo,ln_hi = log_ratio((ma+mb)/(ma-mb))
    # Half widths of each log combination sum to 3 units. Opposite
    # gravity signs reduce the 6-unit separation allowance to 5.
    d = (a+b-4*c-x-y+4*z)*10**6-5
    gap_min = d-ln_hi*10**6/LN10[0]
    gap_max = d-ln_lo*10**6/LN10[1]
    check(F("0.56298") < gap_min <= gap_max < F("0.56299"), "disjoint intervals")
    print("20 Msun, Z gravity, ANY common K: positive gap [micro-dex]",
          f"{float(gap_min):.12f}", "at", i,j)


def main(p):
    with localcontext() as ctx:
        ctx.prec = 50
        print(LICENSE)
        groups,t,u = read(p)
        print("Table 1 SHA-256", DIGEST)
        ages(groups,t,u)
        logs(groups,data_rows(p))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", type=Path)
    main(cli.parse_args().table)
