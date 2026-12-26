#!/usr/bin/env python3
"""Recompute Table 1 diagnostics. Python 3.9+ standard library, CC BY 4.0, dainuofei.
Input is read only. With no positional argument, read the IOP file over HTTPS.
See the accompanying record for units, assumptions, sources and limitations.
"""
import argparse
import hashlib
from collections import defaultdict
from decimal import Decimal as D, getcontext
from functools import lru_cache
from itertools import groupby
from pathlib import Path
from typing import NamedTuple
from urllib.request import urlopen

getcontext().prec = 36
URL = ("https://content.cld.iop.org/journals/2515-5172/9/11/325/"
       "revision1/rnaasae244dt1_mrt.txt")
SHA = "998525b4f4ecf7379e47b2221218401a723becc58cffe3da867ca29e16c1b64f"
HALF, U, TEN = D(".5"), D("1e-6"), D(10)
# CGS constants from MESA r7385 const/public/const_def.f90.
PI = D("3.141592653589793115997963468544185161590576171875")
G, MS, RS, LS, SIG = map(D, ("6.67428e-8", "1.9892e33", "6.9598e10", "3.8418e33", "5.670400e-5"))
K = (4*PI*G*MS*SIG/LS).log10()
W = D("4e-13")*(LS/(4*PI*SIG*RS**2)).sqrt()


class Row(NamedTuple):
    line: int
    track: D
    age: D
    lum: D
    grav: D
    temp: D
    mass: D
    beta: D

    @property
    def unit(self):  # one unit of the final printed age digit, in years
        return D(1).scaleb(self.age.as_tuple().exponent)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parse(raw):
    # IOP byte numbers are one-based, inclusive. Independently compare tokenization.
    spans = [(1, 4), (6, 17), (19, 27), (29, 37), (39, 46), (48, 56), (58, 65)]
    lines = raw.splitlines()
    require(len(lines) > 22 and lines[21] == b"-"*80, "unexpected Table 1 header")
    groups = defaultdict(list)
    for num, line in enumerate(lines[22:], 23):
        tokens = [line[a-1:b].strip() for a, b in spans]
        require(len(line) == 65 and tokens == line.split(), f"bad columns at {num}")
        row = Row(num, *(D(v.decode("ascii").replace("D", "E")) for v in tokens))
        require(all(x.is_finite() for x in row[1:]), f"non-finite at {num}")
        groups[row.track].append(row)
    return groups


def pairs(rows):
    return list(zip(rows, rows[1:]))


def scan(groups):
    """One-based indices everywhere. Ignore resets between initial masses."""
    print("Track | n | physical lines | age down | flat | repeated keys | mass up")
    keys = []
    for track, rows in groups.items():
        ages = defaultdict(list)
        for i, row in enumerate(rows, 1):
            ages[row.age].append((i, row))
        repeated = [v for v in ages.values() if len(v) > 1]
        edges = pairs(rows)
        down = [(a.line, b.line, b.age-a.age) for a, b in edges if a.age > b.age]
        flat = sum(a.age == b.age for a, b in edges)
        up = sum(a.mass < b.mass for a, b in edges)
        print(track, len(rows), f"{rows[0].line}-{rows[-1].line}", len(down), flat,
              len(repeated), up)
        for a, b, dt in down:
            print(f"  backwards {a}->{b} dt={dt:f} yr")
        keys.extend(repeated)
    print("total rows", sum(map(len, groups.values())), "within-track pairs",
          sum(len(s)-1 for s in groups.values()))
    print("Age collisions. Track, yr, (file, data, track) rows, first - second in logL, logg, logT, M, beta")
    for hits in keys:
        a, b = hits[0][1], hits[1][1]
        print(a.track, f"{a.age:f}", [(r.line, r.line-22, ix) for ix, r in hits],
              *(f"{x-y:+.6f}" for x, y in zip(a[3:], b[3:])))
    return keys


def order_checks(rows, a, b):
    keep = [x for x in rows if x != a]
    print("1.5: beta values and signed relative gap (denominator = later row)",
          a.beta, b.beta, f"{(a.beta-b.beta)/b.beta:.8f}")
    print("1.5: printed ages [yr] around the conflict", *(f"{x.age:f}" for x in rows
          if a.line-1 <= x.line <= b.line+1))
    print("After omitting the first collision row: non-increasing ages, mass increases",
          sum(x.age >= y.age for x, y in pairs(keep)),
          sum(x.mass < y.mass for x, y in pairs(keep)))
    print("brackets of the first row in the remaining sequence (individual columns)")
    for key in ("mass", "grav", "lum", "temp", "beta"):
        v = getattr(a, key)
        fits = [(x.line, y.line) for x, y in pairs(keep)
                if (getattr(x, key)-v)*(getattr(y, key)-v) < 0]
        x = keep[keep.index(b)-1]
        fraction = (v-getattr(x, key))/(getattr(b, key)-getattr(x, key))
        print(key, fits, "linear age between last neighbor and second row",
              f"{x.age+(b.age-x.age)*fraction:.1f}")
    print("all earlier/later inversions", [(x.line, y.line) for k, x in enumerate(rows)
                                          for y in rows[k+1:] if x.age > y.age])
    print("steps in file order around the collision: lines, dt [yr], mass lost [1e-6 Msun]")
    for x, y in pairs(rows):
        if a.line-2 <= x.line <= b.line:
            print(x.line, y.line, f"{y.age-x.age:f}", f"{(x.mass-y.mass)/U:f}")


# Explicit Reimers-shaped loss from the FIRST state of a step, per unit eta.
@lru_cache(None)
def factor(r):
    return W * TEN**(D("1.5")*r.lum-2*r.temp)


@lru_cache(None)
def stretch(h):
    return TEN**(D("3.5")*h)


def wind(r, h=0):
    # h is a signed shift. +h chooses high L, low T and low M.
    return factor(r)*stretch(h)/(r.mass-h)


def eta_range(x, y, e=HALF, rule="start"):
    """Outer interval only. Nonpositive time or loss cannot represent a forward step."""
    h = e*U
    dt, pad = y.age-x.age, e*(x.unit+y.unit)
    loss = x.mass-y.mass
    if dt+pad <= 0 or loss+2*h <= 0:
        return D("Infinity"), D("-Infinity")

    def rate(sign):
        if rule == "start":
            return wind(x, sign*h)
        if rule == "end":
            return wind(y, sign*h)
        return (wind(x, sign*h)+wind(y, sign*h))/2

    lower = max(D(0), loss-2*h)/(dt+pad)/rate(1)
    upper = (loss+2*h)/(dt-pad)/rate(-1) if dt > pad else D("Infinity")
    return lower, upper


def calibrate(edges, e=HALF, rule="start"):
    bounds = [eta_range(x, y, e, rule) for x, y in edges]
    return max(a for a, b in bounds), min(b for a, b in bounds)


def accepted(x, y, eta, rule="start"):
    lo, hi = eta_range(x, y, rule=rule)
    return lo <= eta <= hi


def controls(groups, reference, test):
    lo, hi = calibrate(reference)
    # Pick the only multiple of 0.1 in the reference interval.
    eta = (10*lo).to_integral_value(rounding="ROUND_CEILING")/10
    require(eta <= hi < eta+D(".1"), "reference no longer selects a unique tenth")
    print(f"\neta (one decimal selected on 1.0) = {eta}")
    print("reference / unaffected 1.5: track rule n passes at eta, max lower, min upper")
    for name, edges in (("1.0", reference), ("1.5", test)):
        for rule in ("start", "end", "trapezoid"):
            low, high = calibrate(edges, rule=rule)
            print(name, rule, len(edges), sum(accepted(x, y, eta, rule) for x, y in edges),
                  f"{low:.9f}", f"{high:.9f}")
    print("full-panel failures (inclusive runs of starting lines), number with equal printed mass")
    rejected = 0
    for track, rows in groups.items():
        bad = [(x, y) for x, y in pairs(rows) if not accepted(x, y, eta)]
        rejected += len(bad)
        if bad:
            for _, items in groupby(enumerate(bad), lambda k: k[1][0].line-k[0]):
                run = [p for i, p in items]
                print(track, run[0][0].line, run[-1][0].line, len(run),
                      sum(x.mass == y.mass for x, y in run))
    print("total failed", rejected)
    # Count the initial runs for a separate test of the geometric timestep model.
    for tr, rows in groups.items():
        h = D(100000)/tr**D("2.5")
        if tr == D("1.5"):
            h *= HALF
        n = 0
        age = D(0)
        for row in rows:
            age += h
            if abs(age-row.age) > row.unit*HALF:
                break
            n += 1
            h *= D("1.2")
        print("length of geometric age prefix", tr, n)
    # Stress test: hide each middle point in a contiguous triple outside the target.
    jumps = [(x, y, v) for (x, y), (u, v) in pairs(test) if y == u]
    for cutoff in (0, 100*U, 1000*U):
        subset = [(x, v) for x, y, v in jumps if min(x.mass-y.mass, y.mass-v.mass) >= cutoff]
        print(f"omit one intermediate 1.5 row, both losses >= {cutoff/U:.0f} micro-Msun:",
              len(subset), "detected", sum(not accepted(x, v, eta) for x, v in subset))
    return eta


def duration(x, y, scale, e):
    low, high = scale
    h, dm = e*U, x.mass-y.mass
    require(dm > 2*h and 0 < low <= high, "duration needs positive loss and scale")
    return (dm-2*h)/wind(x, h)/high, (dm+2*h)/wind(x, -h)/low


def shifted(r, m):
    # Keep log g = K + log M + 4 log T - log L exactly at the chosen mass.
    d = (K+m.log10()+4*r.temp-r.lum-r.grav)/6
    return d, factor(r)*stretch(d)/m  # add d to log L and log g, subtract d from log T


def alternatives(byline, test, eta):
    p, a, u, r, b, c = (byline[i] for i in (624, 625, 626, 629, 630, 631))
    print("\nstep, observed loss and estimate from left endpoint [micro-Msun], eta bounds")
    for x, y in [(p, a), (p, u), *pairs([byline[i] for i in range(626, 632)]),
                (p, b), (r, a), (a, b), (a, c)]:
        lo, hi = eta_range(x, y)
        print(f"{x.line}->{y.line}", f"{(x.mass-y.mass)/U:.0f}",
              f"{wind(x)*eta*(y.age-x.age)/U:.5f}", f"{lo:.7f}", f"{hi:.7f}")
    # Each independently maximized travel time already overestimates what is possible.
    for e in (HALF, D(1)):
        scale = calibrate(test, e)
        print(f"\nallowance {e} last digit. 1.5 eta {scale[0]:.9f}..{scale[1]:.9f}")
        from_r = r.age+e*r.unit+duration(r, a, scale, e)[1]
        from_b = b.age-e*b.unit-duration(a, b, scale, e)[1]
        print(f"if inserted 629->625->630, t625 <= {from_r:.3f}, >= {from_b:.3f} yr")
        print(f"incompatibility margin [yr] {from_b-from_r:.3f}")
        require(from_r < from_b, "age-only insertion not excluded")
        print("625->630 required minimum time [yr]", f"{duration(a, b, scale, e)[0]:.3f}")
        print("625 if reached directly from 624 [yr]",
              *(f"{p.age+sign*e*p.unit+dt:.3f}" for sign, dt in
                zip((-1, 1), duration(p, a, scale, e))))


def schedule(rows):
    # A conditional scenario using the step factors from MESA r7385.
    prefix = rows[:55]
    scale = D(0)
    terms = []
    for k, x in enumerate(prefix):
        scale += D("1.2")**k
        terms.append((x, scale))
    lo = max((x.age-HALF*x.unit)/s for x, s in terms)
    hi = min((x.age+HALF*x.unit)/s for x, s in terms)
    h = D(50000)/D("1.5")**D("2.5")
    require(lo < h < hi, "inconsistent geometric prefix")
    print(f"\n55-row prefix, allowed first dt [yr] {lo:.10f}..{hi:.10f}, trial {h:.10f}")
    print("counterfactual first dt without halving, first printed age", f"{2*h:.4f}", prefix[0].age)
    old = D(".8")*D("1.2")**54  # proposed previous large step in units of h
    proposed = D(".8")*old
    at_backup = proposed*HALF**2
    after = (at_backup*proposed).sqrt()*HALF
    require(abs(5*after-old) < D("1e-25"), "five substeps must span one large step")
    print(f"large dt {old*h:.4f}, reset dt {after*h:.4f} yr")
    times = {x.line: s*h for x, s in terms}
    print("extrapolated from prefix only (scenario selected after inspection): line min max error [yr]")
    for k, x in enumerate(rows[55:61]):
        step = old if k == 0 else k*after
        start, stop = (scale+step)*lo, (scale+step)*hi
        times[x.line] = (scale+step)*h
        print(x.line, f"{start:.3f}", f"{stop:.3f}", f"{times[x.line]-x.age:+.3f}")
        require(x.age-HALF*x.unit < start <= stop < x.age+HALF*x.unit, "wrong time bin")
    print("next after second / preceding small dt", f"{(rows[61].age-times[630])/(after*h):.8f}")
    times[631] = rows[61].age  # input, not predicted
    return times


def witness_branch(rows, eta):
    """1.5 solar masses. Pick the initial mass grid offset on the prefix only."""
    times = schedule(rows)
    first = rows[0]

    def walk(seq, initial):
        m = initial
        results = {}
        for i, x in enumerate(seq):
            delta, w = shifted(x, m)
            results[x.line] = ((m-x.mass)/U, delta/U, (times[x.line]-x.age)/x.unit)
            if i+1 < len(seq):
                m -= eta*w*(times[seq[i+1].line]-times[x.line])
        return results

    def peak(results):
        return [max(abs(v[k]) for v in results.values()) for k in range(3)]

    # No output mass at or beyond 625 is used to select this grid point.
    offsets = [D(k)/100 for k in range(-50, 51)
               if max(peak(walk(rows[:55], first.mass+U*k/100))) < HALF]
    print("prefix-compatible first mass offsets [micro-Msun]", *(f"{x:.2f}" for x in offsets))
    require(len(offsets) == 1, "check first mass grid")
    m0 = first.mass+offsets[0]*U
    merged = walk(rows[:56], m0)
    merged.update(walk(rows[:55]+rows[56:62], m0))
    print("joint witness: line, M offset, log L/log g offset, age offset [last digits]")
    for num in range(624, 632):
        print(num, *(f"{v:+.7f}" for v in merged[num]))
    print("maxima over", len(merged), "rows", *(f"{v:.8f}" for v in peak(merged)))
    require(max(peak(merged)) < HALF, "inconsistent witness")
    # Difference entailed by the two integration paths, not a prediction of beta.
    a, b = rows[55], rows[60]
    print("large-step minus small-step final mass [micro-Msun]",
          f"{(a.mass-b.mass)/U+merged[625][0]-merged[630][0]:.6f}")


    # Stress test: retain the constructed state on either side of a relocated A.
    # Only two wind factors (both set to the same value) and A's age may change.
    r = rows[59]
    mr, ma, mb = (x.mass+merged[x.line][0]*U for x in (r, a, b))
    t1, t2 = times[r.line], times[b.line]
    q1 = (mr-ma)/shifted(r, mr)[1]
    q2 = (ma-mb)/shifted(a, ma)[1]
    local = (q1+q2)/(t2-t1)
    ta = t1+q1/local
    require(t1 < ta < t2 and abs(ta+q2/local-t2) < D("1e-15"), "bad relaxed case")
    print("relax eta on the two edges of 629->625->630, keep witness masses and endpoint ages:",
          f"eta={local:.9f}, fractional change={local/eta-1:.8f}, t625={ta:.2f}")


def witness_ties(rows, eta, reference):
    """15 solar masses. Can five ties fit one strictly increasing sequence?"""
    tied = [(x, y) for x, y in pairs(rows) if x.age == y.age]
    block = [x for x in rows if tied[0][0].line-1 <= x.line <= tied[-1][1].line+1]
    scale = calibrate(reference)
    age = block[0].age
    errors = [D(0)]
    require(len({x.unit for x in block}) == 1, "need common age unit")
    print("\n15 Msun: file lines, allowed step (outer), example step, yr")
    for x, y in pairs(block):
        d, w = shifted(x, x.mass)
        dt = (x.mass-y.mass)/(eta*w)
        require(abs(d) < HALF*U and dt > 0, "must be a forward step")
        age += dt
        errors.append(age-y.age)
        if x.age == y.age:
            lo, hi = duration(x, y, scale, HALF)
            print(x.line, y.line, f"{lo:.5f}", f"{hi:.5f}", f"{dt:.5f}")
    require(abs(shifted(block[-1], block[-1].mass)[0]) < HALF*U, "last row geometry")
    offset = -(min(errors)+max(errors))/2
    worst = max(abs(e+offset) for e in errors)
    print(f"joint {block[0].line}-{block[-1].line} shift {offset:.6f}, peak error {worst:.6f} yr")
    require(worst < HALF*block[0].unit, "age bins do not accommodate this solution")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("table", nargs="?", type=Path, help="local Table 1 instead of HTTPS")
    cli.add_argument("--scan-only", action="store_true", help="allow a different hash, same 22-line header and format")
    args = cli.parse_args()
    if args.table:
        data = args.table.read_bytes()
    else:
        with urlopen(URL, timeout=45) as response:
            data = response.read(2_000_000)
            require(len(data) < 2_000_000, "oversized download")
    digest = hashlib.sha256(data).hexdigest()
    print("IOP bytes", len(data), "SHA256", digest)
    require(digest == SHA or args.scan_only, "different release or bytes, check source before using --scan-only")
    groups = parse(data)
    keys = scan(groups)
    if args.scan_only:
        return
    a, b = [v[1] for v in next(k for k in keys if k[0][1].track == D("1.5"))]
    rows = groups[a.track]
    require((a.line, b.line) == (625, 630), "check line numbers")
    order_checks(rows, a, b)
    reference = pairs(groups[D("1.0")])
    test = [(x, y) for x, y in pairs(rows) if y.line < 624 or x.line > 631]
    eta = controls(groups, reference, test)
    alternatives({x.line: x for x in rows}, test, eta)
    witness_branch(rows, eta)
    witness_ties(groups[D("15.0")], eta, reference)


if __name__ == "__main__":
    main()
