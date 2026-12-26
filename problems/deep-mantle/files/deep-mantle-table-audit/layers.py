"""Independent audit of A–E. Percent anomalies are in percentage points.
Original calculations by dainuofei (CC BY 4.0). See README.md for sources.
"""
import argparse
import csv
import math
import re
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

CMB = 3480
EARTH = 6371
COEFFS = tuple(map(F, ("7.9565", "-6.4761", "5.5283", "-3.0807")))
UPPER, BASE = F(-1, 5), F(3, 5)
PREM_HASH = "71e5d8883e5ee0529c7d8f02c8e68d12c350e993bdbd106a3697c64fa3bf9faa"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verified(path, expected):
    check(sha256(path.read_bytes()).hexdigest() == expected,
          f"{path.name}: different source file, check edition against README")
    return path.resolve()


def rho(r):
    """PREM (1981, Table I), g/cm^3. Mantle-side limits at 3480 and 5701 km."""
    return sum(a * (r / EARTH)**i for i, a in enumerate(COEFFS))


def mass(lo, hi, uniform=False):
    """Integral of rho(r) r^2 dr per solid angle. Exact for rational km."""
    check(0 <= lo <= hi <= 5701 - CMB, "outside polynomial interval")
    r, s = CMB + F(lo), CMB + F(hi)
    coeffs = (F(1),) if uniform else COEFFS
    return sum(a * (s**(3+i) - r**(3+i)) / ((3+i)*EARTH**i)
               for i, a in enumerate(coeffs))


def quad(lo, hi, uniform=False):
    # Gauss-Legendre with three nodes integrates polynomials through degree 5.
    r, h = CMB + (lo + hi)/2.0, (hi - lo)/2.0
    d = h * math.sqrt(3/5)
    return h/9 * sum(w * x*x * (1 if uniform else rho(x))
                     for w, x in [(5, r-d), (8, r), (5, r+d)])


def check_prem(path):
    # EarthScope PREM_1s.csv is in descending radius, repeated interfaces.
    with verified(path, PREM_HASH).open(encoding="ascii") as src:
        rows = [(F(r), F(d)) for r, _, d, *_ in csv.reader(src)
                if CMB <= F(r) <= 5701]
    rows = rows[1:-1]  # leave only the lower mantle at both discontinuities
    check(len(rows) == 51 and rows[0][0] == 5701 and rows[-1][0] == CMB,
          "PREM sample coverage")
    worst = max(abs(obs - rho(r)) for r, obs in rows)
    check(worst <= F("0.000005"), "PREM discrepancy beyond last place")
    print(f"PREM: {len(rows)} points, max abs diff {float(worst):.9g} g/cm^3")


def mix(w, bottom=BASE, top=UPPER):
    check(0 <= w <= 1, "not a convex weight")
    return top + w * (bottom - top)


def vol(h):
    # Three times the volume per steradian, exact even for 2000/3 km.
    return (CMB + F(h))**3 - CMB**3


def critical_depth(height, fraction):
    lo, hi = F(0), F(height)
    for _ in range(60):
        mid = (lo + hi)/2
        if vol(mid) < fraction*vol(height):
            lo = mid
        else:
            hi = mid
    check(vol(lo) <= fraction*vol(height) <= vol(hi), "crossover")
    return float((lo + hi)/2)


def compare(path):
    # Read printed fields as data, never import or run the other program.
    parts = re.split(r"(?m)^[ABCDE]\. .*$", path.read_text(encoding="utf-8"))
    check(len(parts) == 6, "expected sections A-E")
    _, a, b, c, d, e = parts
    checked = 0

    def printed(label, raw, exact, quantum):
        nonlocal checked
        check(abs(F(raw) - exact) <= F(quantum)/2, f"{label}: {raw} vs {exact}")
        checked += 1

    w1, w2 = F(1, 10), F(3, 4)
    a_rows = re.findall(r"(?m)^(?:layered|control).*", a)
    check(len(a_rows) == 4, "A row count")
    for line, bottom, w in zip(a_rows, (BASE, BASE, UPPER, UPPER), (w1, w2)*2):
        case, top, _, bot, _, weight, avg, _, _, exact, _ = line.split()
        check((case, F(top), F(bot), F(weight)) ==
              ("layered" if bottom == BASE else "control", UPPER, bottom, w), "A inputs")
        value = mix(w, bottom)
        printed("A fraction", exact, value, 0)
        printed("A decimal", avg, value, "0.0001")
        print(f"A {case} w={w} -> {value} %")

    zero = -UPPER/(BASE-UPPER)
    fraction, decimal = b.splitlines()[1].split("=")[-2:]
    printed("B fraction", fraction, zero, 0)
    printed("B root", decimal, zero, "0.0001")
    for w in (F(0), F("0.249"), zero, F("0.251"), F(1)):
        check(mix(w) == mix(1-w, UPPER, BASE), "swapping layers")
        check(mix(w, UPPER) == UPPER and mix(w, BASE, BASE) == BASE, "same layers")
        check((mix(w) > 0) == (w > zero) and (mix(w) < 0) == (w < zero), "sign")
    b_rows = re.findall(r"w = (\S+)\s+average = (\S+)", b)
    check([F(w) for w, _ in b_rows] == [F(n, 100) for n in (0, 10, 20, 25, 30, 50, 75, 100)],
          "B weights")
    for weight, value in b_rows:
        printed("B sweep", value, mix(F(weight)), "0.0001")
    print("B threshold", zero, "sweep %", *(mix(F(w)) for w, _ in b_rows))
    c_rows = re.findall(r"w = (\S+)\s+bottom_zero = (\S+)", c)
    check([F(w) for w, _ in c_rows] == [w1, w2], "C weights")
    for weight, value in c_rows:
        w = F(weight)
        bottom = UPPER - UPPER/w
        check(mix(w, bottom) == 0, "C zero")
        printed("C", value, bottom, "0.0001")
        print(f"C w={w} -> {bottom} %")

    spans = re.findall(r"column 0-(\d+) km.*\n\s+thickness fraction = (\S+), "
                       r"shell-volume fraction = (\S+)", d)
    check([int(t) for t, _, _ in spans] == [391, 891], "D heights")
    for t, flat, shell in spans:
        height = int(t)
        wt, wv = F(100, height), vol(100)/vol(height)
        check(wv == mass(0, 100, True)/mass(0, height, True) < wt, "D geometry")
        printed("D thickness", flat, wt, "0.0001")
        printed("D volume", shell, wv, "0.0001")
        print(f"D H={t} flat, volume, means %, zero height km:",
              *(f"{float(x):.9f}" for x in (wt, wv, mix(wt), mix(wv), critical_depth(height, zero))))

    # A ratio of integrals, not an inversion of tides.
    broad, thin = F(2000, 3), F(350)
    terms = re.findall(r"(?m)^  [01]\.\d % over 0-(\d+) km : (\S+)", e)
    ratios = re.findall(r"(?m)^  ratio .* = (\S+)", e)
    check([h for h, _ in terms] == ["667", "350"] and len(ratios) == 2, "E labels")
    for h in (broad, F(667)):
        x, y = vol(h)/200, vol(thin)/100
        step = 22*y/(20*x+y)  # 1.1 times the reference inside [0,350] for both descriptions
        check(step == 2*11*vol(thin)/(10*vol(h)+vol(thin)), "E step")
        print(f"E H={h}: {float(x):.6f} {float(y):.6f} {float(y/x):.10f} {float(step):.10f}")
        if h == broad:
            for (_, raw), exact in zip(terms, (x, y)):
                printed("E proxy", raw, exact, 10000)
            for raw, exact in zip(ratios, (y/x, step)):
                printed("E ratio", raw, exact, "0.001")
    m, n = mass(0, thin), mass(thin, broad)
    for lo, hi in ((0, thin), (thin, broad), (0, broad)):
        check(math.isclose(quad(lo, hi), float(mass(lo, hi)), rel_tol=1e-13), "E integral")
    check(m+n == mass(0, broad) and m < n, "E partition")
    print(f"E PREM ratio {float(2*m/(m+n)):.10f}; equalizing area factor {float(n/m):.10f}")
    print(f"PASS {checked} numerical fields in A-E, including exact fractions")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    sibling = Path(__file__).resolve().parents[1] / "deep-mantle-paper-table"
    ap.add_argument("--original", type=Path, default=sibling / "toy_layers_output.txt")
    ap.add_argument("--prem", type=Path, help="optional EarthScope PREM_1s.csv")
    args = ap.parse_args()
    compare(args.original)
    if args.prem:
        check_prem(args.prem)
