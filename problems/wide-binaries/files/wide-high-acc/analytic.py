"""Post-plan checks of the same thermal model. No random sampling or refits.
The arithmetic uses python-flint 0.9.0. See analytic.md for assumptions.
By dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import csv
from fractions import Fraction
from pathlib import Path
from statistics import median

from flint import arb as A
from flint import ctx


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def data():
    d = Path(__file__).resolve().parent

    def read(name):
        with (d / (name + ".csv")).open(encoding="utf-8") as f:
            return list(csv.DictReader(f))

    ids = set()
    groups = {}
    for row in read("pairs"):
        key = tuple(sorted((row["source_id1"], row["source_id2"])))
        check(key not in ids, "duplicate pair")
        ids.add(key)
        u = Fraction(row["u"])
        check(abs(u - Fraction(6, 5)) > Fraction(1, 10**8), "tail threshold")
        groups.setdefault(row["bin_au"], []).append(u)
    checks = {}
    for row in read("predictions"):
        if row["model"] != "thermal":
            continue
        checks[row["bin_au"], int(row["tests"])] = row
    out = []
    for name, values in sorted(groups.items(), key=lambda x: int(x[0].split("-")[0])):
        k = sum(5 * u > 6 for u in values)
        n = len(values)
        m = median(values)
        for tests in (1, 6):
            row = checks[name, tests]
            check(
                (k, n) == (int(row["obs_k12"]), int(row["n"]))
                and abs(m - Fraction(row["obs_median"])) < Fraction(1, 10**10),
                "inputs",
            )
        # Cover rounding and the two independent ways of computing the observed median.
        out.append((name, n, k, A(m.numerator) / m.denominator + A(0, "1e-8")))
    check(len(out) == 3 and len(ids) == 4762, "data coverage")
    return out, checks


def thermal(u):
    """P(U>u), uncapped thermal eccentricity, gamma=-1, 0<u<sqrt(2)."""
    x = u * u / 2
    q = (1 - x * x).sqrt()
    return q**3 - 3 * x * x.acos() + 3 * x * x * ((1 + q) / x).log()


def corners_ok(x, b, k, d2):
    # Rectangular relaxation: |x| below test value, |b| <= one third
    # of the largest chord between radial and velocity directions.
    for sign in (-1, 1):
        a, c = x + sign * 2 * b, x - sign * b
        if not (abs(a) < 1 and abs(c) < 1 and k * (1 - a * a) * (1 - c * c) ** 2 > d2):
            return False
    return True


def view(l, h, ca, d):
    """Pointwise lower and upper tail bounds for all phases in one cell.

    l <= 1+e*cos(E) <= h, ca <= |cos(radial,velocity)|.
    Binary64 proposes a lower endpoint. Only Arb can accept it.
    """
    if h < d:
        return A(0), A(0)
    if h > d:
        up = ((1 - (d / h).root(3) ** 2) * 9 / (5 + 4 * ca)).sqrt().min(A(1))
    else:
        up = A(1)
    if not l > d:
        return A(0), up
    b = (2 * (1 - ca)).sqrt() / 3
    k, d2 = l * l, d * d
    # Float bisection is only an accelerator. Rounding direction of
    # the proposed q has no bearing on the verified lower bound.
    bf = float(b)
    ratio = float((d / l) ** 2)
    a, c = 0.0, 1.0
    for _ in range(28):
        q = (a + c) / 2
        if q + 2 * bf < 1 and all(
            (1 - (q + 2 * s * bf) ** 2) * (1 - (q - s * bf) ** 2) ** 2 > ratio for s in (-1, 1)
        ):
            a = q
        else:
            c = q
    q = A(max(0.0, a - 2**-25))
    if not corners_ok(q, b, k, d2):
        q = A(0)
    check(q <= up.upper(), "orientation bounds")
    return q, up


def cap(us, partitions):
    """Bound omitted probabilities averaged over e in [0.999,1]."""
    e = A(999) / 1000
    mean = 2 * (1 + e + e * e) / (3 * (1 + e))
    grid = [(A(j) / partitions).sin_cos_pi() for j in range(partitions + 1)]
    omitted = [[A(0), A(0)] for _ in us]
    weight = A(0)
    for (s0, c0), (s1, c1) in zip(grid, grid[1:]):
        wt = A(1) / partitions - mean * (s1 - s0) / A.pi()
        check(wt > 0, "phase mass")
        weight += wt
        l = 1 + c1.min(e * c1)
        h = 1 + c0.max(e * c0)
        sn = s0.min(s1)
        ca = e * sn / (1 - e * e + (e * sn) ** 2).sqrt()
        for j, u in enumerate(us):
            lo, hi = view(l, h, ca, u * u)
            omitted[j][0] += wt * lo
            omitted[j][1] += wt * hi
    check(1 in weight and weight.rad() < A("1e-25"), "normalization")
    p = []
    for u, (a, b) in zip(us, omitted):
        ans = (thermal(u) - (1 - e * e) * a.union(b)) / (e * e)
        check(0 < ans < 1, "range")
        p.append(ans)
    return p


def tail(n, k, p):
    """P(Bin(n,p)>=k). Only called at point arguments, never a wide ball."""
    return p.beta_lower(k, n + 1 - k, regularized=True)


def inverse(n, k, y):
    low, high = A(0), A(1)
    for _ in range(42):
        x = (low + high) / 2
        v = tail(n, k, x)
        if v < y:
            low = x
        else:
            check(v > y, "ambiguous inverse")
            high = x
    # Recheck the endpoints by an integer binomial sum at dyadic p.
    # tail=1-sum_{j<k} and y has a small exact denominator.
    D = 2**42
    for x, below in ((low, True), (high, False)):
        t = int(float(x) * D)
        check(x == A(t) / D, "dyadic endpoint")
        cdf = term = (D - t) ** n
        for j in range(1, k):
            term, r = divmod(term * (n - j + 1) * t, j * (D - t))
            check(r == 0, "binomial recurrence")
            cdf += term
        s = A(1) - A(cdf) / A(D**n)
        check(s < y if below else s > y, "integer endpoint check")
    return low.union(high)


def show(label, v):
    print(f"{label} [{float(v.lower()):.13g}, {float(v.upper()):.13g}]")


def verify(rows, checks, surv, tests):
    p = surv[-1]
    f = [1 - t for t in surv[:-1]]
    a = A(1) / (40 * tests)
    min_ps, max_ps, lower = [], [], []
    for i, (name, n, k, _) in enumerate(rows):
        # For a discrete lower quantile q(y) use F(q-1)<y<=F(q).
        row = checks[name, tests]
        bounds = int(row["k12_lo"]), int(row["k12_hi"])
        for j, y in zip(bounds, (a, 1 - a)):
            check(
                tail(n, j, p.lower()) > 1 - y and tail(n, j + 1, p.upper()) < 1 - y,
                "count quantile",
            )
        pv = tail(n, k, p.upper())
        check(pv < a and k > bounds[1] and row["f12_result"] == "high", "observed tail")
        l = inverse(n, (n + 1) // 2, a)
        state = "low" if f[i] < l else "inside" if l < f[i] and f[i] < 1 - l else "other"
        check(state == row["median_result"] and state != "other", "median")
        lower.append(l)
        min_ps.append(inverse(n, k, a))
        max_ps.append(inverse(n, k + 1, 1 - a))
        print(name, tests, bounds, state, "above", f"tail upper {float(pv.upper()):.10g}")

    # All three bins draw from the SAME mixture. A common q must satisfy
    # max(min_ps)<q<=min(max_ps). The middle count forces the first inequality.
    q = min_ps[1]
    check(q > min_ps[0] and q > min_ps[2] and all(q < t for t in max_ps), "active tail")
    l = lower[0]
    eta = 1 - (1 - l - q) / (1 - f[0] - p)
    # At the boundary put a mass t above 1.2 and eta-t below the
    # first median. The remaining four inequalities have positive slack.
    t = q - (1 - eta) * p
    check(0 < t < eta and 0 < eta < 1 and l < 1 - l, "active support")
    for i in (1, 2):
        c = (1 - eta) * f[i] + eta - t
        check(lower[i] < c < 1 - lower[i], "slack at limit")
    show("CDF lower threshold for first median", l)
    show("survival lower threshold for middle count", q)
    show("sharp common replacement infimum", eta)
    show("fast fraction of added component in the limit", t / eta)
    e, mix = (A(".031"), A(".616")) if tests == 6 else (A(".054"), A(".4"))
    check((A(".030") if tests == 6 else A(".052")) < eta < e, "infimum bound")
    pnew = (1 - e) * p + e * mix
    for i in range(3):
        c = (1 - e) * f[i] + e * (1 - mix)
        check(
            lower[i] < c < 1 - lower[i] and min_ps[i] < pnew < max_ps[i],
            "explicit feasible distribution",
        )
    print("passes all six:", float(e), float(mix))


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--parts", type=int, default=4096)
    cli.add_argument("--bits", type=int, default=192)
    args = cli.parse_args()
    ctx.prec = args.bits
    rows, checks = data()
    us = [r[-1] for r in rows] + [A(6) / 5]
    print("parts", args.parts, "precision", args.bits)
    full = thermal(us[-1])
    show("uncapped P(U>1.2)", full)
    e = A(999) / 1000
    h = us[-1] / A(2).sqrt()
    # Cruder check ignores the position projection altogether.
    b = (1 - h) * (1 - e * h)
    coarse = (full - (1 - e * e) * A(0).union(b)) / (e * e)
    show("coarse capped P(U>1.2)", coarse)
    fine = cap(us, args.parts)
    check(fine[-1] in coarse, "independent cap bound")
    for r, p in zip(rows, fine):
        show("capped F at median " + r[0], 1 - p)
    show("capped P(U>1.2)", fine[-1])
    check(A(".008088") < fine[-1] and fine[-1] < A(".008091"), "display bound")
    for tests in (1, 6):
        verify(rows, checks, fine, tests)


if __name__ == "__main__":
    main()
