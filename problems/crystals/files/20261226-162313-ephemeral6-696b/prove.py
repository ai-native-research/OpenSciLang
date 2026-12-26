"""Rigorous bracket for the largest quadratic coefficient c in
      P(x) - e*  >=  min{ tau, c (x - x*)^2 }   for all x > 0,
with tau = 1/20, for the standard two-parameter HCP family (in-plane edge 1,
x = (layer spacing / edge)^2, P(x) = -A^2/(2B) = energy per atom after optimal scale).

usage: python prove.py C_LO C_HI [TAU]
  proves the inequality with c = C_LO on [3/5, 73/100] and exhibits a point where
  c = C_HI fails.  Outside [3/5, 73/100] the record uses the published bound
  J = -P < 8.561 (lj-hcp-profile, re-proved in 20261226-115921-gavinnull-7203),
  which gives P - e* > 0.050 >= tau there because e* < -8.611.
All comparisons are made exactly with Fractions on the endpoints of mpmath intervals.
"""
import sys
import time
from fractions import Fraction as F
from mpmath import iv
from hcp_iv import HCP

H = HCP()
cacheP, cacheD = {}, {}


def fr(t):
    """Exact Fraction of an mpf tuple (sign, man, exp, bc); refuses inf/nan."""
    sign, man, exp, bc = t
    if man == 0 and exp != 0:
        raise ValueError("non-finite endpoint")
    v = F(int(man)) * F(2) ** int(exp)
    return -v if sign else v


def lo(v):
    return fr(v._mpi_[0])


def hi(v):
    return fr(v._mpi_[1])


def P(x):
    if x not in cacheP:
        cacheP[x] = H.P(x)
    return cacheP[x]


def D(x):
    if x not in cacheD:
        cacheD[x] = H.sums(x, 2)
    return cacheD[x]


def P2_lower(l, h):
    """Lower bound of P'' on [l,h]: S_m, -S_m', S_m'' are positive and decreasing."""
    a, b = D(l), D(h)
    rng = {}
    for m in (3, 6):
        rng[(m, 0)] = iv.mpf([b[(m, 0)].a, a[(m, 0)].b])
        rng[(m, 1)] = iv.mpf([a[(m, 1)].a, b[(m, 1)].b])
        rng[(m, 2)] = iv.mpf([b[(m, 2)].a, a[(m, 2)].b])
    A, A1, A2 = rng[(3, 0)], rng[(3, 1)], rng[(3, 2)]
    B, B1, B2 = rng[(6, 0)], rng[(6, 1)], rng[(6, 2)]
    v = A * A * B2 / (2 * B * B) - A * A2 / B - (A1 * B - A * B1) ** 2 / B ** 3
    return lo(v)


def cover_P2(l, h, target, depth=0, out=None):
    """Split [l,h] until P'' >= target is proved on each piece; returns pieces."""
    if out is None:
        out = []
    v = P2_lower(l, h)
    if v >= target:
        out.append((l, h, v))
        return out
    if depth > 14:
        raise RuntimeError(f"P'' >= {float(target)} not proved on [{float(l)}, {float(h)}]")
    m = (l + h) / 2
    cover_P2(l, m, target, depth + 1, out)
    cover_P2(m, h, target, depth + 1, out)
    return out


def main():
    c_lo = F(sys.argv[1])
    c_hi = F(sys.argv[2])
    tau = F(sys.argv[3]) if len(sys.argv) > 3 else F(1, 20)
    t0 = time.time()
    XL, XR = F(3, 5), F(73, 100)
    X0 = F("0.66647900248777723")
    W = F(1, 10 ** 10)

    # --- Step 1: x*, e* by convexity (convexity itself is proved in step 2) ---
    pts = [X0 + j * W for j in (-2, -1, 0, 1, 2)]
    v = [P(x) for x in pts]
    assert hi(v[2]) < lo(v[1]) and hi(v[2]) < lo(v[3]), "minimum not bracketed"
    xs_lo, xs_hi = X0 - W, X0 + W
    e_hi = hi(v[2])
    left = min(lo(v[1]), lo(2 * v[1] - v[0]))
    right = min(lo(v[3]), lo(2 * v[3] - v[4]))
    e_lo = min(left, right)
    print(f"x* in ({float(xs_lo):.15f}, {float(xs_hi):.15f})")
    print("e* >= lower end:", iv.nstr(iv.mpf(e_lo.numerator) / e_lo.denominator, 30))
    print("e* bracket width =", float(e_hi - e_lo))
    print("P(X0) =", iv.nstr(v[2], 28))
    assert e_hi < F("-8.611"), "e* < -8.611 needed for the cited exterior bound"

    # --- Step 2: P'' lower bounds. Core around x* needs P'' >= 2c; elsewhere > 0. ---
    n = 130
    grid = [XL + (XR - XL) * i / n for i in range(n + 1)]
    pieces = []
    for l, h in zip(grid, grid[1:]):
        pieces += cover_P2(l, h, F(1))  # convexity (P'' >= 1 > 0) on all of [0.60,0.73]
    minP2 = min(p[2] for p in pieces)
    print(f"P'' >= {float(minP2):.6f} on [0.60,0.73] ({len(pieces)} pieces)")
    # core: grow from the piece containing X0 while P'' >= 2 c_lo can be proved
    # on the piece (refining it at most 6 times); this needs no monotonicity.
    target = 2 * c_lo

    def try_core(l, h):
        try:
            return cover_P2(l, h, target, depth=9)
        except RuntimeError:
            return None
    idx = [i for i, p in enumerate(grid[:-1]) if grid[i] <= X0 <= grid[i + 1]][0]
    assert try_core(grid[idx], grid[idx + 1]) is not None, "P'' >= 2c fails at x*"
    i0 = idx
    while i0 - 1 >= 0 and try_core(grid[i0 - 1], grid[i0]) is not None:
        i0 -= 1
    i1 = idx
    while i1 + 1 < n and try_core(grid[i1 + 1], grid[i1 + 2]) is not None:
        i1 += 1
    a1, b1 = grid[i0], grid[i1 + 1]
    print(f"core [{float(a1)}, {float(b1)}] has P'' >= 2c = {float(target)}")
    assert a1 < xs_lo and xs_hi < b1

    # --- Step 3: monotone boxes outside the core ---
    stats = {"boxes": 0, "maxdepth": 0}

    def ok(l, h, side):
        if side > 0:   # x* < l: P increasing, (x-x*)^2 <= (h - xs_lo)^2
            d = lo(P(l)) - e_hi
            q = c_lo * (h - xs_lo) ** 2
        else:          # h < x*: P decreasing, (x-x*)^2 <= (xs_hi - l)^2
            d = lo(P(h)) - e_hi
            q = c_lo * (xs_hi - l) ** 2
        return d >= tau or d >= q

    def cover(l, h, side, depth=0):
        if ok(l, h, side):
            stats["boxes"] += 1
            stats["maxdepth"] = max(stats["maxdepth"], depth)
            return
        if depth > 45:
            raise RuntimeError(f"failed near x = {float(l):.15f} (side {side})")
        m = (l + h) / 2
        cover(l, m, side, depth + 1)
        cover(m, h, side, depth + 1)

    k = 40
    for i in range(k):
        cover(b1 + (XR - b1) * i / k, b1 + (XR - b1) * (i + 1) / k, +1)
    for i in range(k):
        cover(XL + (a1 - XL) * i / k, XL + (a1 - XL) * (i + 1) / k, -1)
    print(f"inequality with c = {c_lo} ({float(c_lo)}), tau = {tau}: PROVED on [0.60,0.73]; "
          f"{stats['boxes']} boxes, max depth {stats['maxdepth']}, {len(cacheP)} P evaluations")

    # --- Step 4: witness that c_hi fails ---
    # search x just left of the right tau-crossing where P - e* < min(tau, c_hi (x-x*)^2)
    found = None
    lo_x, hi_x = X0 + W, XR
    # locate crossing P - e* = tau by bisection on midpoints
    for _ in range(60):
        m = (lo_x + hi_x) / 2
        if hi(P(m)) - e_lo < tau:
            lo_x = m
        else:
            hi_x = m
    xr = lo_x
    for j in range(0, 200):
        x = xr - F(j, 10 ** 9) * 5
        dU = hi(P(x)) - e_lo
        if dU < tau and dU < c_hi * (x - xs_hi) ** 2:
            found = (x, dU)
            break
    if found:
        x, dU = found
        ub = dU / (x - xs_hi) ** 2
        print(f"c = {c_hi} FAILS at x ~ {float(x):.15f}: P - e* <= {float(dU):.15e} "
              f"< min(tau, c (x-x*)^2) with (x-x*)^2 >= {float((x - xs_hi) ** 2):.15e}")
        print(f"hence every admissible c is <= (P-e*)_up/((x-x*)^2)_low = {float(ub):.12f}"
              f" (exact rational, rounded)")
    else:
        print(f"no witness found for c = {c_hi}")
    print(f"right tau-crossing ~ {float(xr):.15f}; time {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
