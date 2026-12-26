"""Arclength, curvature and material error give tubes around the unit tangent.
All candidate vectors and checks in this module are rational. See proof.md.
"""

import itertools
import json
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache

from geometry import fmt, grid, root, su, up
from inputs import Q, arc_bytes, raw

G = 10**12


def roundq(a):
    return Q(round(a * G), G)


def vadd(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def vsub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def vmul(a, x):
    return tuple(v * x for v in a)


def inner(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def size(a):
    return su(inner(a, a))


def vq(a):
    return tuple(roundq(x) for x in a)


def vavg(terms):
    return tuple(sum(row) for row in zip(*terms))


z3 = (Q(0),) * 3


def fromjet(i):
    return sum(Q.from_float(float.fromhex(x)) for x in raw("sur")["jet_qd4_hex"][i])


# Use the midpoints of the printed v2 vertex intervals. No interpretation
# of the first three jet slots is needed for this proof.
a, b, u = map(Q, [".639895", ".292945", ".408045"])
p = roundq(fromjet(5))
CHORD_ERR = Q("2.1e-5")
POINT_ERR = Q("1.01e-5")
s2, s3, s5 = [roundq(su(Q(i))) for i in [2, 3, 5]]
A = (Q(0), b, a)
U = (u, u, u)
D = (Q(0), Q(1, 2), Q(1))
N_b = vmul((1, 0, 2), 1 / s5)
N_a = vmul((0, -2, -1), 1 / s5)


def nrot(v, sign):
    _, y, z = v
    return Q(0), -sign * z, sign * y


ZERO = Q(0)


@dataclass
class Row:
    width: Q
    L: Q = ZERO
    L2: Q = ZERO
    hi: Q = ZERO

    def __post_init__(self):
        self.val = defaultdict(Q)
        self.var = defaultdict(Q)
        self.err = defaultdict(Q)
        self.sp = []


def build(k, N):
    buf = arc_bytes(k)
    div = [lo + (hi - lo) * i / N for lo, hi in itertools.pairwise(grid) for i in range(N)] + [Q(1)]
    rows = [Row(h - l) for l, h in itertools.pairwise(div)]
    bet = {"flat12": 2 * p / s3, "flat24": Q(0), "a": -p / s3, "b": -p / s3}
    keys = ["a", "b"] if k == "48" else ["flat" + k]
    cur = j = 0
    for line in buf.splitlines():
        x, y, en, speed = json.loads(line)
        lo = Q(x)
        hi = Q(y)
        assert cur == lo < hi
        cur = hi
        if not en:
            assert hi - lo == Q(1, 1 << 52) and (lo == 0 or hi == 1)
            en = {v: (0, 0) for v in keys}
            speed = 2**40
        v = Q(speed, 1 << 40)
        assert Q(1, 4) < v <= 1
        while lo < hi:
            if lo == div[j + 1]:
                j += 1
            assert div[j] <= lo < div[j + 1]
            h = min(hi, div[j + 1]) - lo
            row = rows[j]
            row.sp.append((h, v))
            row.L += v * h
            row.L2 += v * v * h
            row.hi = max(row.hi, v)
            if k == "48":
                row.var["sum"] += h * abs(
                    2 * bet["a"] * v - Q(sum(en["a"]) + sum(en["b"]), 1 << 41)
                )
            for nm in keys:
                l, r = en[nm]
                est = bet[nm] * v - Q(l + r, 1 << 41)
                row.val[nm] += est * h
                row.var[nm] += abs(est) * h
                row.err[nm] += Q(r - l, 1 << 41) * h
            lo += h
    assert cur == 1 and all(row.width == sum(x for x, y in row.sp) for row in rows)
    ll, lh = [Q(v) / (1 + (k == "12")) for v in raw("curve")["branches"][k]["length"]]
    used = sum(r.L for r in rows)
    assert ll <= lh <= used
    # The speed padding also covers the open terminal.
    coarse_lower = {"12": Q(".586617") / 2, "24": Q(".415771"), "48": Q(".483372")}[k]
    assert coarse_lower < ll
    gap = up(used - coarse_lower)
    for r in rows:
        r.spread = up(sum(h * abs(v - r.L / r.width) for h, v in r.sp))
        del r.sp
        if k == "48":
            r.var["sum"] = up(r.var["sum"] + Q(3, G))
        for nm in keys:
            r.val[nm] = roundq(r.val[nm])
            r.var[nm] = up(r.var[nm] + Q(1, G))
            # Per-part rounding; tails and material comparison are accounted globally.
            r.err[nm] = up(r.err[nm] + Q(1, G))
    print(
        "edge",
        k,
        "L upper, slack, q half widths",
        fmt(used, gap, *[sum(r.err[n] for r in rows) for n in keys]),
    )
    return rows, used, gap


def acc48(r):
    return vq(vmul(vsub(vmul(N_b, r.val["a"]), vmul(N_a, r.val["b"])), 2 / s3))


def propose(k, rows, ch, L):
    """Picard iteration only proposes rational vectors, with no convergence claim."""
    start = (0, 1, 0) if k == "12" else vmul(ch, 1 / L)
    sign = 1 if k == "24" else -1
    for r in rows:
        r.tau = vq(start)
    for _ in range(1 if k == "48" else 9):
        pref = z3
        for r in rows:
            d = acc48(r) if k == "48" else vmul(nrot(r.tau, sign), r.val["flat" + k])
            r.t = vadd(pref, vmul(d, Q(1, 2)))
            pref = vadd(pref, d)
        mean = z3 if k == "12" else vavg(vmul(r.t, r.L / L) for r in rows)
        for r in rows:
            r.tau = vq(vadd(start, vsub(r.t, mean)))


def transport(rows, L, global_err, anchored):
    """Pointwise errors of a primitive with a known start or prescribed mean.
    A future bin requires (L-P_{j-1})/L and a past bin P_j/L.
    For the current bin we use the full error d_i.
    """
    left = Q(0)
    right = 0 if anchored else sum((L - r.prefix + r.L) * r.dd / L for r in rows)
    for r in rows:
        if not anchored:
            right -= (L - r.prefix + r.L) * r.dd / L
        assert right >= 0
        yield up(r.osc + r.dd + left + right + global_err)
        left += r.dd if anchored else r.dd * r.prefix / L
    assert right == 0


@lru_cache(None)
def certify(k, N):
    # Errors assigned globally (per scalar): pressure, integrated coefficient
    # drift including speed and two terminal intervals. This deliberately
    # uses the wider 0.02 terminal bound.
    radius = Q("4.502612e-8")
    for i, z in ((2, s2), (3, s3), (5, s5)):
        assert 0 < z - Q(1, G) and (z - Q(1, G)) ** 2 < i < (z + Q(1, G)) ** 2
    assert 0 < p < Q(".17") and abs(p - fromjet(5)) < Q(1, G)
    # Upper bounds for rounding 2p/sqrt(3) and for material drift.
    assert 2 * (1 + p / s3) / (s3 - Q(1, G)) < 3
    assert (Q("1.155") * radius + Q(3, G)) * (1 + 2 * radius) < Q("6e-8")
    assert 2 * p / s3 < Q(".2") and Q("4.8e-6") + Q("6e-8") + Q("2e-9") < Q("5.3e-6")
    assert 2 * radius < Q("9.1e-8") and 4 * radius < Q("1.81e-7")
    assert Q(".11") + 4 * radius < Q(".110001")
    assert Q("2.8") * radius * 2 + Q("2e-5") < CHORD_ERR
    assert POINT_ERR > Q("1e-5") and Q("1e-5") ** 2 > 3 * Q("5e-6") ** 2
    assert Q("1.155") ** 2 * 3 > 4 and Q(".578") ** 2 * 3 > 1
    assert Q(".584") ** 2 * 3 > Q("1.01") ** 2 and Q(".505") * 2 == Q("1.01")
    rows, L, gap = build(k, N)
    sg = 1 if k == "24" else -1
    ch = vsub(A, D) if k == "24" else vsub(U, A)
    propose(k, rows, ch, L)
    # Use the actual chord of the true curve on 24,48. The discrepancy
    # from the model target is <= 2*(2.8r) plus printed vertex radii.
    pref = z3
    for r in rows:
        assert size(r.tau) < Q("1.01")
        if k == "48":
            d = acc48(r)
            r.osc = up(Q(".584") * (r.var["a"] + r.var["b"]))
        else:
            d = vmul(nrot(r.tau, sg), r.val["flat" + k])
            r.osc = up(Q(".505") * r.var["flat" + k])
        r.model = vadd(pref, vmul(d, Q(1, 2)))
        pref = vadd(pref, d)
    mid = vavg(vmul(r.model, r.L / L) for r in rows)
    off = (0, 1, 0) if k == "12" else vsub(vmul(ch, 1 / L), mid)
    for r in rows:
        r.res = up(size(vsub(vadd(r.model, off), r.tau)))
    assert max(r.res for r in rows) < Q("2e-5")
    # L1 error comparing true speed to the chosen upper speed.
    dl = gap + Q("9.1e-8") * L
    meanosc = sum(r.osc * r.L for r in rows) / L
    extra = Q("5.3e-6") + dl / 5  # for each scalar, material and tails and pressure
    tail = Q(1, 1 << 52) / grid[1]
    assert Q(".02") * root(tail**16, 25)[1] * Q(25, 16) < Q("1e-9")
    if k == "48":
        assert sum(r.var["a"] + r.var["b"] for r in rows) < Q(".16")
        # true n_b,n_a within .110001 of the respective frame normals.
        # Direction for N_a includes the cyclic chamber reversal.
        for r in rows:
            r.err0 = up(
                Q("1.155") * (r.err["a"] + r.err["b"] + Q(".110001") * (r.var["a"] + r.var["b"]))
                + Q("4e-12")
            )
        global_err = Q("2.31") * extra
    else:
        n = "flat" + k
        for r in rows:
            r.err0 = up(r.err[n])
        global_err = extra
    if k != "12":
        global_err += (CHORD_ERR + dl) / L + meanosc
    # Subtract the weighted mean of the primitive, keeping prefix and suffix signs.
    # A forward iteration on mirrors uses the previous certified bound.
    for r in rows:
        r.rad = Q("2.1")
    for cycle in range(1 if k == "48" else 12):
        v = Q(0)
        for r in rows:
            r.dd = r.err0 if k == "48" else up(r.err0 + r.var[n] * r.rad)
            v += r.L
            r.prefix = v

        for r, rad in zip(rows, transport(rows, L, global_err, k == "12"), strict=True):
            r.rad = up(min(r.rad, r.res + rad))
    # Convert from true unit tangent to the reference unit tangent.
    for r in rows:
        r.rad = up(r.rad + Q("1.81e-7"))
    print(
        k,
        "tangent model residual, global, radial min, mean, max",
        fmt(
            max(r.res for r in rows),
            global_err,
            min(r.rad for r in rows),
            sum(r.L * r.rad for r in rows) / L,
            max(r.rad for r in rows),
        ),
    )
    if k == "48":
        for _ in range(3):
            improve(rows, gap)
    return rows, gap


def coarse(k, N=32, n=8):
    # Vector constant on each of n subintervals per mesh coordinate.
    assert N % n == 0
    rows, gap = certify(k, N)
    chunks = []
    step = N // n
    for j in range(0, len(rows), step):
        group = rows[j : j + step]
        w = sum(r.width for r in group)
        vel = vq(vavg(vmul(r.tau, r.L / w) for r in group))
        rv = Q(0)
        s1 = Q(0)
        s2 = Q(0)
        for r in group:
            v = vmul(r.tau, r.L / r.width)
            t = size(vsub(v, vel))
            rv += r.L * r.rad
            s1 += r.L * r.rad + t * r.width + Q("1.01") * r.spread
            s2 += 2 * r.L2 * r.rad * r.rad + 2 * (
                inner(r.tau, r.tau) * (r.L2 - r.L * r.L / r.width) + r.width * t * t
            )
        # L1 and L2^2 without the exceptional, unlocated speed slack.
        chunks.append(
            (w, vel, up(rv + Q("3e-12") * w), up(s1), up(s2), max(r.hi for r in group) - Q(1, 4))
        )
    assert len(chunks) == 20 * n
    ave = vavg(vmul(v, h) for h, v, *_ in chunks)
    print(
        k,
        "model chord, L1 averaged, L1 total, L2",
        fmt(
            *ave,
            sum(x[2] for x in chunks),
            sum(x[3] for x in chunks),
            su(sum(x[4] for x in chunks)),
        ),
    )
    return chunks, gap


def cross(x, y):
    return tuple(x[i - 2] * y[i - 1] - x[i - 1] * y[i - 2] for i in range(3))


def normed(x):
    return vq(vmul(x, 1 / size(x)))


def frame(t):
    # These trigonometric-looking coefficients serve only as prescribed rationals.
    # The closest exact frame is defined by normalizing, projecting, normalizing.
    t = normed(t)
    x = normed(vsub(N_b, vmul(t, inner(N_b, t))))
    f = normed(vsub(x, vmul(cross(t, x), Q(".050"))))
    y = vq(cross(t, f))
    g = vq(vadd(vmul(f, Q(-1, 2)), vmul(y, s3 / 2)))
    w = vq(cross(t, g))
    tol = Q("1e-10")
    assert abs(inner(t, t) - 1) < tol and abs(inner(t, f)) < tol and abs(inner(f, f) - 1) < tol
    assert size(vsub(y, cross(t, f))) < tol and size(vsub(w, cross(t, g))) < tol
    assert size(vsub(g, vadd(vmul(f, Q(-1, 2)), vmul(y, s3 / 2)))) < tol
    # Normalizing t, projecting f to its orthogonal plane then normalizing
    # changes those vectors by < 1e-9; all exact frame vectors within 1e-8.
    return t, f, g, y, w


def improve(rows, gap):
    L = sum(r.L for r in rows)
    dl = gap + Q("9.1e-8") * L
    pref = z3
    for r in rows:
        t, f, g, y, w = frame(r.tau)
        d = up(size(vsub(t, r.tau)) + r.rad + Q("2e-9"))
        assert d < Q(".03") and inner(t, cross(N_b, N_a)) > Q(".7")
        # Sine of axial rotation on b and a differs by <= 2*d^2.
        lo = Q(-1)
        hi = Q(1)
        for n, F, Y, radius in [(N_b, f, y, Q(".110001")), (N_a, g, w, Q(".110001"))]:
            assert size(vsub(n, F)) < Q(".16")
            axial = max(0, abs(inner(n, t)) - d - Q("2e-8"))
            rad = su(radius * radius - axial * axial) + Q("2e-8") + 2 * d * d
            center = inner(n, Y)
            lo = max(lo, center - rad)
            hi = min(hi, center + rad)
        assert lo <= hi
        bnd = max(abs(lo), abs(hi)) ** 2 + d * d
        assert bnd < Q(".01")
        ang = su(bnd + bnd**2) + Q("1e-7")
        # Norm of (x+y/2)I-(sqrt3/2)yJ on the normal plane.
        var = (r.var["a"] + r.var["b"] + r.var["sum"]) / 2
        r.dd = up(
            Q("1.155") * (r.err["a"] + r.err["b"] + ang * var)
            + (d + Q("1e-7")) * min(r.var["a"], r.var["b"])
            + Q("1e-11")
        )
        r.osc = up(Q(".578") * var + Q("1e-12"))
        acc = vq(vmul(vsub(vmul(f, r.val["a"]), vmul(g, r.val["b"])), 2 / s3))
        r.model = vadd(pref, vmul(acc, Q(1, 2)))
        pref = vadd(pref, acc)
    mid = vavg(vmul(r.model, r.L / L) for r in rows)
    off = vsub(vmul(vsub(U, A), 1 / L), mid)
    global_err = (
        Q("2.31") * (Q("5.3e-6") + dl / 5)
        + (CHORD_ERR + dl) / L
        + sum(r.L * r.osc for r in rows) / L
    )

    for r, rad in zip(rows, transport(rows, L, global_err, False), strict=True):
        r.tau = vq(vadd(off, r.model))
        r.rad = up(rad + Q("1.82e-7"))
        assert size(r.tau) < Q("1.01")
    print(
        "48 refined radial min, mean, max",
        fmt(min(r.rad for r in rows), sum(r.L * r.rad for r in rows) / L, max(r.rad for r in rows)),
    )
