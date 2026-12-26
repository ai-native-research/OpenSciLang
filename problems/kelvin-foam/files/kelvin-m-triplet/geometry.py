"""Exact enclosures for material constants, Robin moments and curvature.
Raw arcs are read in their physical direction. Only the last local grid segment
is parametrized backwards in the moment basis. See proof.md sections 3 and 4.
"""

import json
from bisect import bisect_right
from collections import defaultdict
from math import factorial, isqrt

from inputs import Q, arc_bytes, raw

area0 = [
    (Q(".43801317402927") / 2, Q(".43801317403525") / 2),
    (Q(".30522875295197") / 2, Q(".30522875296525") / 2),
    (Q(".1381479051899790"), Q(".1381479051899791")),
]
J = Q(".000002062")
EG, EM = Q(".000010624"), Q(".001209")
mu = [Q(".00946080684661865234375"), Q(".015819966793060302734375"), Q(0)]
minimum = [Q(".00909"), Q(".01545"), Q(0)]
grid = tuple(map(Q, raw("goal")["knots"]))
assert tuple(k * 1000 for k in grid[:11]) == (0, 6, 18, 38, 66, 110, 166, 230, 312, 405, 500)
assert all(a + b == 1 for a, b in zip(grid, grid[::-1]))


def up(x, scale=1 << 76):
    return Q(-((-x * scale) // 1), scale)


def dn(x, scale=1 << 76):
    return -up(-x, scale)


def root(x, n=2, bits=76):
    assert x >= 0
    if not x:
        return Q(0), Q(0)
    z = (x.numerator << (bits * n)) // x.denominator
    if n == 2:
        a = isqrt(z)
    else:
        a, b = 0, 1 << ((z.bit_length() + n - 1) // n)
        while b - a > 1:
            m = (a + b) // 2
            if m**n <= z:
                a = m
            else:
                b = m
    lo = Q(a, 1 << bits)
    hi = Q(a + 1, 1 << bits)
    assert lo**n <= x <= hi**n
    return lo, hi


def su(x):
    return root(x)[1]


def fmt(*args):
    return " ".join(f"{float(x):.13g}" for x in args)


def scalar():
    # Jeong v2 pp. 14-15.
    r = Q("4.502612e-8")
    e = 2 * r
    disk = Q(".14")
    D = (Q("2.8") + Q("1.32")) * r / Q(".18")
    gd = 2 * D / (1 - D)
    assert max(2 * D + D * D, gd) < J
    q = 1 / (1 - e)
    t2 = (Q("1.30") / Q(".70") + 1) / Q(".98")
    H = (
        Q(".23")
        * root(Q(".45") * root(disk**-36, 25)[1] + 10 * root(disk**14, 25)[1] / Q(".56"), 4)[1]
    )
    T = Q(".23") * su(3 * root(disk**-18, 25)[1] + Q("10.5") * root(disk**7, 25)[1] / Q(".28"))
    dA = q * q * su(Q(".354") * (1 + t2)) * r + 3 * q**3 * e * H
    dk = q * q * su(t2) * r + 5 * q**3 * e * T
    lb = Q("1.02") * ((1 + e) ** 2 * dA * (2 * H + dA) + (2 * e + e * e) * H * H)
    le = Q("1.02") * su(8) * ((1 + e) * dk + e * T)
    a = 2 / Q(".18")
    b = Q(".66") / Q(".18")
    b4 = Q(".354") * (a / 144 + (1 + b) / 12)
    b6 = Q(".354") * b4 * (a / 12 + 3 * (1 + b))
    delta = b4 * lb + su(a * b4 * b4 + 4 * b * b6) * le
    assert gd + Q("1.02") * delta < EG and 144 * delta < EM
    assert lb < Q("2e-7") and le < Q("2.4e-6")
    print(
        "Material J, gd, Lb, Le, eg, em",
        fmt(2 * D + D * D, gd, lb, le, gd + Q("1.02") * delta, 144 * delta),
    )
    for j, name in enumerate(["A1", "A2", "A3_quarter"]):
        l, h = map(Q, raw("bulk")["combined"][name])
        m = 1 if j == 2 else 2
        assert area0[j][0] * m < l <= h < area0[j][1] * m
    for n, lo, hi in [
        ("12", ".586617", ".586619"),
        ("24", ".415771", ".415781"),
        ("48", ".483372", ".483376"),
    ]:
        l, h = map(Q, raw("curve")["branches"][n]["length"])
        assert Q(lo) < l < h < Q(hi)
    return r, up(lb), up(le)


def curvature(bounds):
    # Verify pi and exterior angle by bracketing zeros with alternating polynomials.
    pi = (Q("3.1415926535897932384626"), Q("3.1415926535897932384627"))
    ex = (Q("1.2309594173407746821349"), Q("1.2309594173407746821350"))
    for (x, y), a, z in [(pi, 1, Q(0)), (ex, 0, Q(1, 3))]:

        def trig(t, n, a=a):
            return sum((-1) ** i * t ** (2 * i + a) / factorial(2 * i + a) for i in range(n + 1))

        assert trig(x, 25) > z and trig(y, 24) < z
    r, lb, le = scalar()
    # fromhex recovers exactly the four binary64 limbs which are summed in Q
    p = sum(Q.from_float(float.fromhex(x)) for x in raw("sur")["jet_qd4_hex"][5])
    P = (p - r, p + r)
    assert P[0] > Q(".1662") and P[1] < Q(".1663")
    length = (Q(".483372") * (1 - 2 * r), Q(".483376") * (1 + 2 * r))
    sq = root(Q(3))

    def bound(n, j):
        return bounds[n, j]

    total = []
    m2 = []
    for i in (0, 1):
        pA = 2 * area0[0][i] * (1 + (2 * i - 1) * J)
        total.append(24 * pA * P[i] ** 2 - 216 * pi[1 - i] + 552 * ex[i])
        q2 = 2 * sum(bound(n, j)[i] for j in range(20) for n in ("2", "24"))
        bill = 4 * P[1 - i] * length[1 - i] / sq[i]
        m2.append(2 * (q2 + 2 * (2 * i - 1) * le - bill - 2 * pi[1 - i] + 5 * ex[i]))
    print("Gauss-Bonnet: I and true F2", fmt(*total, *m2))
    assert Q("1.195967272") < total[0] < total[1] < Q("1.195968785")
    assert Q(".030910714") < m2[0] < m2[1] < Q(".031639722")
    m1 = [x / 24 - y for x, y in zip(total, m2[::-1])]
    for i, (l, h) in enumerate([m1, m2]):
        print("F" + str(i + 1), "true half minima, welded half maxima", fmt(l / 2, (h + lb) / 2))
        assert l / 2 > minimum[i] and (h + lb) / 2 < mu[i]


family = {"12": ["flat12", "12"], "24": ["flat24", "24"], "48": ["a", "b", "2"]}


def arms():
    # first three columns: moments of signed lower density, then its square;
    # final three: moments of signed upper density.
    moments = defaultdict(lambda: [Q(0)] * 9)
    cost2 = defaultdict(lambda: Q(0))
    tails = set()
    reg = 0
    for k, ns in family.items():
        buf = arc_bytes(k)
        cur = Q(0)
        for line in buf.splitlines():
            x, y, en, speed = json.loads(line)
            u, v = Q(x), Q(y)
            i = bisect_right(grid, u) - 1
            assert cur == u < v <= grid[i + 1]
            cur = v
            w = grid[i + 1] - grid[i]
            l, h = (u - grid[i]) / w, (v - grid[i]) / w
            terminal = i == 19 or (i == 0 and k != "12")
            if i == 19:
                l, h = 1 - h, 1 - l
            if not en:
                assert terminal and l == 0 and v - u == Q(1, 2**52) and speed == 0
                tails.update((n, i) for n in ns)
                continue
            assert set(en) == set(ns) and 2**38 < speed <= 2**40
            # Mean and quadratic mean of 1-2x by Simpson's rule.
            mean = 1 - h - l
            sq = ((1 - 2 * l) ** 2 + 4 * mean**2 + (1 - 2 * h) ** 2) / 6
            for n in ns:
                r, s = (z * w / (2**40) for z in en[n])
                assert r <= s
                a = moments[n, i]
                # degree-2 integration in the normalized coordinate, NOT arc length twice
                for j, t in enumerate([r, r * r, s]):
                    c = (h - l) * t
                    a[3 * j] += c
                    a[3 * j + 1] += c * mean
                    a[3 * j + 2] += c * sq
                if r < 0:
                    cost2[n, i] = max(cost2[n, i], r * r * (h if terminal else 1))
                reg += 1
        assert cur == 1
    assert reg == 112037 and len(tails) == 12 and len(moments) == 140
    print("Regular receiver pieces, end receivers", reg, len(tails))
    return moments, cost2, tails


def tail_adjust(m, c2, tails, c):
    y = Q(1, 2**52) / grid[1]
    M = {k: [(x, x) for x in row] for k, row in m.items()}
    C = {k: su(c2[k]) for k in M}
    for k in tails:
        C[k] = max(C[k], c * root(y**7, 50, 110)[1])
        for j, power in enumerate([1, 2, 1]):
            p = Q(25 - 9 * power, 25)
            # positive moments by factoring the singular total integral
            a, b = root(y ** (25 - 9 * power), 25, 110)
            for d, q in enumerate(
                [1, 1 - 2 * y * p / (p + 1), 1 - 4 * y * p / (p + 1) + 4 * y * y * p / (p + 2)]
            ):
                x = c**power * q / p * (-1 if j == 0 else 1)
                z = m[k][3 * j + d]
                M[k][3 * j + d] = z + min(x * a, x * b), z + max(x * a, x * b)
    return M, C


def verify():
    m, c2, tails = arms()
    M, C = tail_adjust(m, c2, tails, Q(".0043"))
    assert len(raw("mom")) == len(M)
    seen = set()
    for n, i, row, cap in raw("mom"):
        k = (n, i)
        assert k not in seen
        seen.add(k)
        for (l, r), (a, b) in zip(row, M[k][:7], strict=True):
            assert Q(l, 2**42) <= a <= b <= Q(r, 2**42)
        assert C[k] <= Q(cap, 2**42)
    print("Original integral checks", 7 * len(seen), "and negative-part controls", len(seen))
    # A coarser tail follows directly from §3.5 + speed in [1/4,1].
    coarse = Q(".02")
    assert (2 * Q(".23")) ** 50 < 3**25 * Q(".27") ** 50 * Q(".97") ** 18
    assert coarse**25 * (grid[1] / 4) ** 9 > (Q(".27") * grid[1]) ** 25
    M, C = tail_adjust(m, c2, tails, coarse)
    # fresh outward enclosure at 2^-53. No values from the stored moment table are reused.
    M = {k: [(dn(a, 1 << 53), up(b, 1 << 53)) for a, b in v] for k, v in M.items()}
    C = {k: up(a, 1 << 53) for k, a in C.items()}
    curvature({k: (row[0][0], row[6][1]) for k, row in M.items()})
    return M, C
