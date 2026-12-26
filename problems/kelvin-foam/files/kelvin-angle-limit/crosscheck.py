"""Second calculation of E3b, F5, T2, T4 and T8, plus two local checks in C7.
Run from the project root with -I -B -S. Python 3.9+, standard library.
Only planes88.txt is read. No network, imports from check.py or floats.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, lcm
from pathlib import Path


def require(ok):
    if not ok:
        raise ArithmeticError("invalid enclosure or certificate")


def above(x, k=2):
    """Smallest point of a fixed mesh at least as large as x**(1/k)."""
    x = F(x)
    q = 10**20
    a, b = 0, 1000 * q
    while b - a > 1:
        m = (a + b) // 2
        if m**k * x.denominator < x.numerator * q**k:
            a = m
        else:
            b = m
    require(F(a, q) ** k < x <= F(b, q) ** k)
    return F(b, q)


def below(x, k=2):
    return above(x, k) - F(1, 10**20)


# pi/6 = asin(1/2). Ratios of consecutive terms are below 1/4.
def term(i):
    return F(comb(2 * i, i), 2 * 16**i * (2 * i + 1))


pl = 6 * sum(term(i) for i in range(66))
ph = pl + 8 * term(66)
sl, sh = below(36 * pl, 3), above(36 * ph, 3)
dh = ph / (9 * below(3))
kl = pl * sl * below(2 * below(3)) / 3


def add(*polynomials):
    result = [0] * max(map(len, polynomials))
    for p in polynomials:
        for i, x in enumerate(p):
            result[i] += x
    return result


def mul(*factors):
    result = [1]
    for p in factors:
        if not isinstance(p, list):
            p = [p]
        c = [0] * (len(result) + len(p) - 1)
        for i, x in enumerate(result):
            for j, v in enumerate(p):
                c[i + j] += x * v
        result = c
    return result


def power(p, k):
    require(k >= 0)
    return mul(*([p] * k))


def positive(a, width=F(1)):
    """Prove positivity on [0,width] with Bernstein coefficients."""
    n = len(a) - 1
    coeff = [x * width**i / F(comb(n, i)) for i, x in enumerate(a)]
    den = lcm(*(x.denominator for x in coeff))
    vals = [int(v * den) for v in coeff]
    b = [sum(comb(k, j) * vals[j] for j in range(k + 1)) for k in range(n + 1)]

    def certify(c, depth):
        if min(c) > 0:
            return 1
        require(depth < 32 and c[0] > 0 and c[-1] > 0)
        # de Casteljau subdivision at 1/2. Multiply both halves by 2**n.
        left, right = [], []
        while c:
            left.append(c[0] << (len(c) - 1))
            right.append(c[-1] << (len(c) - 1))
            c = [x + y for x, y in zip(c, c[1:])]
        return certify(left, depth + 1) + certify(right[::-1], depth + 1)

    return certify(b, 0)


def five():
    for n, z, c, gap in [
        (680, "5.237", "5.44", ".009"),
        (950, "5.20", "5.65", ".023"),
        (1880, "5.13", "6", ".014"),
        (2600, "5.10", "6.13", ".020"),
        (5500, "5.0393", "6.38", ".052"),
        (10000, "5", "6.52", ".099"),
    ]:
        lam = F(n - 2, n)
        e = F(z) - sl
        p = above(e) * (2 * sh**2 / 3 + F(13, 5) * e + dh * e**2)
        q = dh * max((n - 1) * e * e * above(e), above(F(c) ** 5))
        poly = [lam * kl - F(gap), -p - q, F(73, 25) * lam * (F(z) - sh), 2 * q, 0, -q]
        print("F5", n, "gap >", gap, "Bernstein pieces", positive(poly))


def segment(poly, lo, hi):
    # Translate to [0, hi-lo].
    return positive(
        [
            sum(poly[j] * comb(j, i) * lo ** (j - i) for j in range(i, len(poly)))
            for i in range(len(poly))
        ],
        hi - lo,
    )


def cap_segment(B, Q, C, m, count, left, right):
    D = Q / B**2
    A = F(1, 3) + D / 2
    fixed = B == F("1.00752")
    g = [1, A, C, 1] if fixed else [1, A, C]
    t = [0, 1]
    g4 = power(g, 4)
    v = add(mul(t, g, g), mul(D, t, t))  # v0 times g^4
    poly = add(
        mul(power([1, -1], 3), g4, add(g4, mul(-1, v))), mul(-1, power(add(g4, mul(-2, v)), 2))
    )
    require(poly[:3] == [0] * 3)
    require(0 < D < 1 and C < 0 < A + C / 24)
    require(positive(poly[3:], F(1, 24)) == 1)
    s, s1 = F("4.83597586204940"), F("4.83597586204941")
    b, d = F("1.04719755119659"), F(".20153326269270")
    require(s < sl < sh < s1 and 0 < m**4 < 12 * B * B and m > 0 and b < pl / 3 and d > dh)
    z = F("5.0393")
    require((z - s) / z < F(1, 24))
    x = [0, 0, 1]
    S, S1 = add([s], x), add([s1], x)
    G = mul(m, add(mul(S, S), mul(A, x, S), mul(C, x, x)))
    if fixed:
        G = add(G, mul(m / z, x, x, x))
    R = mul(S, [0, 1])
    U = mul(F(1, 3), S1, S1, R)
    require(segment(add(G, mul(-2, U)), left, right) == 1)
    H = add(
        mul(b, power(G, 9)),
        *(
            mul(F(2 * (-1) ** (j + 1), 2 * j + 1), power(U, 2 * j + 1), power(G, 8 - 2 * j))
            for j in range(5)
        ),
    )
    delta = add([z], mul(-1, S))
    q = add([F(".0012")], mul(d / count, power(add(mul(count, delta), [z]), 2)))
    pieces = []
    for rhs in (mul(120, delta), q):
        if fixed:
            h = F(".208")
            arc = sum((-1) ** j * h ** (2 * j + 1) / (2 * j + 1) for j in range(11))
            factor = b - 2 * arc + 2 * h / (1 + h * h)
            final = add(mul(factor, G), mul(-2 / (1 + h * h), U), mul(-1, rhs, R))
            require(len(final) == 8)
        else:
            final = add(H, mul(-1, rhs, power(G, 8), R))
            require(len(final) == 64)
        pieces.append(segment(final, left, right))
    print("T2 m0", count, "B", B, "Q", Q, "degree", len(final) - 1, "Bernstein pieces", *pieces)


def cap():
    a, end, cut = F(0), F(".452"), F("4.907")
    m, m1 = F("1.861209718204"), F("1.86777657910")
    lo, hi = F(".26650"), F(".26651")
    require(lo**2 < cut - sh < cut - sl < hi**2 and F("5.0393") - sl < end**2)
    cap_segment(F(1), F(".45"), F("-.16"), m, 5599, a, end)
    l, h = F(".25695"), F(".25696")
    require(l * l < F("4.902") - sh < F("4.902") - sl < h * h)
    cap_segment(F("1.00588"), F(".62"), F("-.28126"), F("1.86667365456"), 5635, a, h)
    cap_segment(F(1), F(".5742"), F("-.247"), m, 5635, l, end)
    cap_segment(F("1.007069"), F(".6894"), F("-.34654"), m1, 5644, a, hi)
    cap_segment(F(1), F(".45"), F("-.16"), m, 5644, lo, end)
    p, q = F(".25104"), F(".25105")
    require(p * p < F("4.899") - sh < F("4.899") - sl < q * q)
    cap_segment(F("1.00752"), F(".95"), F("-.64784"), F("1.86819475946"), 5660, a, q)
    cap_segment(F("1.007069"), F(".6894"), F("-.34654"), m1, 5660, p, hi)
    cap_segment(F(1), F(".5742"), F("-.247"), m, 5660, lo, end)
    lower, upper = F(".22367"), F(".26650")
    require(lower**2 > F("4.886") - sl and upper**2 < F("4.907") - sh)
    cap_segment(F("1.00752"), F(".95"), F("-.64784"), F("1.86819475946"), 5701, a, lower)
    cap_segment(F(1), F(".5742"), F("-.247"), m, 5701, upper, end)


def dot(p, q):
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]


def cross(p, q):
    return (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0])


def dist2(p, q):
    return sum((x - y) ** 2 for x, y in zip(p, q))


def planes():
    seeds = []
    for i in range(3):
        for a, b in product((-1, 1), repeat=2):
            p = [a * 1000000, b * 1618034, 0]
            seeds.append(tuple(p[i:] + p[:i]))
    sites = [(p, 10040) for p in seeds]
    sites.extend(
        (tuple(3415 * x + 6585 * y for x, y in zip(p, q)), 10000)
        for p in seeds
        for q in seeds
        if p != q and dist2(p, q) < 5 * 10**12
    )
    sites.extend(
        (tuple(map(sum, zip(p, q, r))), 9995)
        for p, q, r in combinations(seeds, 3)
        if max(dist2(p, q), dist2(q, r), dist2(r, p)) < 5 * 10**12
    )
    require(len(sites) == 92)
    for p, H in sites:
        r = 10**7
        den = isqrt(dot(p, p) * r**2) + abs(p[2]) * r
        a, b = ((F(v * r**2, den) + F(1, 2)) // 1 for v in p[:2])
        T = r * r + a * a + b * b
        n = (2 * a * r, 2 * b * r, (r * r - a * a - b * b) * (1 if p[2] >= 0 else -1))
        require(dot(n, n) == T * T)
        yield n, H * T, T


def atan_sum(u, count):
    return sum((-1) ** i * u ** (2 * i + 1) / (2 * i + 1) for i in range(count))


def cells88(kind):
    if kind == "A":
        rows = Path(__file__).with_name("planes88.txt").read_text(encoding="ascii").splitlines()
        for row in rows:
            x, y, z, h = map(int, row.split())
            require(h == 10**7)
            yield (x, y, z), h, None
    else:
        seeds = [
            (5782, 5782, 5782),
            (7250, 3979, -5628),
            (7604, 464, -6428),
            (7977, 5623, 2217),
            (8402, 2665, 4740),
            (8513, 4906, -1893),
            (9392, 1201, -3243),
            (9775, 2028, 793),
        ]
        for x, y, z in seeds:
            orbit = {
                (a * i, b * j, c * k)
                for (a, b, c) in [(x, y, z), (z, x, y), (y, z, x)]
                for (i, j, k) in product((1, -1), repeat=3)
                if i * j * k == 1
            }
            require(len(orbit) == (4 if x == y else 12))
            for p in sorted(orbit):
                yield p, 10000, None


def polyhedron(kind):
    # The unknown is scale*X. Normal lengths need not be integers.
    old = kind == "92"
    scale = 10000 if old else 1
    geo = list(planes() if old else cells88(kind))
    n, d, _ = zip(*geo)
    count = len(n)
    require(count == (92 if old else 88) and min(d) > 0)
    sqnorm = [dot(v, v) for v in n]
    for k in range(3):
        for sign in (1, -1):
            require(any(6 * sign * v[k] > 5 * isqrt(r - 1) + 5 for v, r in zip(n, sqnorm)))
    for i in range(count):
        require(all(dot(n[i], n[j]) * d[i] < d[j] * sqnorm[i] for j in range(count) if j != i))
    adj, vertices = {}, []
    for i, j, k in combinations(range(count), 3):
        ij = cross(n[i], n[j])
        det = dot(ij, n[k])
        if not det:
            continue
        jk, ki = cross(n[j], n[k]), cross(n[k], n[i])
        y = tuple(a * d[k] + b * d[i] + c * d[j] for a, b, c in zip(ij, jk, ki))
        if det < 0:
            y, det = tuple(-x for x in y), -det
        if any(dot(y, q) > h * det for q, h, _ in geo):
            continue
        require(sum(dot(y, q) == h * det for q, h, _ in geo) == 3)
        for edge in combinations((i, j, k), 2):
            adj.setdefault(edge, []).append(len(vertices))
        vertices.append(tuple(F(x, scale * det) for x in y))
    require(len(set(vertices)) == len(vertices) == 2 * count - 4 and len(adj) == 3 * count - 6)
    require(Counter(Counter(i for edge in adj for i in edge).values()) == {5: 12, 6: count - 12})
    A0, A1, V, w0, w1 = [F(0)] * 5
    resolution = 10**20
    for (i, j), (v1, v2) in adj.items():
        a, b = vertices[v1], vertices[v2]
        cr = cross(a, b)
        for k in (i, j):
            tri = abs(dot(n[k], cr)) / 2
            require(tri > 0)
            A0 += below(tri**2 / sqnorm[k])
            A1 += above(tri**2 / sqnorm[k])
            V += tri * d[k] / (3 * scale * sqnorm[k])
        sq = dist2(a, b)
        h = dot(n[i], n[j])
        require(h > 0)
        # secant of beta. tan^2(beta/2)=(sec(beta)-1)/(sec(beta)+1).
        s = F(sqnorm[i] * sqnorm[j], h * h)
        c0, c1 = below(s), above(s)
        require(1 < c0 < c1 < 2)
        arg0 = below((c0 - 1) / (c0 + 1))
        arg1 = above((c1 - 1) / (c1 + 1))
        require(0 < arg0 < arg1 < 1)
        low = pl / 3 - 2 * atan_sum(arg1, 17)
        high = ph / 3 - 2 * atan_sum(arg0, 18)
        require(0 < low < high)
        w0 += (resolution * below(sq) * low) // 1
        w1 += (resolution * above(sq) * high) // 1 + 1
    vl, vh = below(V, 3), above(V, 3)
    S0, S1 = A0 / vh**2, A1 / vl**2
    F0, F1 = w0 / (resolution * vh), w1 / (resolution * vl)
    if old:
        require(F("13.00437362") < A0 < A1 < F("13.00437364"))
        require(F("4.33599138") < V < F("4.33599140"))
        require(F("4.890619") < S0 < S1 < F("4.890620"))
        require(F("25.721736") < F0 < F1 < F("25.721737"))
        c, N = F("8.1876"), 5706
    else:
        if kind == "A":
            sv, fv = F("4.893153957999"), F("24.839850303624")
            c, N = F("7.9069"), 5702
        else:
            sv, fv = F("4.893150218863"), F("24.835876086276")
            c, N = F("7.9056"), 5701
        require(sv < S0 < S1 < sv + F(1, 10**12))
        require(fv < F0 < F1 < fv + F(1, 10**12))
    # Prove the two strict comparisons by raising positive quantities
    # to the fourth power. (sqrt(9*sqrt(3)*H))^4 = 243 H^2.
    z = F("5.0393")
    require((pl * c - F1) * (N - 1) > 1 and (N - 1) * c > 100)
    spare = (N + 1) * z - N * S1 - 6 / (N * c)
    require(spare > 0 and spare**4 > 243 * (N * c) ** 2)
    opposite = N * z - (N - 1) * S0
    require(0 < opposite**4 < 243 * ((N - 1) * c) ** 2 and opposite > 0)
    print(
        kind,
        comb(count, 3),
        "triples,",
        len(vertices),
        "vertices,",
        len(adj),
        "edges,",
        count,
        "faces. Rule succeeds at",
        N + 1,
        "and fails at",
        N,
    )


def projection():
    # An independent check of E3b. Reduce the first tangent coefficient
    # to a squared comparison; bound the second tangent at 27/20.
    c = F(59, 400)
    require(0 < c < F(1, 2))
    require(3 * (1 - c) ** 2 > ((2 - 4 * c) * ph / 3) ** 2)
    require((1 - c) * 800 / 1129 < pl / (3 * above(3)))
    require(ph / 2 + (1 - c) * (F(14, 47) - F(1080, 1129)) < pl / 3)
    dl = pl / (9 * above(3))
    require((F(".205") - dl) * F("13.35") ** 3 < F("8.3"))
    require(18 * above(3) * F(".032") < 1)
    # Clearing the denominators in the height iteration and final bound.
    for S, steps, limit in [
        (F("13.35"), (3200, 5580, 6000), F("8.3")),
        (F(200), (3200, 6414), F("7.23")),
    ]:
        for i, u in enumerate(steps):
            x = F(u, 100000)
            val = ph * x * x * S**3 / 2 + 1
            if i + 1 < len(steps):
                v = F(steps[i + 1], 100000)
                require(val < (dl - ph * v) * x**3 * S**6)
            else:
                require(2 * c * val < limit * x**3 * S**3)
    # Pyramid error for H >= 2500.
    rt = above(3, 4)
    require(3 * rt + F(6, 50**3) < F("3.949"))
    tail = (
        18 * dh * rt * (1 + F(1, 2 * 2500**3)) - pl * rt + (18 * dh + 2 * ph / below(3)) / 50**3
    )
    require(tail * F("3.949") < F("2.53"))
    # Convert T2 and the type T bounds into the two real-root comparisons.
    z = F("5.0393")
    x = z + 5660 * (z - F("4.8951"))
    require((F(".0012") - dh * F(".2775") * (z - F("4.8930")) ** 2) * x * 5660 > F("7.23"))
    t = F("5700.30732")
    y = z + t * (z - F("4.893150218864"))
    require(y - z > 580 and dl * y**3 - t * F("24.835876086277") * y > F("2.53"))
    r = z - F("4.9017")
    scale = (z + 5660 * r) * dl * (5660 * r * r - z * z / 5660)
    require(scale * F(".00043") > F("7.23") and scale * F(".00015") > F("2.53"))
    print("E3b and T8: both real infima in (5660.2775, 5700.30732)")


def jump():
    # Algebraic sanity checks only. Normal 1, f-=1, g-=0, f+=1+t, g+=t.
    f = [1, 1]
    Fjump = add(power(f, 6), [-1])
    Gjump = mul(6, power(f, 5), [0, 1])
    require(add(Fjump, mul(-1, Gjump))[:3] == [0, 0, -15])
    require(add(Fjump, Gjump)[1] == 12)

    def average(r):
        return 64 * (1 - (1 + r * r) ** (-5)) / (5 * r * r)

    require(average(F(1, 4)) > average(F(1, 2)))
    print("C7 test: first order cancels, wrong sign gives 12, disk means decrease")


if __name__ == "__main__":
    projection()
    five()
    cap()
    for name in ("92", "A", "T"):
        polyhedron(name)
    jump()
