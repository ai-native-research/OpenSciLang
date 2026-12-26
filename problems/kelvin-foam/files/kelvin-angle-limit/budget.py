"""Exact finite inequalities of the two-graph proof in angles.md.

Only the Python standard library. No files, floats, randomness or network.
The planar and spherical geometry is proved in the text, not by this script.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
"""

from fractions import Fraction as F
from functools import cache
from math import comb, factorial, isqrt


def check(ok, detail=None):
    if not ok:
        raise ArithmeticError(detail or "failed enclosure")


def q(x):
    return F(str(x))


grid = 10**18
unit = F(1, grid)


def root(x):
    a = F(isqrt(x * grid**2 // 1), grid)
    check(a * a <= x < (a + unit) ** 2)
    return a


def atan(x, n):
    check(0 <= x < 1)
    return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(n))


pl = q("3.14159265358979323")
ph = pl + F(1, 10**17)
check(pl < 4 * sum(atan(F(1, t), 32) for t in (2, 3)))
check(ph > 4 * sum(atan(F(1, t), 33) for t in (2, 3)))
rl, rh = root(3), root(3) + unit
sl = q("4.83597586204940")
check(sl**3 < 36 * pl < 36 * ph < (sl + F(1, 10**14)) ** 3)


def cos_low(t):
    check(0 <= t <= q("2.16"))
    return sum((-1) ** j * t ** (2 * j) / factorial(2 * j) for j in range(10))


def tan_low(t):
    check(0 <= t <= 1)
    sn = sum((-1) ** j * t ** (2 * j + 1) / factorial(2 * j + 1) for j in range(8))
    cs = sum((-1) ** j * t ** (2 * j) / factorial(2 * j) for j in range(9))
    check(cs > 0 and sn >= 0)
    return sn / cs


def trunc(x, places=10):
    return F(x * 10**places // 1, 10**places)


def floor_text(x, places=9):
    n = x * 10**places // 1
    check(x >= 0)
    return str(n // 10**places) + "." + str(n % 10**places).zfill(places)


# Constants in the text. Degree j=7 includes all j>=7.
cut = q("4.907")
P = q(".0144")
tau = q("1.022")
B = q("1.007069")
B0 = q("1.00752")
Q0 = q(".950")
Q = q(".98135")
d0, d1 = q(".04920"), q(".00825")
extra = Q - 12 * (d0 + d1)
p6 = root(8 * rh) + unit
JSET = (0, 3, 4, 5, 6, 7)
euler = q(".04785")
u0 = q(".286")
L = q(".10")
mu = u0 * L
LOW, HIGH = q(".1158"), q(".0206")
OMEGA = q(".095")
gaps = {2: q("1.26"), 3: q(".76"), 4: q(".33")}
small = {2: q(".10"), 3: q(".08"), 4: q(".0399")}
shift = q(".08")
loss, charge, tax, big = q(".0073"), q(".030254"), q(".001055"), q(".0122")
gain = q(".03207")
limit = q("1.484")


def constants():
    gamma = 36 * pl / cut**3
    vmax = (4 - gamma - root(gamma * (8 + gamma))) / 8
    check(0 < gamma < 1 and gamma > q(".957"))
    check(vmax < P + q(".45") * P**2)
    check(B + Q * P < q("1.03") and B0 + Q0 * P < q("1.03"))
    check(B0 > B and B0 + Q0 * P <= B + Q * P)
    check(B0 + (Q0 - Q) * P > 1)
    check(F(1, 12) < 4 * pl / (q("3.29") ** 2 * p6**2))  # perimeter on small faces
    check(q(".288") ** 2 < F(1, 12))
    check((1 - 1 / q("3.29")) ** 2 > 4 * F(1, 24))
    check(q("1.38") * q("3.29") - 3 > q("1.54"))
    check(q(".03") / q("1.54") < 3 * pl / cut**3)
    # 2D disk loss for optimal 5- and 6-sided comparison polygons.
    t2lo = 5 - 2 * (root(5) + unit)
    t2hi = 5 - 2 * root(5)
    r5 = (1 + t2lo) / (1 + t2lo / 3)  # lower bound for squared truncation radius
    check(1 < r5 and (1 + t2hi) / (1 + t2hi / 3) < q("1.30"))
    b5 = 1 - 5 * (root(t2hi) + unit) / (pl * (1 + t2lo / 3))
    b5hi = 1 - 5 * root(t2lo) / (ph * (1 + t2hi / 3))
    check(b5 > q(".01668") and ((r5 - 1) ** 2 - b5hi) / 5 > q(".0144"))
    check(1 - 9 * rh / (5 * pl) > q(".0076079"))
    # 1+.82*p suffices for a<=1.35. Cost of missing small faces.
    check(2 * q(".82") > 4 * q(".3") * q("1.35"))
    check(q(".82") + 2 * F(1, 12) < q(".987"))
    check(q(".987") / (gamma * (1 - P / 2)) < q("1.04"))
    check(q("1.38") * q("3.29") * tau - (2 * tau + B0) > q("1.58"))
    # Bound F(v)/(v_star-v) using v>=p, v_star<=1.03p.
    # Clear 1-3v_star, drop +2.5p v_star and divide by p.
    check(q("8.5") - 8 * q("1.03") - P * (8 + 2 * q("1.03") ** 2) > 0)
    check(P / (1 - P / 2) < q(".01451"))
    check(4 * d0 < extra < 6 * d0)
    check(12 * (d0 + d1) == q(".6894"))
    print("Ball comparison, graph constants, required surplus", extra)


def bernstein(poly, l, r):
    """Certify positive on [l,r]. Return number of final intervals."""
    n = len(poly) - 1
    t = [
        sum(poly[k] * comb(k, j) * l ** (k - j) for k in range(j, n + 1)) * (r - l) ** j
        for j in range(n + 1)
    ]
    c = [sum(t[j] * F(comb(i, j), comb(n, j)) for j in range(i + 1)) for i in range(n + 1)]

    def divide(c, depth):
        if min(c) > 0:
            return 1
        check(depth < 28 and c[0] > 0 and c[-1] > 0, (poly, l, r))
        a, b = [], []
        while c:
            a.append(c[0])
            b.append(c[-1])
            c = [(x + y) / 2 for x, y in zip(c, c[1:])]
        return divide(a, depth + 1) + divide(b[::-1], depth + 1)

    return divide(c, 0)


def bonus(j, y):
    if j >= 7:
        return F(0), F(0)
    g = q(".0076079") if j == 6 else q(".01668") + q(".0144") * (5 - j)
    n = F(14, 3) if j == 6 else F(5)
    return g * (1 + y / 2), -g * y * n


@cache
def certify(k, C, due):
    # a=t^2. The bonus is used only on .5 <= t <= 1.16.
    check(C > 0 and q("1.16") ** 2 < q("1.35"))
    return endpoint(k, C, due, B, q(".01451")) + endpoint(k, C, due, B0, F(0))


def endpoint(k, C, due, b, y):
    s = 0
    for j in JSET:
        m, n = bonus(j, y)
        p = [-d0 * (6 - k) - d1 * (6 - j) - due, tau * C, -2 * tau - b, 0, 1]
        # On the two outer intervals it suffices to take j=0.
        if j == 0:
            s += bernstein(p, q(".288"), q(".5"))
            s += bernstein(p, q("1.16"), F(2))
            check(16 > 2 * (2 * tau + b))
        s += bernstein(p[:4] + [1 + m, 0, n], q(".5"), q("1.16"))
    return s


def coef(area):
    return trunc(root(2 * area / rh))


def base():
    # R=1.5. Controls degrees 0 to 3 by four elementary cap sums.
    z = q(".842")
    check(cos_low(z) + z**20 / factorial(20) < F(2, 3))
    check(cos_low(ph / 4) > F(2, 3))
    check(cos_low(ph / 5) > 1 / q("1.31"))
    A = F(9, 4)
    low = [A * pl - k * (A * z - root(A - 1)) for k in range(4)]
    low.extend([F(4), 5 * tan_low(pl / 5), None, 7 * tan_low(pl / 7), 8 * tan_low(pl / 8), pl])
    C = list(
        map(
            q,
            [
                "2.856",
                "2.695",
                "2.523",
                "2.339",
                "2.149",
                "2.048095",
                "2",
                "1.97294",
                "1.95610",
                "1.904",
            ],
        )
    )
    pieces = 0
    for k, c in enumerate(C):
        if k == 6:
            check(c == 2)  # exact 2*sqrt(3); ordinary quartic factors
        else:
            check(c <= coef(low[k]))
            pieces += bernstein([-euler * (6 - k), c, -3, 0, 1], q(".288"), F(2))
        pieces += certify(k, c, F(0))
    # After dropping large angles, use R<=1.31, k=0..4.
    for k in range(5):
        area = pl * q("1.31") ** 2 - k * cap(q("1.31") ** 2, F(1))[1]
        pieces += bernstein([-euler * (6 - k), coef(area), -3, 0, 1], q(".288"), F(2))
        pieces += certify(k, coef(area), list(map(q, [".14", ".14", ".12", ".08", ".04"]))[k])
    # k>=14 uses the same disk bound as k>=9, charged at k=14.
    pieces += certify(14, C[9], extra)
    # Count bound (A16) before deleting the long arcs. The radius is 1.5.
    check((q("3.29") - 2) * q("1.41") - B0 + q(".4") > q("1.04"))
    for k, c in enumerate(C):
        # Reuse the one-face test with modified linear, quadratic and constant terms.
        a = q("1.41") * c / tau
        db = 2 * (q("1.41") - tau) - q(".4")
        due = q(".4") + (q(".061") - d0) * (6 - k)
        pieces += endpoint(k, a, due, B + db, q(".01451"))
        pieces += endpoint(k, a, due, B0 + db, F(0))
    print("Base, counts and auxiliary degrees, Bernstein pieces", pieces)


@cache
def cap(A, w):
    """Enclose planar cap area. A is the squared radius."""
    check(0 < w and w * w <= A)
    if w * w == A:
        return F(0), F(0)
    a = root(A - w * w)
    u, v = a / w, (a + unit) / w
    if u < F(1, 2):
        check(v < q(".51"))
        theta0 = atan(u, 28)
        theta1 = atan(v, 29)
    else:
        check(v < 1)
        theta0 = pl / 4 - atan((1 - u) / (1 + u), 21)
        theta1 = ph / 4 - atan((1 - v) / (1 + v), 20)
    lo = trunc(A * theta0 - w * (a + unit), 14)
    hi = trunc(A * theta1 - w * a, 14) + F(1, 10**14)
    check(0 < lo < hi)
    return lo, hi


def credit(t):
    # Lower bound on u(beta) for all beta >= t, uniformly in z <= .208.
    z = q(".208")
    if t < q(".411"):
        return F(0)
    check(2 * atan(z, 17) < q(".411"))
    h = 2 * (tan_low(t / 2) - z) / (1 + z * z) - t + 2 * atan(z, 16)
    check(h > 0 and ph / 3 < q("1.05"))
    return h / q("1.05")


def yl(u):
    return min(q("1.02") * u, q(".72") * u + q(".015"), LOW)


def yh(u):
    return min(q(".55") * u, q(".32") * u + q(".0046"), HIGH)


def sphere():
    end = q("1.56")
    mid = q(".8")
    check(end < pl / 2 and credit(end) > q(".31"))
    a0, b0, c0 = q(".03065"), q(".0336"), q(".0995")
    check(2 * a0 + b0 < OMEGA and 2 * c0 - yh(credit(mid)) / L < OMEGA)
    frontier = F(0)
    stack = [(mid, end, 0), (F(0), mid, 0)]
    n = 0
    while stack:
        a, b, k = stack.pop()
        check(a == frontier and k <= 24, (a, b, k))
        v = cos_low(b)
        check(0 < v < 1)
        z = (1 - v) * (root(1 + 2 * v) + unit) / (1 + 3 * v)
        check(0 < z < 1)
        f = 2 * atan(z, 3) / 3
        u = (1 - v * v) / (1 + 2 * v)
        g = atan(u, 3) if u < F(1, 2) else ph / 4 - atan((1 - u) / (1 + u), 4)
        u = credit(a)
        fee = (yl(u) + yh(u)) / (2 * L)
        if f < a0 + fee and g < c0 + fee and (a >= mid or f < b0 + yh(u) / L):
            n += 1
            frontier = b
        else:
            c = (a + b) / 2
            stack.extend([(c, b, k + 1), (a, c, k + 1)])
    check(frontier == end)
    print("Spherical triangles, ordered intervals", n)


def single(first=2, stop=14, ceiling=limit):
    # A specified angular gap, no ceiling on its size.
    cut0 = q(".702")
    check(cos_low(cut0) > 1 / q("1.31"))

    def f(v):
        check(0 <= v <= ph)
        t = min(cut0, v)
        z = tan_low(t)
        return z + (1 + z * z) * (v - t)

    n = pieces = 0
    for k in range(first, stop):
        start = ceiling + gaps.get(k, 0)
        stack = [(start, 2 * ph, 0)]
        frontier = start
        while stack:
            a, b, level = stack.pop()
            check(frontier == a and level <= 24)
            # Lower bound: at max(a, 2*pi/k), then round pi down.
            x = max(a / 2, pl / k)
            area = f(x) + (k - 1) * f(max(F(0), pl - x) / (k - 1))
            try:
                count = certify(k, coef(area), (b - start) / 19)
            except ArithmeticError:
                c = (a + b) / 2
                stack.extend([(c, b, level + 1), (a, c, level + 1)])
                continue
            frontier = b
            n += 1
            pieces += count
        check(frontier == 2 * ph)
    print("One gap, ordered intervals", n, "Bernstein pieces", pieces)


def weights():
    # Disk radii at low degree with or without a transferred edge.
    for R, w in [(q("1.236"), F(1)), (q("1.257"), 1 + shift)]:
        for v in [q(".05"), q(".14")]:
            check(cap(R * R, w)[0] - cap(R * R, w + v)[1] > q("1.16") * yl(v))
    R = q("1.05")
    for v in [q(".02"), q(".05")]:
        check(cap(R * R, F(1))[0] - cap(R * R, 1 + v)[1] > yh(v))
    # Overlaps. Enclose the difference of the two half-angles at radius 1.085.
    rad = q("1.085")
    Z = rad**2
    A = Z + 2 * L
    diff = q(".162")
    # cos(arccos(1/rad)+diff) < .92/rad
    check(
        cos_low(diff) + diff**20 / factorial(20) - root(Z - 1) * (diff - diff**3 / 6) < 1 - shift
    )
    check(cos_low(q(".309")) > 1 / R)
    check((rad - R) * R * (2 * q(".309") - diff) > diff * L)
    plain = cap(Z, F(1))[1]
    mixed = cap(Z, 1 - shift)[1]
    gap = L * pl / 3 - cap(A, F(1))[1] + cap(Z, F(1))[0]
    check(gap > 0 and A <= q("1.31") ** 2)
    pieces = rows = 0

    def certify_range(k, area, due, top):
        nonlocal pieces, rows
        rows += 1
        coeff = q("1.16") if k < 6 else F(1)
        pieces += certify(k, coef(area), due)
        pieces += certify(k, coef(area + coeff * top), due + u0 * top)

    def disk(k, r, w, radius, due):
        a = F(radius, 1000) ** 2
        lower = (q("1.257") if r else q("1.236")) if k < 6 else R
        check(lower**2 <= a <= q("1.31") ** 2)
        area = pl * a - (k - r) * cap(a, F(1))[1] - r * cap(a, w)[1]
        certify_range(k, area, due, k * (LOW if k < 6 else HIGH))

    for k in range(2, 5):
        disk(k, 0, F(1), 1310, small[k])
    for r, radius in enumerate([1236, 1257, 1277, 1297, 1310, 1310]):
        disk(5, r, 1 + shift, radius, r * gain - tax)
    for r, radius in enumerate([1155, 1141, 1126, 1111, 1096, 1080, 1062]):
        disk(6, r, 1 - shift, radius, -r * charge)
    for k in range(7, 14):
        certify_range(k, pl * Z - k * plain, big * (k - 6), k * HIGH + 2 * ph * L)
    for r in range(7):
        for z in range(7 - r):
            if not (r + z):
                continue
            area = pl * Z - (6 - r) * plain - r * mixed + max(0, 6 - 2 * (r + z)) * gap
            certify_range(
                6, area, -r * charge - z * loss, 6 * HIGH + min(6, 2 * (r + z)) * ph * L / 3
            )
    print("Mixed supports:", rows, "rows, Bernstein pieces", pieces)
    final = mu * (4 * pl - 20 * OMEGA) - 12 * tax
    check(final > extra)
    total = final
    check(gain - charge > 2 * mu * OMEGA / 3)
    # The two cases of a single quadrilateral.
    check(
        cos_low(q(".5")) > 0
        and (q(".5") - q(".5") ** 3 / 6 + q(".5") ** 5 / 120) / cos_low(q(".5"))
        < q(".59") - q(".59") ** 3 / 6
    )
    check(4 * q(".59") == q("2.36"))
    check((yl(credit(F(1))) + 5 * yh(credit(F(1)))) / (2 * L) > q(".79"))
    for d in [1, 2]:
        excess = 4 * limit - 2 * pl + 19 * (extra - 2 * d0 * d)
        if d == 1:
            excess = max(q("2.36"), excess - q(".79"))
        hcost = 2 * d0 - 2 * tax - loss - mu * (10 * OMEGA / 3 + excess)
        total = min(total, final + d * hcost - (d - 1) * mu * gaps[3])
        check(total > extra)
    for k in range(2, 5):
        check(small[k] + tax * (6 - k) - loss * k > mu * (OMEGA * (8 * k - 30) / 3 + gaps[k]))
    for k in range(7, 14):
        check((big - tax) * (k - 6) > mu * OMEGA * (5 * (k - 6) + k) / 3)
    check(extra - 4 * d0 < q(".12") and 2 * gaps[4] < gaps[3])
    print("After both Euler sums: B =", B0, "Q =", Q0, "surplus >=", floor_text(total))


def counts():
    # (A16)--(A17). The root is bounded from above at the right endpoint.
    Z = q("5.0393")
    z = q(".208")
    a = trunc(pl / 3 - 2 * atan(z, 17) + 2 * z / (1 + z * z), 16)
    dh = ph / (9 * rl)
    check(a > 0)
    for m, lo, hi, low, high, small_cap, err in [
        (5661, "4.8930", "4.8951", 84, 88, ".00031", ".315"),
        (5701, "4.8868", "4.9017", 76, 98, ".014", "1.10"),
        (5690, "4.8878", "4.9006", 77, 96, ".012", ".88"),
        (5670, "4.8904", "4.8978", 80, 92, ".004", ".49"),
    ]:
        left, right = q("4.886"), q("4.907")
        head, parts = left, 0
        stack = [(left, right, 0)]
        while stack:
            x, y, level = stack.pop()
            check(x == head and level < 32, (x, y, m))
            gamma = 36 * pl / y**3
            v = (4 - gamma - root(gamma * (8 + gamma))) / 8
            f = (dh * (Z + m * (Z - x)) ** 2 + 720 / (Z + m * (Z - y))) / m
            p = 2 * rl * x * (a / (f + 2 * y**2 / (3 * (1 + z * z)))) ** 2
            check(v > 0 and p > 0)
            V = v / p**2 - B0 / p - Q0
            area = min((v / p - 1 - q(".5742") * p) / q("1.54"), p * V / q(".54"))
            upper = 1 / p + (v / p**2 - B / p - 12 * (q(".061") + d1)) / q(".4")
            if V < 0 or (
                x > q(lo)
                and y < q(hi)
                and v < q("1.03") * p
                and 0 <= area < q(small_cap)
                and (1 - area) ** 2 > (low - 1) * v
                and upper < high + 1
                and v / p**2 - B / p - 12 * (d0 + d1) < q(err)
            ):
                parts += 1
                head = y
            else:
                h = (x + y) / 2
                stack.extend([(h, y, level + 1), (x, h, level + 1)])
        check(head == right)
        print("Count and area", m, low, high, "ordered intervals", parts)


if __name__ == "__main__":
    constants()
    base()
    sphere()
    single()
    weights()
    counts()
