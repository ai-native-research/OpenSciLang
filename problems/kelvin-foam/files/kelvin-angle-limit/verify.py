"""Independent rational recomputation of the one-face estimates in angles.md.
No imports from the other verifier. No nonstandard packages, files or floats.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
"""

from fractions import Fraction as F
from functools import cache
from math import factorial


def check(p, label=""):
    if not p:
        raise ArithmeticError(label)


def arctan(x, n):
    check(0 <= x < 1)
    return sum((-1) ** k * x ** (2 * k + 1) / (2 * k + 1) for k in range(n))


def sine(x, n):
    check(0 <= x <= 2)
    return sum((-1) ** k * x ** (2 * k + 1) / factorial(2 * k + 1) for k in range(n))


def cosine(x, n):
    check(0 <= x <= 2)
    return sum((-1) ** k * x ** (2 * k) / factorial(2 * k) for k in range(n))


def down(x):
    return F(x * 10**15 // 1, 10**15)


def enclose(x):
    """Binary grid. Both bounds are strict for positive input."""
    check(x > 0)
    a, b = 0, 1 << 75
    while b - a > 1:
        m = (a + b) // 2
        if (m * m) * x.denominator > (x.numerator << 132):
            b = m
        else:
            a = m
    v, w = F(a - 1, 2**66), F(b, 2**66)
    check(0 < v and v * v < x < w * w)
    return v, w


# atan(1/5)*4-atan(1/239)=pi/4; certify a 15-place interval.
pi = F("3.141592653589793")
pi1 = pi + F(1, 10**15)
check(pi < 16 * arctan(F(1, 5), 16) - 4 * arctan(F(1, 239), 5))
check(pi1 > 16 * arctan(F(1, 5), 17) - 4 * arctan(F(1, 239), 4))
r3, u3 = enclose(F(3))
p6 = enclose(8 * u3)[1]
U = F(1, 10**15)


@cache
def segment(q, w):
    """Disk radius squared q, support w; use the half-angle."""
    check(q >= w * w)
    if q == w * w:
        return F(0), F(0)
    x, y = enclose(q - w * w)
    a, b = enclose(q)
    t0 = x / (b + w)
    t1 = y / (a + w)
    check(t0 < t1 < F(".5"))
    lo = down(2 * q * arctan(t0, 28) - w * y)
    hi = down(2 * q * arctan(t1, 29) - w * x) + U
    check(lo > 0 and hi > lo)
    return lo, hi


def coef(area):
    return down(4 * enclose(area)[0] / p6)


def preliminary():
    cut = F("4.907")
    gamma = 36 * pi / cut**3
    check(gamma > F(".957") and gamma < 1)
    p = F(".0144")
    v = p + F(".45") * p * p
    check((1 - 2 * v) ** 2 < gamma * (1 - v))
    check(F("3.29") ** 2 * p6**2 < 48 * pi)
    check(cosine(pi1 / 5, 12) > 1 / F("1.31"))
    check(3 * pi / cut**3 > F(".03") / F("1.54"))
    check(F("1.38") * F("3.29") - 3 > F("1.54"))
    check((F("1.38") * F("3.29") - 2) * tau - F("1.00752") > F("1.04") + F(".54"))
    check((F("3.29") - 2) * F("1.41") - F("1.00752") + F(".4") > F("1.04"))
    check((F(".82") + F(1, 6)) < F("1.04") * gamma * (1 - p / 2))
    check(F(".01451") * (1 - p / 2) > p)
    t = pi / 5
    t1 = pi1 / 5
    m = sine(t, 12) / cosine(t, 13)
    n = sine(t1, 13) / cosine(t1, 12)
    x, y = (1 + m * m) / (1 + m * m / 3), (1 + n * n) / (1 + n * n / 3)
    dim = 1 - 5 * n / (pi * (1 + m * m / 3))
    dim1 = 1 - 5 * m / (pi1 * (1 + n * n / 3))
    check(y < F("1.30") and x > 1)
    check(dim > F(".01668") and ((x - 1) ** 2 - dim1) / 5 > F(".0144"))
    check(1 - 9 * u3 / (5 * pi) > F(".0076079"))
    # Secant comparison, using the two endpoints in w/p.
    for a in (F(1), F("1.03")):
        check(F("8.5") - 8 * a - p * (8 - F("2.5") * a + 2 * a * a) > 0)
    print("Verified disk loss and cap constants")


def lower_u(t):
    if t < F(".411"):
        return F(0)
    h = F(".208")
    tan = sine(t / 2, 10) / cosine(t / 2, 11)
    return down((2 * (tan - h) / (1 + h * h) - t + 2 * arctan(h, 14)) / F("1.05"))


L = F(".10")
om = F(".095")
slope = F(".286")
extra = F(".29195")
gap = {2: F("1.26"), 3: F(".76"), 4: F(".33")}


def sphere():
    # Compare angles by cos and tan on their monotone branches.
    check(2 * arctan(F(".208"), 15) < F(".411") and lower_u(F("1.56")) > F(".31"))

    def rate(t):
        v = lower_u(t)
        check(v >= 0)
        low = min(F("1.02") * v, F(".72") * v + F(".015"), F(".1158"))
        high = min(F(".55") * v, F(".32") * v + F(".0046"), F(".0206"))
        return (low + high) / (2 * L), high / L

    def angle(fee, c):
        t = pi / 3 + fee
        check(0 < t < pi)
        return cosine(t, 11) * (1 + c) < c

    for r, w in [(F("1.236"), 1), (F("1.257"), F("1.08"))]:
        for t, m in [(F(".05"), F(".051")), (F(".14"), F(".1158"))]:
            check(segment(r * r, w)[0] - segment(r * r, w + t)[1] > F("1.16") * m)
    Z = F("1.05") ** 2
    for t, m in [(F(".02"), F(".011")), (F(".05"), F(".0206"))]:
        check(segment(Z, F(1))[0] - segment(Z, 1 + t)[1] > m)
    check(sine(F(".5"), 11) < cosine(F(".5"), 10) * sine(F(".59"), 10))
    both, high = rate(F(1))
    check(both + 2 * high > F(".79"))
    mid = F(".8")
    a, b, d = F(".03065"), F(".0336"), F(".0995")
    check(2 * a + b < om and 2 * d - rate(mid)[1] < om)
    s = [(mid, F("1.56")), (F(0), mid)]
    front = F(0)
    count = 0
    while s:
        l, r = s.pop()
        check(l == front and r - l > F(1, 10**10))
        x, y = rate(l)
        c = cosine(r, 12)
        check(c > 0 and 0 < x + d < pi / 2)
        test = sine(x + d, 10) * (1 + 2 * c) > (1 - c * c) * cosine(x + d, 11)
        if angle(x + a, c) and test and (l >= mid or angle(y + b, c)):
            front = r
            count += 1
        else:
            m, n = (2 * l + r) / 3, (l + 2 * r) / 3
            s.extend([(n, r), (m, n), (l, m)])
    check(front == F("1.56"))
    print("Verified spherical comparison using cosine and thirds:", count)


def sign(a, b, c, d, e, l, r):
    """P=e+dt-ct^2+bt^4-at^6. Bound curvature below by -2c-30ar^4."""
    check(r > l > 0 and a >= 0 and c > 0 and b > 0 and d > 0)
    stack = [(l, r)]
    size = 0
    while stack:
        p, q = stack.pop()
        h = (q - p) / 2
        m = (p + q) / 2
        check(h > F(1, 10**10))
        value = e + d * m - c * m**2 + b * m**4 - a * m**6
        slope = d - 2 * c * m + 4 * b * m**3 - 6 * a * m**5
        lower = value - abs(slope) * h - (c + 15 * a * q**4) * h**2
        if lower > 0:
            size += 1
        else:
            check(value > 0, (a, b, c, d, e, p, q, value))
            stack.extend([(p, m), (m, q)])
    return size


parts = 0
count = 0
tau = F("1.022")
d0, d1 = F(".04920"), F(".00825")


def test(k, C, due, t=tau, eta=F(0), delta=d0):
    global parts, count
    check(C > 0)
    for B, theta in [(F("1.00752"), 0), (F("1.007069"), 1)]:
        for j in (0, 3, 4, 5, 6, 7):
            m = (
                F(".01668") + (5 - j) * F(".0144")
                if j <= 5
                else F(".0076079")
                if j == 6
                else F(0)
            )
            z = F(14, 3) if j == 6 else F(5)
            e = delta * (k - 6) + d1 * (j - 6) - due - eta
            c, d = B + 2 * t - eta, C * t
            if not j:
                parts += sign(0, 1, c, d, e, F(".288"), F(".5"))
                parts += sign(0, 1, c, d, e, F("1.16"), F(2))
                check(32 > 4 * c)
                count += 2
            parts += sign(
                m * F(".01451") * z * theta,
                1 + m * (1 + F(".007255") * theta),
                c,
                d,
                e,
                F(".5"),
                F("1.16"),
            )
            count += 1


def base():
    global parts, count
    for k in range(10):
        if k < 4:
            A = F(9, 4)
            area = pi * A - k * segment(A, F(1))[1]
        elif k <= 8:
            area = down(k * sine(pi / k, 12) / cosine(pi / k, 13))
        else:
            area = pi
        C = F(2) if k == 6 else coef(area)
        if k != 6:
            parts += sign(0, 1, 3, C, F(".04785") * (k - 6), F(".288"), F(2))
            count += 1
        test(k, C, F(0))
        test(k, C, F(0), F("1.41"), F(".4"), F(".061"))
    test(14, coef(pi), F(".29195"))
    A = F("1.31") ** 2
    for k in range(5):
        c = coef(pi * A - k * segment(A, F(1))[1])
        parts += sign(0, 1, 3, c, F(".04785") * (k - 6), F(".288"), F(2))
        count += 1
        test(k, c, [F(".14"), F(".14"), F(".12"), F(".08"), F(".04")][k])
    print("Base tests and curvature subdivisions", count, parts)


def angles():
    # Evaluate the truncated tangent directly. Locate the break point by
    # cosine and use the upper bound in the negatively signed term.
    R = F("1.31")
    lo, hi = F(".70229951434270"), F(".70229951434271")
    check(cosine(lo, 12) > 1 / R > cosine(hi, 13))
    z = enclose(R * R - 1)[0]

    def f(v):
        if v >= hi:
            return z + R * R * (v - hi)
        v = min(v, lo)
        return sine(v, 10) / cosine(v, 11)

    global count, parts
    cells = 0
    for k in range(2, 14):
        start = F("1.484") + gap.get(k, 0)
        front = start
        stack = [(start, 2 * pi1)]
        while stack:
            a, b = stack.pop()
            check(a == front and b - a > F(1, 10**10))
            # Two separate monotone lower bounds, no minimizer needed.
            area = max(k * f(pi / k), f(a / 2) + (k - 1) * f(max(F(0), pi - b / 2) / (k - 1)))
            old = (count, parts)
            try:
                test(k, coef(area), (b - start) / 19)
            except ArithmeticError:
                count, parts = old
                m = (a + b) / 2
                stack.extend([(m, b), (a, m)])
                continue
            front = b
            cells += 1
        check(front == 2 * pi1)
    print("Gap intervals with separate angle bounds", cells)


def price(r, k, z=0):
    if k in [2, 3, 4]:
        return {2: F(".1"), 3: F(".08"), 4: F(".0399")}[k]
    if k == 5:
        return F(".03207") * r - F(".001055")
    if k == 6:
        return -F(".030254") * r - F(".0073") * z
    return F(".0122") * (k - 6)


def planar():
    r = F("1.085")
    # Direct enclosure of arccos by separation.
    p = F(".398")
    q = F(".560")
    check(cosine(p, 12) > 1 / r and cosine(q, 13) < F(".92") / r)
    check(cosine(F(".309"), 10) > 1 / F("1.05"))
    check(F(".035") * F("1.05") * (F(".618") - q + p) > (q - p) * L)
    for k, rs in (
        (2, [1310]),
        (3, [1310]),
        (4, [1310]),
        (5, [1236, 1257, 1277, 1297, 1310, 1310]),
        (6, [1155, 1141, 1126, 1111, 1096, 1080, 1062]),
    ):
        w = F("1.08") if k == 5 else F(".92")
        y = F(".1158") if k < 6 else F(".0206")
        m = F("1.16") if k < 6 else F(1)
        for r, R in enumerate(rs):
            a = F(R, 1000) ** 2
            area = pi * a - (k - r) * segment(a, F(1))[1] - r * segment(a, w)[1]
            test(k, coef(area), price(r, k))
            test(k, coef(area + k * y * m), price(r, k) + k * y * slope)
    # Recompute directly with the outer annulus at maximal h.
    Z = F("1.085") ** 2
    A = Z + 2 * L
    check(pi * L / 3 > segment(A, F(1))[1] - segment(Z, F(1))[0])
    for k in range(6, 14):
        for r in range(7) if k == 6 else [0]:
            for z in range(7 - r) if k == 6 else [0]:
                if k == 6 and r + z == 0:
                    continue
                h = min(k, 2 * (r + z)) if k == 6 else k
                a0 = (
                    pi * A
                    - (k - h) * segment(A, F(1))[1]
                    - (h - r) * segment(Z, F(1))[1]
                    - r * segment(Z, F(".92"))[1]
                    - L * pi1 * (h - k + 6) / 3
                )
                u = k * F(".0206") + pi1 * L * (F(h, 3) if k == 6 else 2)
                test(k, coef(a0), price(r, k, z))
                test(k, coef(a0 + u), price(r, k, z) + u * slope)
    print("Total one-dimensional tests and subintervals", count, parts)


def final():
    # Collect each coefficient by evaluating unit increments.
    base = 12 * (d0 + d1)

    def bound(d, M=0, k=5):
        low = int(k < 5)
        H = max(k - 6, 0)
        fives = 12 + 2 * d + H - (6 - k) * low
        triangles = k * low + 5 * fives + 2 * (M + k * low) + k * int(k > 6)
        holes = d * (4 * (F("1.484") - pi / 3) + 19 * (extra - 2 * d0 * d))
        if d == 1:
            holes = max(F("2.36") + 2 * pi / 3, holes - F(".79"))
        holes += gap.get(k, 0) + int(d == 2) * gap[3]
        b = (
            price(0, 5) * fives
            + M * (price(1, 5) - price(0, 5) + price(1, 6))
            + price(0, 6, d + k * low)
            + (price(0, k) if k != 5 else 0)
        )
        return 2 * d * d0 + b + L * slope * ((12 + 2 * d) * pi / 3 - om * triangles / 3 - holes)

    for d in range(3):
        check(bound(d, 1) > bound(d) > extra)
        for k in range(2, 14):
            check(bound(d, k=k) >= bound(d))
    check(2 * gap[4] < gap[3])
    check(extra - 4 * d0 < F(".12") and base == F(".6894"))
    check(base + extra == F(".98135") and 6 * d0 > extra)
    check(F("1.00752") - F(".03135") * F(".0144") <= F("1.007069"))
    print("Surplus", down(min(bound(d) for d in range(3))), "checks both endpoints of p")


def range_check():
    # (A17) by ternary subdivision, working with 1/p. Use a rounded
    # upper bound for v_star and verify it by the defining inequality.
    Z = F("5.0393")
    z = F(26, 125)
    a = down(pi / 3 + 2 * z / (1 + z * z) - 2 * arctan(z, 15))
    check(a > 0)
    for n, l, r, m, M, t, c in [
        (5661, "4.8930", "4.8951", 84, 88, ".00031", ".315"),
        (5670, "4.8904", "4.8978", 80, 92, ".004", ".49"),
        (5690, "4.8878", "4.9006", 77, 96, ".012", ".88"),
        (5701, "4.8868", "4.9017", 76, 98, ".014", "1.10"),
    ]:
        x = F("4.886")
        y = F("4.907")
        pos, leaves = x, 0
        stack = [(x, y)]
        while stack:
            b, e = stack.pop()
            check(b == pos and e - b > F(1, 10**12))
            g = 36 * pi / e**3
            v = down((4 - g - enclose(g * (8 + g))[0]) / 8) + U
            check(0 < v < F(".02") and (1 - 2 * v) ** 2 < g * (1 - v))
            L = Z + n * (Z - e)
            H = Z + n * (Z - b)
            demand = pi1 * H * H / (9 * n * r3) + 720 / (L * n)
            u = (
                down(
                    ((1 + z * z) * 3 * demand + 2 * e * e) ** 2
                    / (18 * r3 * b * ((1 + z * z) * a) ** 2)
                )
                + U
            )
            score = u * (u * v - F("1.00752"))
            cost = u * (u * v - F("1.007069"))
            if score >= F(".95"):
                small = min(
                    (score - F(".95")) / (u * F(".54")), (u * v - 1 - F(".5742") / u) / F("1.54")
                )
                if (
                    b <= F(l)
                    or e >= F(r)
                    or v * u >= F("1.03")
                    or not 0 <= small < F(t)
                    or (1 - small) ** 2 / v <= m - 1
                    or cost >= F(".831") + F(".4") * (M + 1 - u)
                    or cost >= F(".6894") + F(c)
                ):
                    h = (e - b) / 3
                    stack.extend([(e - h, e), (b + h, e - h), (b, b + h)])
                    continue
            leaves += 1
            pos = e
        check(pos == y)
        print("Rechecked face counts", n, m, M, "thirds", leaves)


if __name__ == "__main__":
    preliminary()
    sphere()
    base()
    angles()
    planar()
    final()
    range_check()
