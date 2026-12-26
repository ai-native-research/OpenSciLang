"""Rational certificates for kelvin-angle-limit. Python 3.9+, standard library.

Use -I -B -S and the script path from the project root. No network, files, randomness or float arithmetic.
This checks explicit comparisons. It does not verify the geometric arguments.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, isqrt


def require(test):
    if not test:
        raise ArithmeticError("failed rational inequality")


def pi_bounds():
    # Machin's identity. Even number of terms ends with a negative summand.
    def atan_pair(k):
        a = sum(Q((-1) ** i, (2 * i + 1) * k ** (2 * i + 1)) for i in range(24))
        return a, a + Q(1, 49 * k**49)

    a, b = atan_pair(5)
    c, d = atan_pair(239)
    low = Q("3.141592653589793238462643383279")
    high = low + Q(1, 10**30)
    require(low < 16 * a - 4 * d < 16 * b - 4 * c < high)
    return low, high


SCALE = 10**26
STEP = Q(1, SCALE)


def root(x, k=2):
    """Floor of the nonnegative kth root on a rational grid."""
    require(x >= 0 and k >= 2)
    t = x * SCALE**k // 1
    if k == 2:
        lo = isqrt(t)
    else:
        lo, hi = 0, 1 << ((t.bit_length() + k - 1) // k)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if mid**k <= t:
                lo = mid
            else:
                hi = mid
    y = Q(lo, SCALE)
    require(y**k <= x < (y + STEP) ** k)
    return y


def up(x, k=2):
    return root(x, k) + STEP


def floor_text(x, places=6):
    require(x >= 0)
    t = x * 10**places // 1
    return f"{t // 10**places}.{t % 10**places:0{places}d}"


pl, ph = pi_bounds()
rl, rh = root(3), up(3)
sl, sh = root(36 * pl, 3), up(36 * ph, 3)
dl, dh = pl / (9 * rh), ph / (9 * rl)
bl, bh = pl / 3, ph / 3
Bl, Bh = 2 * sl**2 / 3, 2 * sh**2 / 3
kl, kh = bl * sl * root(2 * rl), bh * sh * up(2 * rh)  # K_6
Kl, Kh = bl * sl * root(10 * pl / 9), bh * sh * up(10 * ph / 9)  # K
L, q = Q("2.6"), Q("2.92")


def limits():
    require(Q("4.835975") < sl < sh < Q("4.835976"))
    require(Q(".20153") < dl < dh < Q(".20154"))
    require(Q("9.4255") < kl < kh < Q("9.4256"))
    require(Q("9.4616") < Kl < Kh < Q("9.4617"))
    # Two evaluations of the limiting coefficient (once via K, once via pi).
    low = Q("7.69077111570531800")
    high = low + Q(1, 10**17)
    require(low**5 < 5**5 * (Kl / (16 * dh)) ** 2 < 5**5 * (Kh / (16 * dl)) ** 2 < high**5)
    require(low**5 < 5**5 * 30 * pl * sl**2 / 256 < 5**5 * 30 * ph * sh**2 / 256 < high**5)
    require(
        Q("6.28695547764694")
        < 5 * Bl / (8 * dh * high)
        < 5 * Bh / (8 * dl * low)
        < Q("6.28695547764696")
    )
    print("C in (7.69077111570531800, 7.69077111570531801)")
    print("B0/(8*d*a) in (6.28695547764694, 6.28695547764696)")


def cos_poly(x, n):
    # Alternating upper (even n) or lower (odd n) bound for our inputs.
    require(0 <= x <= 2 and n >= 1)
    return sum((-1) ** j * x ** (2 * j) / factorial(2 * j) for j in range(n + 1))


def tan_test(x, bound):
    # sin(x) lower bound, cos(x) upper bound, x in the first quadrant.
    require(0 < x < pl / 2)
    approx = sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(6))
    require(approx > Q(bound) * cos_poly(x, 6))


def edges():
    # (E2) stationary point. Finite inverse example, regular tetrahedron.
    require(cos_poly(Q("1.967"), 6) < Q("-.385"))
    require(root(1 - Q(".385") ** 2) + bl > Q("1.967"))
    require(cos_poly(Q("1.91"), 5) > -Q(1, 3))
    require(Q("1.91") - bh > 3 * up(2) * dh)
    # (E3) tangent at 2*pi/j on [0,pi], and integer gaps.
    require(rh + 2 * ph / 3 < 4 and 1 + ph / 2 < 4)
    # For j=5 bound tan(pi/5) and sec^2(pi/5) by 1 and 2.
    require(1 + 3 * ph / 5 < 4)
    tan_test(pl / 5, ".726")
    require(4 > 2 * rh + Q(1, 2) and 5 * Q(".726") > rh + 1)
    require(6 * up(51) < 43)
    cost = 2 * ph**2 + 43 * bh / rl
    require(cost * 18 * rh < 1500)
    require(1 / (9 * rh) - 18 * rh * ph / 200**3 > Q(".064"))
    require(cost / Q(".064") < 720)
    require(4 * up(510 * rh) < 120)
    require((2 * ph**2 + 120 * bh / rl) * 18 * rh < 3000)
    # (E5) Lambda <= 3H + 6*3^(1/4)/sqrt(H) + 6/(sqrt(3)*H^2).
    require(bh * (6 * up(3, 4) + 6 / (rl * 1000)) < 9)
    require(10 * pl > 9 * up(ph))
    print("E2-E5 and tetrahedron negative control: OK")


def sharp_supply():
    # E3b. Two tangents, the support integral, then a finite iteration.
    c = Q(".1475")
    k, K = bl / rh, bh / rl
    a, A = 2 * k - 1, 2 * K - 1
    require(0 < a and c < 1 and (a + c) * (2 * bl - rh / 2) > 2 * bh * A)
    require(-Q(".30") < k / (1 - c) - 1 < K / (1 - c) - 1 < 0)
    require(cos_poly(Q("1.88"), 6) < -Q(".30"))
    require(1 - Q(".30") ** 2 > Q(".95") ** 2)
    require((1 - c) * (Q("1.88") - Q(".95")) + c * ph / 2 < bl)
    require(2 * c == Q(".295"))
    require((Q(".205") - dl) * Q("13.35") ** 3 < Q("8.3"))
    require(1 / (18 * rh) > Q(".032"))
    for s0, ys, cap in [
        ("13.35", [".032", ".0558", ".060"], "8.3"),
        ("200", [".032", ".06414"], "7.23"),
    ]:

        def cost(y, s0=s0):
            return ph / (2 * y) + 1 / (y * Q(s0)) ** 3

        for prev, y in zip(ys, ys[1:]):
            require(1 / (9 * rh) - cost(Q(prev)) / (pl * Q(s0) ** 3) > Q(y))
        require(2 * c * cost(Q(ys[-1])) < Q(cap))
    print("E3b: D-k*C <= 0.295*(M-pi*H), global 8.3/S, 7.23/S for S>=200")


def supply():
    # E7. Reach any A>=200 by a pyramid with H>A^2/16.
    m = 2500
    require(up(9 * rh) / 4 + Q(96, 200**3) < 1)
    gap = (18 * dh * up(1 + 1 / (rl * m**3)) - pl) * up(3, 4) + (18 * dh + 6 * bh / rl) / root(
        m
    ) ** 3
    require((3 * up(3, 4) + 6 / root(m) ** 3) < Q("3.949"))
    require(Q("3.949") * gap < Q("2.53"))
    require(dl - Q("2.53") / 200**3 > Q(".201") and dh + Q("7.23") / 200**3 < Q(".202"))
    # Relative diameter, edge defect, and the derivatives along stretching.
    require(Q(".201") * 32 > 2 * ph)
    r = Q(32, 200**3)
    defect = 2 * rh / bl * (dh - Q(".201") + (2 * ph**2 + 43 * bh / rl) * r)
    require(defect < Q(".004"))
    require(6 * ph * 32 * r < Q(".003"))
    require(120 * ph * r + 3 * bh * Q(".004") < Q(".015"))
    require(Q(".186") / Q(".503") > Q(".34") and Q(".220") / Q(".497") < Q(".46"))
    require((Q(".186") - Q(".220") * Q(".253") / Q(".497")) / Q(".503") ** 2 > Q(1, 4))
    print("E3a and E7: pyramid, transverse error and convexity constants OK")


def moments():
    p6hi, c6lo = up(8 * rh), 5 / (18 * rh)
    require(p6hi < Q("3.723") and c6lo > Q(".16"))
    require(9 * rl / (5 * ph) > Q(".9923"))
    require(9 * rh / (5 * pl) < 1)
    # 3a <= .46 p/p6 for a<=1/50.
    require(3 * p6hi * up(Q(1, 50)) < 2 * Q(".46") * root(pl))
    require(cos_poly(pl / 4, 6) < Q(4, 5))
    require(cos_poly(Q(".965"), 6) < Q(4, 7))
    require(cos_poly(Q(".644"), 6) < Q(4, 5))
    require(cos_poly(ph / 4, 5) > Q(4, 7))
    require(cos_poly(3 * ph / 20, 5) > Q(4, 5))
    require(cos_poly(ph / 6, 5) > Q(4, 5))
    require(Q(".965") < pl / 3 and Q(".644") < pl / 4)
    for angle, bound in [
        (pl / 5, ".726"),
        (pl / 7, ".4812"),
        (pl / 8, ".414"),
        (3 * pl / 20, ".509"),
    ]:
        tan_test(angle, bound)
    small = 3 * (root(Q(33, 16)) + Q(49, 16) * (pl / 3 - Q(".965")))
    wide = Q(3, 4) + Q(25, 16) * (pl / 4 - Q(".644")) + 5 * Q(".509")
    require(small > Q("5.06") and wide > Q("3.515"))
    # Lower area, C, D0, lower margin for t>=.85.
    rows = [
        (small, "2.4", ".225", ".1400"),
        (4, "2.14", ".075", ".0549"),
        (5 * Q(".726"), "2.047", ".0375", ".0017"),
        (None, "2", "-.008", ".00011"),
        (wide, "2.01", "0", ".0022"),
        (7 * Q(".4812"), "1.972", "-.0375", ".0011"),
        (8 * Q(".414"), "1.95", "-.075", ".0159"),
        (pl, "1.904", "-.1125", ".0055"),
    ]
    t0, t1, m = Q(".14"), Q(".85"), Q(".9923")
    require(t0**2 < Q(1, 50))
    require(12 * m * t1 * t1 - 6 > Q("2.5"))
    for area, c, offset, margin in rows:
        c, offset = Q(c), Q(offset)
        if area is None:
            # 6*tan(pi/6) = 2*sqrt(3), so equality for C=2.
            require(c == 2)
        else:
            require(area > c * c * rh / 2)

        def value(t, c=c, offset=offset):
            return m * t**4 - 3 * t * t + c * t - offset

        def slope(t, c=c):
            return 4 * m * t**3 - 6 * t + c

        require(min(value(t0), value(t1)) > Q(".05"))
        require(slope(t1) < 0)
        require(value(1) - slope(1) ** 2 / 5 > Q(margin))
    require(Q(".008") * p6hi < Q(".03"))
    require((9 / (4 * m) + Q(".00001")) * p6hi / 2 < Q("4.23"))
    require(Q("4.23") / 2 + Q(".03") < Q("2.15"))
    require(Q("2.15") ** 2 * Q(".03") * p6hi < 4 * c6lo)
    print("M1-M5: all 8 quartic rows, cutoffs and corner bounds OK")


def add(a, b):
    row = [Q(0)] * max(len(a), len(b))
    for seq in (a, b):
        for i, x in enumerate(seq):
            row[i] += x
    return row


def times(a, b):
    row = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            row[i + j] += x * y
    return row


def power(a, n):
    row = [Q(1)]
    for _ in range(n):
        row = times(row, a)
    return row


def polynomial_certificate(poly, left, right, margin=Q(0)):
    """Rigorous lower bound by Taylor translation on finitely many intervals."""
    stack = [(Q(left), Q(right), 0)]
    width = Q(0)
    leaves = 0
    lower_bound = None
    while stack:
        a, b, depth = stack.pop()
        translated = [
            sum(poly[j] * comb(j, i) * a ** (j - i) for j in range(i, len(poly)))
            for i in range(len(poly))
        ]
        bound = translated[0] + sum(
            min(Q(0), c) * (b - a) ** i for i, c in enumerate(translated[1:], 1)
        )
        if bound > margin:
            width += b - a
            leaves += 1
            lower_bound = bound if lower_bound is None else min(lower_bound, bound)
        else:
            require(depth < 25)
            mid = (a + b) / 2
            stack.extend([(a, mid, depth + 1), (mid, b, depth + 1)])
    require(width == right - left and lower_bound > margin)
    return leaves, lower_bound


def finite_envelope():
    t = Q(1, 4)
    require(Q(7, 60) - Q(17, 60) * t - t * t / 3 - t**3 / 16 > 0)
    x = Q(3, 2)
    require(x < sl / 3)
    require((sh + x) ** 4 * x / (18 * rl * (sl + 3 * x / 2) ** 2) < Q(25, 16))
    require(ph / 6 + Q(2, 9) - Q(40, 41) < 0)
    require(3 * bl * root(2 * rl) / 2 > q)
    # Coefficientwise lower comparison in the small-x inequality.
    pos = times([2], power([sl, 1], 6))
    bracket = add(
        times([162 * rh], power([sh, Q(3, 2)], 2)), times([0, Q(27, 5)], power([sh, 1], 4))
    )
    neg = times([4 * sh / 3 - L, Q(2, 3) - dl], bracket)
    coeffs = [p - n for p, n in zip(pos, neg)]
    limits = [330, 1657, 1310, 177, -53, -12, -1]
    require(len(coeffs) == len(limits) == 7)
    require(all(c > a for c, a in zip(coeffs, limits)))
    require(53 * x + 12 * x**2 + x**3 < 177)
    # Middle and large ranges.
    require(5 * kl / q > 16 and 2 * (dh - Q(".205")) + q / (10 * 64) < 0)

    def bound(y):
        return Bl + L * y + dl * y * y - kh / root(y) - q * up(y)

    for y in (x, Q(100)):
        require(bound(y) > Q(".205") * (sh + y) ** 2)
    require(bound(100) > dh * (sh + 100) ** 2 + 3000 / (sl + 100))
    require(L - 2 * dh * sh - q / 20 > 0)
    print("F1-F2: small, middle and large ranges OK")


def lower_bounds():
    require(Bl / (2 * up(Q(".41"))) > q)
    rows = [
        (680, "5.237", "5.44", ".009"),
        (950, "5.20", "5.65", ".023"),
        (1880, "5.13", "6", ".014"),
        (2600, "5.10", "6.13", ".020"),
        (5500, "5.0393", "6.38", ".052"),
        (10000, "5.00", "6.52", ".099"),
    ]
    for N, z, c, target in rows:
        e0, e1 = Q(z) - sh, Q(z) - sl
        require(0 < e0 < e1 < Q(".41"))
        lam = 1 - Q(2, N)
        P = up(e1) * (Bh + L * e1 + dh * e1**2)
        A = dh * max((N - 1) * up(e1**5), up(Q(c) ** 5))
        # The two Q terms are coupled. A bounds Q from above, and
        # -u*A*(1-u^2)^2 is decreasing in A on the WHOLE interval.
        poly = [lam * kl, -P - A, q * lam * e0, 2 * A, 0, -A]
        count, bound = polynomial_certificate(poly, 0, 1, Q(target))
        print("F3", N, z, c, "boxes", count, "margin >=", floor_text(bound))

    # Upper bound on the unrelaxed test value for N=5600, u=.537.
    lam = 1 - Q(2, 5600)
    e0, e1 = Q("5.0393") - sh, Q("5.0393") - sl
    u = Q(".537")
    P = root(e0) * (Bl + L * e0 + dl * e0**2)
    gap = lam * kh - u * (P + dl * 5599 * root(e0**5) * (1 - u * u) ** 2) + q * lam * e1 * u * u
    require(gap < -Q(".03"))
    print("F5 negative control, N=5600: gap < -0.03")


def finite_upper():
    require(Q("5.314739699") ** 3 * 32**2 < (12 + 24 * rl) ** 3)
    require((12 + 24 * rh) ** 3 < Q("5.314739700") ** 3 * 32**2)
    require(Q("5.31474") - sl < Q("9.94") / 16)
    rmax = Q(".32")
    # In y=rho^2, verify (1+y/4+y^2/6)^3*g^2 >= (1+g)/2
    # and (1+y/4+y^2/6)^2 <= 1+.55*y.
    W = [1, Q(1, 4), Q(1, 6)]
    first = add(times(power(W, 3), power([1, -Q(1, 2)], 2)), [-1, Q(1, 4)])
    second = add([1, Q(".55")], times([-1], power(W, 2)))
    require(first[:2] == [0, 0] and second[0] == 0)
    polynomial_certificate(first[2:], 0, rmax**2)
    polynomial_certificate(second[1:], 0, rmax**2)
    require(Bl * (1 - Q(".55") * bh * rmax) > 12)
    require(bl * Bl / rmax > 12 and (12 - 3 * ph) * 1024 > 1)
    require(1024 * (Bl / (3 * rmax) - 3) > 100)
    c = Q(5, 4)
    require(c / 4 < rmax)
    # A*t^2 <= (-slope of sqrt at 0)*t for 0<=t<=.25.
    require(sh * c**4 / 24 < Q(3, 2) * root(pl / dh) / up(Bh / (3 * c)))
    require(sh * c**2 / 4 + up(ph * Bh / (3 * c * dl)) < Q("9.94"))
    print("F6: truncation baseline, cap net and 9.94 upper bound OK")


TARGET = Q("5.0393")


def demand_on(start, stop, M, B, c):
    """Cover one S-interval in increasing order. B*p+c*p**2 <= v_star."""
    boxes, depth = 0, 0
    stack = [(start, stop, 0)]
    frontier, minimum = start, None
    while stack:
        lo, hi, k = stack.pop()
        require(lo == frontier and hi > lo)
        gamma = 36 * pl / hi**3
        require(0 < gamma < 1)
        v = (4 - gamma - root(gamma * (8 + gamma))) / 8
        require(0 < v < Q(1, 2))
        p = 2 * v / (B + root(B * B + 4 * c * v))
        G = root(2 * rl * lo / p)
        u = hi**2 / (3 * G)
        require(0 < u < Q(1, 2))
        arc = sum((-1) ** j * u ** (2 * j + 1) / (2 * j + 1) for j in range(9))
        f = G * (bl - 2 * arc)
        if B == Q("1.00752"):
            z = Q(".208")
            arc = sum((-1) ** j * z ** (2 * j + 1) / (2 * j + 1) for j in range(9))
            f = G * (bl - 2 * arc + 2 * z / (1 + z * z)) - 2 * hi**2 / (3 * (1 + z * z))
        r = TARGET - lo
        diff = f - dh * (M * r + TARGET) ** 2 / M
        if diff > Q(".0012") and f > 120 * r:
            boxes += 1
            depth = max(depth, k)
            frontier = hi
            minimum = diff if minimum is None else min(minimum, diff)
        else:
            require(k < 30)
            mid = (lo + hi) / 2
            stack.extend([(mid, hi, k + 1), (lo, mid, k + 1)])
    require(frontier == stop)
    print(
        "m0",
        M,
        "through",
        floor_text(stop, 4),
        "boxes",
        boxes,
        "depth",
        depth,
        "quadratic gap >=",
        floor_text(minimum, 12),
    )


def control(S, M, B, c):
    # Reverse the enclosures for one fixed S. This tests the scalar
    # comparison, not attainability of any of its relaxations.
    g = 36 * ph / S**3
    require(sh < S < TARGET and 0 < g < 1)
    v = (4 - g - up(g * (8 + g))) / 8
    require(v > 0)
    p = 2 * v / (B + up(B * B + 4 * c * v))
    G = up(2 * rh * S / p)
    u = S**2 / (3 * G)
    require(0 < u < Q(1, 2))
    arc = sum((-1) ** j * u ** (2 * j + 1) / (2 * j + 1) for j in range(10))
    f = G * (bh - 2 * arc)
    if B == Q("1.00752"):
        z = Q(".208")
        arc = sum((-1) ** j * z ** (2 * j + 1) / (2 * j + 1) for j in range(10))
        f = G * (bh - 2 * arc + 2 * z / (1 + z * z)) - 2 * S**2 / (3 * (1 + z * z))
    diff = f - dl * (M * (TARGET - S) + TARGET) ** 2 / M
    require(diff < 0)
    print(
        "negative control at",
        floor_text(S, 5),
        "m0",
        M,
        "quadratic gap <= -" + floor_text(-diff, 9),
    )


def demand():
    """T2 and successively stronger calibrations. Supply uses T3."""
    require(Q("5.237") - TARGET > Q(".19"))
    for r in (Q(".19"), Q(50)):
        require(Q(".205") * (TARGET + r) ** 2 / r < 30)
    require(dl * (1 - TARGET**2 / 50**2) > Q(6000, 50**3))
    require(dh * (580 + TARGET) ** 2 / 580 + 3000 / (580 * (580 + TARGET)) < 120)
    require(dl * (580 + TARGET) ** 2 / 580 > 30)
    require(5000 * Q(".0012") > 3000 / (500 + TARGET))
    require(dl * (1 - Q(5000, 5599)) * (500**2 - TARGET**2) > 6)
    cut = Q("4.907")
    for M, split, B, c, far, trial in [
        (5599, TARGET, "1", ".45", None, "4.89445"),
        (5635, Q("4.902"), "1.00588", ".620", ".5742", "4.89433"),
        (5644, cut, "1.007069", ".6894", ".45", "4.89425"),
    ]:
        demand_on(sl, split, M, Q(B), Q(c))
        if split < TARGET:
            demand_on(split, TARGET, M, Q(1), Q(far))
        control(Q(trial), M + 1, Q(B), Q(c))
        print("R_n >= 5.0393 for n <=", M + 1)

    B, c, near = Q("1.00752"), Q(".95"), Q("4.899")
    demand_on(sl, near, 5660, B, c)
    demand_on(near, cut, 5660, Q("1.007069"), Q(".6894"))
    demand_on(cut, TARGET, 5660, Q(1), Q(".5742"))
    control(Q("4.89406"), 5661, B, c)
    print("R_n >= 5.0393 for n <= 5661")


def exact_reduction():
    # T6--T10. Piecewise extension, inverse and two variational roots.
    z = TARGET
    low, high = Q(".201"), Q(".202")
    require(high * 300**2 / (300 - z) < 64)
    require((low * 300**2 - high * 200**2) / 100 > 64)
    for y in (Q("5.237"), Q(300)):
        require(Q(".205") * y * y / (y - z) < 64)
    require(low * 580 > 64)
    N = 5661
    require(N * 6 > high * 400**2)
    require(4 * dh * z < 120)
    require(Q("7.23") / (300 * 5660) < Q(".0012"))
    # The last two covers are outside the critical S-interval.
    demand_on(sl, Q("4.886"), 5701, Q("1.00752"), Q(".95"))
    demand_on(Q("4.907"), z, 5701, Q(1), Q(".5742"))
    # Type T from the independent 88-face computations.
    S, F = Q("4.893150218864"), Q("24.835876086277")
    w = Q("5700.30732")
    y = z + w * (z - S)
    require(y - z > 580 and dl * y**2 - w * F > Q("2.53") / y)
    require(z + 5660 * (z - Q("4.8951")) > 820)
    require(dh * Q(".2775") * (z - Q("4.8930")) ** 2 + Q("7.23") / (5660 * 820) < Q(".0012"))
    r = z - Q("4.9017")
    v = 5660 * r + z
    m = dl * (5660 * r * r - z * z / 5660)
    require(v > 783 and m > Q("21.59"))
    require(Q("7.23") / (783 * Q("21.59")) < Q(".00043"))
    require(Q("2.53") / (783 * Q("21.59")) < Q(".00015"))
    # Difference bounds. For x=S-s, multiply -F(x) from F2 by sqrt(x).
    e = z - sl
    require(Bl > 2 * q * up(e))
    require(kl - (Bh + L * e + dh * e * e) * up(e) + q * (z - sh) > Q("2.6"))
    require(Q(N, N + 1) * Q("2.6") / up(10) > 4 * high)
    require(1 + high / (N * Q(".34")) < Q("1.01"))
    require(2 * Q(N + 1, N + 2) * (1 - z / 400 - high * Q(N + 1, N) / Q(".34")) > Q(".78"))
    require((1 - low / Q(".46")) * Q("9.94") < Q("5.61"))
    require(low**2 / (2 * (Q("1.01") * Q(".46")) ** 3) > Q(".2"))
    # T10: the piecewise extension, signed gaps and Y>500 near the infimum.
    require((1 - Q(300, 450)) ** 2 / 8 >= Q(1, 72))
    require(Q(".34") * 450 > 64 and low * 500 > 64)
    require(high * 500 / (500 - z) < Q(".24") * Q(".9"))
    require(Q(".34") * (1 - z / 450) - high > Q(".13"))
    require(Q(".34") - Q(".24") == Q(".10"))
    require(dh * (500 + z) ** 2 / 500 + 3000 / (500 * (500 + z)) < 105)
    require((120 - 105) * Q(".19") > 120 * Q(".01"))
    print("Exact reduction, exclusion, root errors, differences and stability OK")


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def unit_frame(p):
    """A rational normal and two in-plane basis vectors, common denominator D."""
    T = 10**7
    a, b, c = p
    den = isqrt(T * T * dot(p, p)) + T * abs(c)
    i, j = ((2 * T * T * x + den) // (2 * den) for x in (a, b))
    sign = 1 if c >= 0 else -1
    D = T * T + i * i + j * j
    n = (2 * T * i, 2 * T * j, sign * (T * T - i * i - j * j))
    e = (D - 2 * i * i, -2 * i * j, -2 * T * i * sign)
    f = (-2 * i * j, D - 2 * j * j, -2 * T * j * sign)
    require(dot(n, n) == dot(e, e) == dot(f, f) == D * D)
    require(dot(n, e) == dot(n, f) == dot(e, f) == 0)
    return n, e, f, D


def sites():
    verts = []
    for a, b in product((-(10**6), 10**6), (-1618034, 1618034)):
        verts.extend(((0, a, b), (b, 0, a), (a, b, 0)))
    edges = [
        (i, j)
        for i, j in combinations(range(12), 2)
        if sum((x - y) ** 2 for x, y in zip(verts[i], verts[j])) < 5 * 10**12
    ]
    faces = [
        tri for tri in combinations(range(12), 3) if all(e in edges for e in combinations(tri, 2))
    ]
    require(len(edges) == 30 and len(faces) == 20)
    geom = [(*unit_frame(v), 10040) for v in verts]
    for i, j in edges:
        for k in (3415, 6585):
            p = tuple(k * x + (10000 - k) * y for x, y in zip(verts[i], verts[j]))
            geom.append((*unit_frame(p), 10000))
    for i, j, k in faces:
        p = tuple(x + y + z for x, y, z in zip(verts[i], verts[j], verts[k]))
        geom.append((*unit_frame(p), 9995))
    require(len(geom) == 92)
    return geom


def slack(line, pt):
    return line[2] - line[0] * pt[0] - line[1] * pt[1]


def clip(poly, line):
    """Intersect one rational planar polygon with a closed half-plane."""
    out = []
    a = poly[-1]
    sa = slack(line, a)
    for b in poly:
        sb = slack(line, b)
        if sa * sb < 0:
            out.append(tuple((x * sb - y * sa) / (sb - sa) for x, y in zip(a, b)))
        if sb >= 0:
            out.append(b)
        a, sa = b, sb
    require(len(out) >= 3)
    return out


def geometry(geo):
    A, V = Q(0), Q(0)
    directed = {}
    for i, (n, e, f, d, h) in enumerate(geo):
        lines = {
            j: (10000 * dot(m, e), 10000 * dot(m, f), g * d * b - h * dot(m, n))
            for j, (m, _, _, b, g) in enumerate(geo)
            if i != j
        }
        poly = [(Q(x), Q(y)) for x, y in [(-2, -2), (2, -2), (2, 2), (-2, 2)]]
        for line in lines.values():
            require(line[2] > 0)
            poly = clip(poly, line)
        require(all(abs(u) < 2 and abs(v) < 2 for u, v in poly))

        def lift(z, h=h, d=d, n=n, e=e, f=f):
            return tuple((Q(h, 10000) * x + z[0] * y + z[1] * w) / d for x, y, w in zip(n, e, f))

        area = Q(0)
        for a, b in zip(poly, poly[1:] + poly[:1]):
            det = a[0] * b[1] - b[0] * a[1]
            require(det > 0)
            area += det / 2
            labels = [j for j, line in lines.items() if slack(line, a) == slack(line, b) == 0]
            require(len(labels) == 1 and (i, labels[0]) not in directed)
            directed[i, labels[0]] = frozenset((lift(a), lift(b)))
        require(area > 0)
        A += area
        V += area * h / 30000
    for (i, j), edge in directed.items():
        require(edge == directed[j, i])
    return A, V, geo, directed


def box():
    # Orthogonal axes (3/5,4/5,0), (4/5,-3/5,0), (0,0,1).
    # Side lengths 1, 3/2, 2.  Before scaling: S=13, V=3, D=3*pi.
    axes = [((3, 4, 0), 5000), ((4, -3, 0), 7500), ((0, 0, 1), 10000)]
    planes = [(*unit_frame(tuple(sign * x for x in a)), H) for a, H in axes for sign in (1, -1)]
    A, V, geo, directed = geometry(planes)
    require(A == 13 and V == 3 and len(directed) == 24)
    require(len(set().union(*directed.values())) == 8)
    lengths = []
    for (i, j), edge in directed.items():
        if i < j:
            require(dot(geo[i][0], geo[j][0]) == 0)
            a, b = edge
            lengths.append(sum((x - y) ** 2 for x, y in zip(a, b)))
    require(sorted(lengths) == [1] * 4 + [Q(9, 4)] * 4 + [4] * 4)
    print("Rotated box (unscaled): A=13, V=3, Lambda=18, D=3*pi")


def witness():
    A, V, geo, directed = geometry(sites())
    require(len(directed) == 540)
    require(len(set().union(*directed.values())) == 180)
    require(Q("13.00437362") < A < Q("13.00437364"))
    require(Q("4.33599138") < V < Q("4.33599140"))
    W = Q(0)
    for (i, j), edge in directed.items():
        if i > j:
            continue
        a, b = edge
        ell = up(sum((x - y) ** 2 for x, y in zip(a, b)))
        cosine = Q(dot(geo[i][0], geo[j][0]), geo[i][3] * geo[j][3])
        require(Q(1, 2) < cosine < 1)
        u = root((1 - cosine) / 2)
        # 2 asin(u) is a lower bound on beta. Truncation lowers it further.
        low = 2 * sum(comb(2 * k, k) * u ** (2 * k + 1) / (4**k * (2 * k + 1)) for k in range(6))
        require(0 < low < bh)
        W += ell * (bh - low)
    small, large = root(V, 3), up(V, 3)
    Slo, Shi = Q("4.890619"), Q("4.890620")
    require(Slo < A / large**2 <= A / small**2 < Shi)
    require(W / small < Q("25.7218"))
    print("92 faces, 270 paired edges, 180 vertices: S in (4.890619, 4.890620), -D < 25.7218")

    c, N = Q("8.1876"), 5706
    require(c * (N - 1) > 100)
    require((pl * c - Q("25.7218")) * (N - 1) > 1)
    size = up(9 * rh * c * N)
    require((N * Shi + size + 6 / (c * N)) / (N + 1) < Q("5.039297") < TARGET)
    require(size / (2 * N) < TARGET - Shi)
    require((N * Slo + root(9 * rl * c * N)) / (N + 1) > Q("5.03929"))
    # Same prototype and aspect rule a single cell below the tested range.
    require(((N - 1) * Slo + root(9 * rl * c * (N - 1))) / N > Q("5.039308") > TARGET)
    print("Witness below 5.0393 for n >= 5707. Same rule above 5.039308 for n = 5706.")


def strict_drop():
    # F'(x) > 0 up to TARGET-s, F(TARGET-s) < -6.
    lo, hi = TARGET - sh, TARGET - sl
    require(kl > q * hi)
    require(Bh + L * hi + dh * hi**2 - kl / up(hi) - q * root(lo) < -6)
    require(dl * 580 > 30)
    require(1 + TARGET / 580 + 3000 / (dl * 580**3) < Q("1.01"))
    require(6 > 5 * Q("1.01") * dh * TARGET)
    require(dl * 580**2 / ph > 20000 and 9 / root(20000) < Q(".1"))
    require((3000 + 12 * ph) / 580 + Q(".1") < Q("5.4"))
    require((1 + Q("5.4") / 6) * Q("1.01") / 2 < Q(".96"))
    require((1 - Q(".96")) * 5 == Q(".2"))
    print("T5: strict drop of at least 0.2/(n(n+1)) below 5.0393")


if __name__ == "__main__":
    limits()
    edges()
    sharp_supply()
    supply()
    moments()
    finite_envelope()
    lower_bounds()
    finite_upper()
    demand()
    box()
    witness()
    strict_drop()
    exact_reduction()
