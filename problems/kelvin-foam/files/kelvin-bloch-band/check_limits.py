"""Secondary scalar checks for proof.md and rectangles.md. Standard library.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
No project imports, log parsing or floating-point decisions. The finite inertia
bounds, the geometry and upper limits on the transfer errors are hypotheses.
This script deliberately rounds several inputs outwards relative to run.txt.
"""

from fractions import Fraction as Q
from itertools import product
from math import isqrt

if not __debug__:
    raise SystemExit("run without -O")


def nums(line):
    return tuple(Q(t) for t in line.split())


def root(x):
    """Decimal rational upper bound for a nonnegative square root."""
    p = 10**15
    n = isqrt(x.numerator * p * p // x.denominator)
    assert n * n <= x * p * p < (n + 1) ** 2
    return Q(n + 1, p)


def pi_bounds():
    # Machin identity and alternating arctan sums.
    def bounds(n):
        z = Q(1, n)
        lo = sum((-1) ** i * z ** (2 * i + 1) / (2 * i + 1) for i in range(8))
        return lo, lo + z**17 / 17

    a, b = bounds(5)
    c, d = bounds(239)
    assert Q("3.14") < 16 * a - 4 * d < 16 * b - 4 * c < Q("3.142")
    assert (16 * b - 4 * c) ** 2 < Q("9.87")


RMAX = Q("3.142")
Z, Z1 = nums("7.05111 7.05113")
X, Y, W = nums(".438015 .305231 .552594")
x, y, w = nums(".438011 .305227 .552589")
E, J = nums(".001209 .000002062")
RAD = nums(".27 .30 .36 .47 .65 .93 1.31")
BANDS = nums(".034 .050 .083 .159 .331 .671 1.14")
L = nums(".80 .41 .25 .17 .124 .0929")
U = nums(".690 .377 .238 .164 .120 .0917")
LO, HI, GAP = nums(".301 .593 .602")
GH = Q(".39")


def transfer():
    # proof.md Sec. 6. Conservative upwards-rounded G, B^2 and k.
    def lower(lam, k, f, d):
        assert 0 <= f < 1 and lam > 0 and k > 0 and d >= 0
        # Reciprocal of harmonic combination in Sec. 6.1.
        return (1 / (1 / lam + k / (1 - f)) - d - E) / (1 + J)

    g, b = nums("10.879 .008411")
    rows = [
        "1.25 .000644 .70 .36 .39 1.18",
        "1.16 .000548 .70 .36 .39 1.10",
        ".71 .001788 .60 .30 .39 .69",
        "1.25 .001788 .70 .36 .39 1.19",
        ".78 .001788 0 0 0 .776",
        ".735 .000760 .60 .22 .24 .70",
        "3.12 .000266 .5 1 0 3.105",
        "3.12 .000266 .5 1 1.30 3.05",
    ]
    for row in rows:
        lam, k, f, ph, pc, goal = nums(row)
        d = b / (1 / ph - g * k / f - (1 / pc if pc else 0)) if ph else Q(0)
        assert lower(lam, k, f, d) > goal, row
        if goal in nums("1.18 1.10"):
            assert lower(lam, k, f, b / (1 / ph - g * k / f)) > Q("1.15")
    g, b, k = nums("1.062 .001063 .000266")
    margins = []

    def pay(lam, price, goal):
        value = lower(lam, k, 17 * k * g * price, price * b * 17 / 16)
        assert value > goal, (lam, price, goal)
        margins.append(value - goal)

    nxt = [t * t for t in RAD[1:]] + [Q(3)]
    for lam, goal, t in zip(
        nums(".043 .059 .092 .168 .340 .680 1.15"), BANDS, nxt, strict=True
    ):
        pay(lam, 6, goal)
        assert goal > Q(3, 8) * t
    for i in (1, 2, 3):
        pay(i * Q(".87"), 12, i * Q(".85"))
        pay(i * Q(".41"), 12, i * Q(".39"))
    for row in (
        "1.75 12 1.734",
        "2.35 12 2.33",
        ".115 12 .100",
        ".084 12 .069",
        ".070 4.7 .063",
        ".049 4.7 .042",
    ):
        pay(*nums(row))
    for i, (lam, goal) in enumerate(
        zip(nums(".816 .426 .266 .186 .131 .09945"), L, strict=True)
    ):
        pay(lam, 12 if i < 4 else Q("4.7"), goal)
    print(
        "Transfer rows including exterior, min exterior slack",
        len(margins),
        float(min(margins)),
    )


def geometry():
    # Check the moments behind (6) and (7), including directions in 8.6.4.
    assert (30 * X + 36 * Y + 6 * W) / 3 < Q("3.025") ** 2
    j = (30 * X + 36 * Y + 6 * W) / 3
    assert j - 64 / Z1 < Q(".269") ** 2
    deficit = 24 * (root(Q(5, 4)) * X + root(Q(3, 2)) * Y) + 6 * W - 24
    q = Q("2.02") * deficit / (3 * Z * Q("1.118"))
    assert 0 < q < Q(".003474") and deficit < Q(".040663")
    radius = root(8 * (X + Y) * q / Z)
    lower = (8 * (Q(".68") * x + y / 2) + 2 * w) / Z1 - Q("1.3") * radius
    upper = (8 * (Q(".68") * X + Y / 2) + 2 * W) / Z + Q(".96") * radius + Q(7, 3) * q
    assert Q(".59746") < lower < upper < Q(".72789")
    assert 3 * (1 - lower) / 4 < Q(".3054") and upper / 2 < Q(".364")
    s = Q(".2036")
    assert (1 - lower) / 2 < s < Q(1, 3) and 2 * s / 3 - s * s < Q(".31") ** 2
    assert 8 * Q(".166201") ** 2 * x > Q(".096")
    assert GH * 12 * X - Q(".1099") / X < Q("1.80")
    # Diagonal and mixed site moments. Use separately rounded half-disk terms.
    c = Q(".89")
    r = nums(".491 .506 .65")
    a = nums(".681 .693 .5")
    tr = ax = Q(0)
    for count, t, lo, hi, r0, h in zip(
        (4, 8, 2), nums("1/5 1/6 1"), (x, y, w), (X, Y, W), r, a, strict=True
    ):
        second = Q(".51") * r0**2
        first = Q("1.016") * (1 + J) * 2 * r0**3 / (3 * lo) + Q("2e-7")
        tr += count * hi * (h * h + second)
        ax += (
            count
            * hi
            * (t * h * h + 2 * h * root(t - t * t) * first + (1 - t) * second)
        )
    shared = W * Q(".51") * r[2] ** 2
    assert tr < Q("3.034") and (tr - w / 2) / 2 < Q("1.38") and shared < Q(".12")
    assert max(ax, tr / 2, 4 * X * c * c) < Q("1.62")
    assert Q("1.38") + Q(".12") < Q("1.23") ** 2
    print(
        "Independent moment and site checks",
        *[float(x0) for x0 in (lower, upper, ax, tr, shared)],
    )


def acoustics():
    # Schur complement elimination, in place of determinant evaluation.
    def schur(a, b, c, u, v=Q(0)):
        assert a > 0 and b > 0
        r = c - u * u / a - v * v / b
        assert r > 0
        return a * b * r

    H = 24 * Q(".166203") ** 2 * X
    assert Q("1.197") / (4 * Z) < Q(".0426") and (Q("1.197") / 12 + H / 9) / Z < Q(
        ".019"
    )
    for old, target, mass in [nums(".53 .515 1.10"), nums(".66 .625 .70")]:
        assert 1 / old + Q("1.197") / (3 * Z * mass) < 1 / target
    assert RAD[0] * RMAX / 2 < Q(".425") and Q(".16") * Q("3.14") ** 2 / 4 > Q(3, 8)
    R = Q(2, 3)
    for k, l, goal in [nums(".425 .34 .5608"), nums(".494 .40 .3416")]:
        a = Q(".269") + k * k * Q("3.025") * Q(".55") / 2
        b = k * Q("3.025") * Q(".65")
        assert Z1 * (a * a + b * b) < (8 * l * (1 - (Q(".89") * k) ** 2 / 2)) ** 2
        flux = GH * (k * (Q("1.8") + Q(".95") * k * l)) ** 2

        def form(g, k=k, l=l, flux=flux, R=R):
            loss = (Q(".5") + R * Q(".364") / 3 + Q(".019") / g) * (k * l) ** 2
            return (
                Q(".5") - R * Q(".364") - Q(".0426") / g,
                Q("1.18") - flux - k * k * (1 / Q(".515") - 1) - g - loss,
                Q("1.10") - flux - R * k * k - loss,
            )

        if k == Q(".425"):
            a, b, c = form(Q(".68"))
            r = Q(".16")
            a -= r
            b -= k * k * r
            c -= k * k * r
            det = schur(a, b, c, R * k / 2) / b
            assert det > Q(".00329") > det - a * (Q(".265") - flux) > 0
        a, b, c = form(Q(".04"))
        assert min(a, 0) * (k * l) ** 2 + min(b, c) - R * k * k * l > goal * (1 + l * l)
        assert goal > k * k

    R = Q(27, 73)
    T = Q("1.101") / Z
    for row in [
        ".350 .34 .490 .301 .01125 .00973 .000898",
        ".425 .34 .368 .275 .01965 .00305 .000437",
        ".472 .40 .268 .235 .03326 .00767 .000728",
    ]:
        k, l, g, t, la, lb, ld = nums(row)
        gd = g + Q(".41")
        assert Q("1.19") - gd > Q(".776") - g > 0 and Q(".69") > Q(".776") - g
        assert k <= Q(".425") if l == Q(".34") else k <= Q(".494")
        M = max(Q(".3054") * R + T / (4 * gd), Q(".364") * R + T / (6 * g))
        a = Q(".5") - M - t
        debt = (Q(".5") + M / 3 + H / (9 * Z * gd)) * (l * k) ** 2
        debt += GH * (k * (Q("1.8") + Q(".425") * k * k * l)) ** 2
        b = Q(".776") - g - debt - k * k * (Q(".60") + t)
        c = Q(".70") - debt - k * k * (R + t)
        assert a > la and b > lb and schur(a, b, c, R * k / 2) / b > ld
    k, g = nums(".494 .56")
    a = Q(".5") - Q(".3054") * R - T / (4 * g) - LO
    b = Q(".63") - k * k * (GH * Q("3.24") + 1 / Q(".515") - 1 + LO)
    c = Q("1.10") - k * k * (GH * Q("3.24") + R + LO)
    assert (
        a > Q(".01633")
        and b > Q(".01836")
        and schur(a, b, c, R * k / 2) / b > Q(".00191")
    )
    h = Q("1.23") * k
    l = Q(".445") * k * h
    a = Q(".5") - Q(".364") * R - T / (6 * Q(".455")) - LO
    b = Q(".321") - k * k * (1 / Q(".625") - 1 + LO) - Q(".24") * h * h
    c = Q(".70") - k * k * (R + LO) - Q(".24") * l * l
    v = Q(".24") * h * l
    det = schur(a, b, c, Q(".31") * R * k, v)
    assert a > Q(".00717") and b > Q(".01251") and det > Q("4.8e-6")
    assert c < (R * k / 2) ** 2 / a + v * v / b
    print("Acoustic inequalities, mixed-shear determinant", float(det))


def trials():
    # Check (9) first, before using separate decimal upper endpoints.
    b = Q(7, 64) * Z1
    mass = robin = Q(0)
    for n, A, q, R, H, s, c in zip(
        (24, 24, 6),
        (X, Y, W),
        nums(".127 .332 .0065"),
        nums(".491 .506 .65"),
        nums(".131 .080 0"),
        nums("1.25 1.5 1"),
        nums("0 .5 0"),
        strict=True,
    ):
        mass += A * n * ((s - c) * Q(".51") * R * R + (2 * s - c) * H * H)
        robin += q * n * ((s - c) * R * R + (2 * s - c) * H * H)
    mass *= b * b / (12 * Z)
    robin *= b * b / (12 * Z)
    d = Q(1, 128) + Q(49, 128) * ((Z1 / 8) ** 2 * Q("3.025") ** 2 / Z - 1)
    energy = Q(".5") + d + robin + root(2 * mass * Q("1.197") / (3 * Z))
    assert (
        d < Q(".011")
        and mass < Q(".0271")
        and robin < Q(".0228")
        and energy < Q(".5891")
    )
    assert (8 * X + 16 * Y + 8 * W) / Z < Q("1.82")
    assert (8 * Q(".127") + 16 * Q(".332") + 8 * Q(".0065")) / Z < Q(".91")

    # These inputs are intentionally wider than the bounds.py intermediates.
    def bound(m):
        k = RMAX / m
        w0 = Q(".0271")
        h0 = Q("1.82")
        area = 4 * x + 8 * y + 4 * w - Q(".75") * k**2
        assert area > 0
        c = root(Q(".69") * w0 * Z1) / area
        p = k * k * (w0 + (k * c) ** 2 * h0)
        t = Q(".5891") + k * k * (c * c * Q(".91") + 2 * c * root(h0 * Q(".011")))
        assert 0 < t < 1
        return 1 - (1 - t) / (1 + p)

    assert bound(2) < Q(".701") and bound(2) * (RMAX / 2) ** 2 < Q("1.73") < Q("1.734")
    assert bound(3) < Q(".629") and bound(5) < GAP and bound(9) < HI
    assert bound(RMAX / Q(".35")) < HI
    assert bound(2) < 1 and Q(".701") * (RMAX / 2) ** 2 > Q("1.73")
    for i, (u, l) in enumerate(zip(U, L, strict=True), 3):
        assert (RMAX / i) ** 2 * bound(i) < u < l
    print(
        "Axial energy, upper at X, ratio at m=9",
        float(energy),
        float(bound(2) * (RMAX / 2) ** 2),
        float(bound(9)),
    )


def shear_limits():
    """Eq. (10), using the same trace budget in both shear sectors."""
    r, tr = Q(27, 73), Q("1.101") / Z
    a, b = nums(".59746 .72789")
    lo = Q(".5") - r * b / 2 - tr / (6 * Q(".776"))
    ld = Q(".5") - r * 3 * (1 - a) / 4 - tr / (4 * Q("1.19"))
    assert 6 * Q(".776") > 2 * Q("1.19")
    lb = Q(".5") - r * (Q("1.5") - a) / 3 - tr / (6 * Q("1.19"))
    assert lo > Q(".3318") and ld > Q(".3555") and lb > Q(".3668")

    # Diagonal trial with rho=3/4. On each face the unnormalized
    # quadratic envelope in (tangential radius, normal offset) is
    # 3 diag(L_i^2) - L L^T. Check each coefficient in the basis
    # (unit L, transverse in the symmetry plane, remaining axis).
    mass = edge = Q(0)
    for L, v, R, H, A, q, p, u, w0 in (
        (nums("1 1/2 0"), nums("1 -2 0"), *nums(".491 .131 .438015 .127 1.2 1.8 1.3")),
        (
            nums("1 1/2 1/2"),
            nums("1 -1 -1"),
            *nums(".506 .080 .305231 .332 1.5 2.13 .75"),
        ),
    ):

        def prod(x0, y0):
            return sum(c * d for c, d in zip(x0, y0, strict=True))

        def weighted(x0, y0, L=L):
            return 3 * prod(tuple(c * c * z for c, z in zip(L, x0, strict=True)), y0)

        z = nums("0 0 1") if L[2] == 0 else nums("0 1 -1")
        ll, vv = prod(L, L), prod(v, v)
        assert prod(L, v) == prod(L, z) == prod(v, z) == 0
        assert weighted(L, z) == weighted(v, z) == 0
        assert weighted(v, v) == p * vv and weighted(z, z) <= p * prod(z, z)
        assert 4 * weighted(v, L) ** 2 <= u * u * vv * ll
        assert weighted(L, L) == ll * (w0 + ll)
        mass += A * (p * Q(".51") * R**2 + u * Q(".715") * R * H + w0 * H**2)
        edge += q * (p * R**2 + u * R * H + w0 * H**2)
    assert Q(".715") ** 2 > Q(".51")
    scale = 2 * (3 * Z1 / 32) ** 2 / Z
    defect = Q(1, 32) + Q(9, 32) * ((Z1 / 8) ** 2 * Q("3.025") ** 2 / Z - 1)
    assert (
        defect < Q(".03355")
        and mass * scale < Q(".02364")
        and edge * scale < Q(".02628")
    )
    # F3 vanishes on reflection-invariant chamber potentials. The F2
    # sum of squared differences is at most three times the F1 sum.
    c = Q(".83")
    assert Q(".127") < c * x and Q(".127") + 3 * Q(".332") < c * (x + 3 * y)
    base_o = Q(".5") + Q(".011") + Q(".0228")
    base_d = Q(".5") + Q(".03355") + 2 * Q(".02628") / (2 - c) + 2 * Q(".02364")
    uo = base_o + 2 * root(Q(".0271") * tr / 6)
    ud = base_d + tr / 8
    ub = (base_o + Q(2, 3) * Q(".0271") + 2 * base_d + tr / 4) / 3
    assert uo < Q(".587") and ud < Q(".646") and ub < Q(".615")
    print(
        "Shear brackets (off, diagonal, body)",
        *[float(t) for t in (lo, uo, ld, ud, lb, ub)],
    )


def skew_periods():
    # Sec. 9.1. Finite and asymptotic cutoffs use different hypotheses.
    assert LO * Q("1.7") ** 2 > Q(".864")
    assert (
        min(Q(".275") * Q(".35") ** 2, Q(".235") * Q(".425") ** 2, BANDS[1])
        > Q(".864") * Q("9.87") / 256
    )
    assert (
        max((1 + 2 * Q(".646") / Q(".3318")) / 3, Q(".587") / Q(".3555"))
        < Q("1.29") ** 2
        < 2
    )
    assert Q(".5") + (Q("1.5") - Q(".59746")) / 3 < Q(".801")
    k2 = 3 * Q("9.87") / 22**2
    assert k2 < Q(".494") ** 2
    assert Q(".235") * 11 / 3 > Q(".817") > Q(".801")
    assert Q(".817") * k2 < BANDS[1] < Q(".34")
    cases = total = 0
    for h in range(2, 33):
        for m in range(1, 49 // h + 1):
            n = m * h
            if n == 2:
                continue
            reps = range(-(n // 2), (n + 1) // 2)
            # Use two differences and one torsion row from the lattice basis.
            count = first = 0
            for i in reps:
                same = [j for j in reps if (i - j) % h == 0]
                for j, l in product(same, repeat=2):
                    count += 1
                    t = i * i + j * j + l * l
                    if t == 3:
                        assert h == 2 or i == j == l
                        first += 1
                    elif t:
                        assert t >= (4 if h == 2 else 6 if h == 3 else 11)
            assert count == h * m**3 and first == (8 if h == 2 else 2)
            cases += 1
            total += count
    print("Skew periods checked (incl. h=2 control), characters", cases, total)


def characters():
    # For small m enumerate every actual conjugate character. Keep distinct
    # representatives even when their norm is equal. Cache only the bound.
    def outside(r2):
        return max([Q(0)] + [v for r, v in zip(RAD, BANDS, strict=True) if r * r <= r2])

    assert GAP == 2 * LO and 3 * Q(".275") > GAP > HI
    assert 2 * (RMAX / 9) ** 2 < Q(".494") ** 2
    assert GAP * (RMAX / 14) ** 2 < BANDS[0]
    assert Q(".425") > RMAX * RAD[0] / 2
    count = 0
    for m in range(3, 31):
        k2 = (RMAX / m) ** 2
        line = GAP * k2
        assert Q("3.10") > line
        if m <= 8:
            assert line < L[m - 3] and U[m - 3] < L[m - 3]
        if m <= 6:
            low = {3: Q(".39"), 4: outside(Q(4, 16)), 5: Q(".100"), 6: Q(".069")}[m]
            assert low > Q(".25") * k2
        else:
            assert k2 < Q(".494") ** 2 and line < Q(".34")
        lengths = {}
        for i, j, l in product(range(-(m // 2), (m + 1) // 2), repeat=3):
            t = i * i + j * j + l * l
            lengths[t] = lengths.get(t, 0) + 1
        assert (
            lengths[0] == 1 and lengths[1] == 6 and lengths[2] == 12 and lengths[3] == 8
        )
        assert sum(lengths.values()) == m**3
        count += m**3
        for t in lengths:
            if t <= 1:
                continue
            if m <= 8:
                if t >= 4:
                    assert outside(Q(4 * t, m * m)) > L[m - 3]
                continue  # t=2,3 and the axial third branch are separate tests
            if t == 2:
                assert t * k2 < Q(".494") ** 2
                continue
            if t * k2 <= Q(".425") ** 2:
                assert t * Q(".275") > GAP
                continue
            extra = {(10, 3): Q(".063"), (12, 3): Q(".042")}.get((m, t), 0)
            assert max(outside(Q(4 * t, m * m)), extra) > line
    assert Q(".34") > GAP * (RMAX / 9) ** 2
    # The diagonal additional period (5,5,5) in the tenfold cube.
    skew = [
        i * i + j * j + l * l
        for i, j, l in product(range(-5, 5), repeat=3)
        if (i + j + l) % 2 == 0
    ]
    assert (
        len(skew) == 500
        and skew.count(0) == 1
        and skew.count(2) == 12
        and 1 not in skew
    )
    assert GAP * (Q("3.14") / 10) ** 2 > Q(".0593") > outside(Q(2, 25))
    print("Characters counted, 3<=m<=30, skew count", count, len(skew))


def rectangles():
    # Read rectangles.md with proof.md Sections 6 and 8.
    K, c0, hi, v0 = nums(".35 .025 .60 .864")
    Mh, Qh, Ch, Dh, Rh = nums("3.59 6.42 9.07 6.21 6.38")
    assert K < Q(".494") and K < RMAX / 5
    assert (
        2 * (4 * X + 8 * Y + 4 * W) ** 2 < Ch**2
        and 4 * x + 8 * y + 4 * w > Rh > Q(".75") * K * K
    )
    assert Mh**2 > Z1 * Q("1.82") and Qh > Z1 * Q(".91") and Qh + GH * Ch**2 < Dh**2
    assert Q("1.18") ** 2 > Q("1.38") and Q(".89") ** 2 < 3 * Q(".265")
    # Var(x) <= s/2-s^2 <= 1/16 along a coordinate axis.
    assert Q(".25") ** 2 == Q(1, 16)

    def polynomial(vector, K=K):
        # A quadratic lower bound. Variables in this order are k, a,b,c,d,R.
        k, a, b, c, d, R = vector
        C = Q("1.23") * K * (b + Q(".445") * K * d)
        Z0 = (
            Q("1.18")
            * K**2
            * (Q(".265") * K * b + Q(".89") * d)
            / (Rh - Q(".75") * K**2)
        )
        J0 = Dh * R + GH * Ch * C + Mh * K * (a + k / 4 + K * (1 + hi) * d)
        # Combine the three odd bounds and two even bounds.
        odd = (
            Q(".715") * (Q(".515") * c * c + Q("1.10") * d * d - GH * C * C)
            + Q(".24") * (Q("3.05") * d * d - Q("1.30") * C * C)
            + Q(".045") * (R * R - GH * C * C)
        )
        even = (
            Q(".60") * (Q(".73") * a * a + Q(".69") * b * b)
            + Q(".40") * Q("3.10") * b * b
        )
        assert sum(nums(".715 .24 .045")) == 1
        common = odd - hi * K * K * d * d - 2 * K * (a * d + b * c)
        multiplier = Q(".44") * (common + even - hi * K * K * b * b - (v0 - LO) * k * k)
        correction = Z0 * J0 + Z0**2 * (Qh + K * K * Mh**2) / 4
        mass = c0 * (k * k + K * K * (b * b + (d + Mh * Z0 / 2) ** 2))
        return LO * k * k + common - K * k * d / 2 - correction - mass + multiplier

    def diagonalize(f, n):
        cols = [[Q(i == j) for i in range(n)] for j in range(n)]
        diag = [f(z) for z in cols]
        A = [
            [
                (f([a + b for a, b in zip(x, y, strict=True)]) - diag[i] - diag[j]) / 2
                for j, y in enumerate(cols)
            ]
            for i, x in enumerate(cols)
        ]
        assert all(A[i][i] == diag[i] for i in range(n))
        pivots = []
        while A:
            v = A[-1][-1]
            assert v > 0
            pivots.append(v)
            A = [
                [t - row[-1] * A[-1][j] / v for j, t in enumerate(row[:-1])]
                for row in A[:-1]
            ]
        return pivots

    pv = diagonalize(polynomial, 6)
    lo = nums(".0647 1.99 .530 .045 .054 .013")
    assert all(q > r for q, r in zip(pv, lo, strict=True))
    print("Rectangles reversed rational pivots", *[float(n) for n in pv])
    # Changing only K to .36 invalidates this sufficient polynomial test.
    bad = polynomial(nums("401 364 579 563 132 193"), Q(".36"))
    assert bad < -3077
    print("Negative control for the same polynomial at K=.36", float(bad))
    # Shorter competing axes in (k1,sqrt(2)k1) have period >=9.
    assert 2 * 8**2 < 12**2 and RMAX / 9 < K
    gap = 2 * c0
    assert GAP - HI > gap / 12 and gap == Q(".05")
    # In the open band above K, a first axial harmonic has period <=8.
    # For (13,9,1), dropping the lower cutoff would break this step.
    assert 2 < Q(13, 9) ** 2 < 1 + Q(13, 12) ** 2
    for m in [12, 13]:
        assert Q(m, 8) ** 2 >= 1 + Q(m, m - 1) ** 2
        assert Q(".275") * (1 + Q(m, m - 1) ** 2) > HI + gap / m
    assert Q(".275") * K * K > GAP * (RMAX / 14) ** 2
    assert Q(".235") * Q(".425") ** 2 > GAP * (RMAX / 12) ** 2
    assert Q(".472") > RMAX * RAD[1] / 2 and BANDS[1] > GAP * (RMAX / 12) ** 2
    assert GAP > HI * Q(134, 133) ** 2
    assert 2 * (RMAX / 134) ** 2 < K * K
    print("Rectangular periods m>=12, gap multiplier", gap)


if __name__ == "__main__":
    pi_bounds()
    transfer()
    geometry()
    acoustics()
    trials()
    shear_limits()
    characters()
    skew_periods()
    rectangles()
    print("PASS: secondary scalar inequalities, conditional on the stated inputs")
