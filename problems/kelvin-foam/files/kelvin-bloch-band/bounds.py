"""Flux transfer, geometric moments and the long-wave bound.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See accompanying record.
The constants below are explicit hypotheses or outward rational roundings.
"""

from fractions import Fraction as F

from patch import EM, JREL, sqrt_up

RAW = F(".39")
SMALL = F(".425")
RADIUS = F(".27")
TARGET = F(3, 8)
BALL = F(".16")
OUTER = F(".034")
AE, BE = F(".60"), F("1.18")
AO, BO = F(".53"), F("1.10")
FH = F("1.197")
STRONG, MASS = F(".73"), F(".69")
ALL_PLUS, SWAP_PLUS = F("1.19"), F(".776")
A2, B2, PRICE = F(".66"), F(".70"), F(".24")
LONG, GAP = F(".494"), F(".602")
PI = F("3.142")
H2 = 24 * F(".166203") ** 2 * F(".438015")
TRACE = FH - F(".096")
# (period, compressed lambda, next lower, axial upper, graph penalty)
CUBES = [
    (3, ".816", ".80", ".690", 12),
    (4, ".426", ".41", ".377", 12),
    (5, ".266", ".25", ".238", 12),
    (6, ".186", ".17", ".164", 12),
    (7, ".131", ".124", ".120", "4.7"),
    (8, ".09945", ".0929", ".0917", "4.7"),
]
# (period, number of nonzero coordinates, lambda, goal, graph penalty)
EXTRA = [
    (5, 1, ".115", ".100", 12),
    (6, 1, ".084", ".069", 12),
    (10, 3, ".070", ".063", "4.7"),
    (12, 3, ".049", ".042", "4.7"),
]
ZLO, ZHI = F("7.05111"), F("7.05113")


def bounds(mesh, moments, raw=False):
    if raw:
        G, D = [
            2 * max(sum(moments[f][i] for f in inc) for inc in mesh.incident)
            for i in (1, 2)
        ]
    else:
        G, D = [max(z[i] / z[0] for z in moments) for i in (1, 2)]
    B = (1 + JREL) * sqrt_up(D) + JREL * sqrt_up(G)
    # Handoff to the project-independent rational check in check_limits.py.
    g_limit, b_limit = (
        (F("10.879"), F(".008411")) if raw else (F("1.062"), F(".001063"))
    )
    assert G < g_limit and B * B < b_limit
    return G, B * B


def gamma(mesh, data, lam, ph, beta, raw=RAW, sigma=F(".7"), kernel=False):
    _, _, mom, _, k = data
    if ph is None:
        mu = (lam / (1 + lam * k) - EM) / (1 + JREL)
        print("  No pressure, beta_*", float(mu))
        assert mu > beta
        return
    G, b2 = bounds(mesh, mom, True)
    d = b2 / (1 / ph - 1 / raw - k * G / sigma)
    assert 0 < sigma < 1 and d > 0
    mu = (lam / (1 + lam * k / (1 - sigma)) - d - EM) / (1 + JREL)
    print("  raw flux G, B^2, loss, beta_*", *[float(x) for x in (G, b2, d, mu)])
    assert mu > beta
    if kernel:
        # On the kernel the term 1/raw drops out of the denominator.
        dc = b2 / (1 / ph - k * G / sigma)
        beta_c = (lam / (1 + lam * k / (1 - sigma)) - dc - EM) / (1 + JREL)
        assert dc > 0 and beta_c > F("1.15") > 3 * TARGET
        print("  On the volume kernel beta_*", float(beta_c))


def gamma_mass(mesh, data, lam, ph, sigma):
    """Transfer the same two matrices on the kernel and with a flux penalty."""
    _, _, mom, _, k = data
    G, b2 = bounds(mesh, mom, True)
    dc = b2 / (1 / ph - k * G / sigma)
    mu = (lam / (1 + lam * k / (1 - sigma)) - dc - EM) / (1 + JREL)
    assert 0 < sigma < 1 and dc > 0 and mu > F("3.10")
    # Same two matrices with an allowance for nonzero true flux.
    loss = b2 / (1 / ph - 1 / F("1.30") - k * G / sigma)
    full = (lam / (1 + lam * k / (1 - sigma)) - loss - EM) / (1 + JREL)
    assert loss > 0 and full > F("3.05")
    print("  Gamma mass with flux penalty 1.30, beta_*", float(full))
    print(
        "  Gamma restricted mass: G, B^2, loss, beta_*",
        *[float(x) for x in (G, b2, dc, mu)],
    )


def exterior(mesh, data, lam, P):
    _, _, mom, _, k = data
    G, b2 = bounds(mesh, mom)
    tau = F(16)
    f, d = P * (1 + tau) * k * G, P * (1 + 1 / tau) * b2
    assert 0 < f < 1 and d > 0
    mu = (lam / (1 + lam * k / (1 - f)) - d - EM) / (1 + JREL)
    assert mu > 0
    print("  graph flux G, B^2, f, d, mu_*", *[float(x) for x in (G, b2, f, d, mu)])
    return mu


def spatial():
    u, v, w = map(F, [".438015", ".305231", ".552594"])
    lo1, lo2, lo3 = map(F, [".438011", ".305227", ".552589"])
    eps = F("2e-7")
    assert eps > F("4.502612e-8") * F("2.8")
    # C2-G1 and the site directions in Sec. 2.1 of Jeong v2.
    # The axis through a Z14 site has two axial, four F1 and eight F2 faces.
    # F1 and F2 half-disk first moments along the site axis. Bound the
    # positive part only, since the signed normal offsets have fixed signs.
    r = F(".89")
    area = u, v, w
    projected = list(map(F, [".491", ".506", ".65"]))
    height = list(map(F, [".681", ".693", ".5"]))
    assert F(".68") + eps < height[0]
    assert sqrt_up(F(3, 8)) + F(".079") + eps < height[1]
    assert (1 + JREL) * F("1.016") / (1 - JREL) < F("1.017")
    for R in projected:
        assert F("1.017") * R**2 / 2 + 2 * R * eps + eps**2 < F(".51") * R**2
    axis, trace = F(0), F(0)
    for i, (mult, s) in enumerate([(4, F(1, 5)), (8, F(1, 6)), (2, F(1))]):
        R, h = projected[i], height[i]
        first = F("1.016") * (1 + JREL) * 2 * R**3 / (3 * (lo1, lo2, lo3)[i]) + eps
        second = F(".51") * R**2
        trace += mult * area[i] * (h**2 + second)
        axis += (
            mult
            * area[i]
            * (s * h**2 + 2 * h * sqrt_up(s * (1 - s)) * first + (1 - s) * second)
        )
    # For Z12 even the unrefined isotropic bound suffices.
    iso = 4 * u * r * r
    dmax = max(axis, trace / 2, iso)
    assert dmax < F("1.62") and 2 * F("1.62") == F("1.8") ** 2
    # Transverse to the site axis. Subtract the two F3 axial
    # contributions before halving the trace. Shared faces occur twice.
    transverse = (trace - lo3 / 2) / 2
    shared = w * F(".51") * F(".65") ** 2
    assert trace < F("3.034") and transverse < F("1.38")
    assert shared < F(".12") and transverse + shared < F("1.23") ** 2
    print(
        "Z14 trace, transverse, shared",
        *(float(x) for x in (trace, transverse, shared)),
    )
    # The site-pair midpoint lies on the common normal axis of each frame.
    assert max(
        sqrt_up(F(".49") ** 2 + F(".13") ** 2),
        sqrt_up(F(".505") ** 2 + F(".079") ** 2),
        sqrt_up(F(".5") ** 2 + F(".401") ** 2),
    ) + eps < F(".65")
    assert F(".65") ** 2 + F("1.5") / 12 < F(".55")
    J = (30 * u + 36 * v + 6 * w) / 3
    assert J < F("3.025") ** 2 and 0 < J - 64 / ZHI < F(".269") ** 2
    assert r * sqrt_up(8 / ZLO) < F(".95")
    assert r * r * sqrt_up(8 / ZLO) / 2 < F(".425")
    # Trace of the divergence identity: integral of L.n = 24. Only
    # curved faces have nonzero angular error. No projected areas used.
    assert 2 / (1 - F(".2") ** 2 / 12) < F("2.02")
    assert F("1.118") ** 2 < F(5, 4)
    deficit = 24 * (sqrt_up(F(5, 4)) * u + sqrt_up(F(3, 2)) * v) + 6 * w - 24
    q = F("2.02") * deficit / (3 * ZLO * F("1.118"))
    rad = sqrt_up(24 * (u + v) * q / (3 * ZLO))
    assert F("1.3") ** 2 > F(27, 16)
    mlo = (24 * (F(".68") * lo1 + lo2 / 2) + 6 * lo3) / (3 * ZHI) - F("1.3") * rad
    # Spherical derivative at the F1,F2 frame normals and the universal
    # upper bound 14/3 for the second derivative along unit-speed geodesics.
    for n2 in [(F(1, 5), F(0), F(4, 5)), (F(1, 6), F(2, 3), F(1, 6))]:
        assert (
            16 * (sum(x**3 for x in n2) - sum(x**2 for x in n2) ** 2) <= F(".96") ** 2
        )
    mhi = (24 * (F(".68") * u + v / 2) + 6 * w) / (3 * ZLO)
    mhi += F(".96") * rad + F(7, 3) * q
    print("Divergence deficit, squared angular error", float(deficit), float(q))
    # Bound 2*std of (d.n)^2 under the n_z^2 / Z probability.
    s = F(".2036")
    assert 0 < (1 - mlo) / 2 < s < F(1, 3)
    assert 4 * (2 * s / 3 - s * s) < F(".62") ** 2
    assert 3 * (1 - mlo) / 4 < F(".3054") and mhi / 2 < F(".364")
    assert 8 * F(".166201") ** 2 * lo1 > F(".096")
    assert FH / (4 * ZLO) < F(".0426") and (FH / 12 + H2 / 9) / ZLO < F(".019")
    print(
        "Site second moment <=",
        float(dmax),
        "fourth moment in",
        float(mlo),
        float(mhi),
    )


def acoustic():
    spatial()
    # Even, not volume preserving. Potentials +1,-1 on Z12 and 0 on Z14.
    # Geometry and multiplicities checked by input_bounds and Mesh.
    a1 = F(".438015")
    contrast = RAW * 12 * a1 - F(".1099") / a1
    assert contrast < F("1.80") < F("1.8537324666")
    print("Gamma pressure contrast, quotient <=", float(contrast))
    # Translation removal in the odd form via the negative Schur block.
    ao = F(".515")
    assert AO * BO / (BO + AO * FH / (3 * ZLO)) > ao
    assert A2 * B2 / (B2 + A2 * FH / (3 * ZLO)) > F(".625")
    assert PI * RADIUS / 2 < SMALL and SMALL**2 < F(".181")
    assert LONG**2 < F(".245")
    for k, L, goal in [(SMALL, F(".34"), F(".56")), (LONG, F(".40"), F(".34"))]:
        L2 = (
            ZHI
            * (
                (F(".269") + k**2 * F(".55") * F("3.025") / 2) ** 2
                + (k * F(".65") * F("3.025")) ** 2
            )
            / (8 * (1 - F(".89") ** 2 * k**2 / 2)) ** 2
        )
        assert L2 < L * L
        flux = RAW * k * k * (F("1.8") + F(".95") * k * L) ** 2
        R = 1 / AE - 1

        def coeff(t, k=k, L=L, R=R, flux=flux):
            d = (F(".5") + R * F(".364") / 3 + F(".019") / t) * k * k * L * L
            a = F(".5") - R * F(".364") - F(".0426") / t
            b = BE - flux - k * k * (1 / ao - 1) - t - d
            c = BO - flux - R * k * k - d
            return a, b, c

        if k == SMALL:
            a, b, c = coeff(F(".68"))
            x, y, z = a - BALL, b - k * k * BALL, c - k * k * BALL
            det = x * z - (R * k / 2) ** 2
            assert min(x, y, z) > 0 and det > F(".00329")
            # The displayed upward rounding .265 alone does not give .00329.
            assert flux < F(".265") and 0 < det - x * (F(".265") - flux) < F(".00329")
            assert BALL * F("3.14") ** 2 / 4 > TARGET
            print(
                "Long wave: x,y,z,det,det(.265)",
                *(float(w) for w in (x, y, z, det, det - x * (F(".265") - flux))),
            )
        a, b, c = coeff(F(".04"))
        third = (min(a, 0) * k * k * L * L + min(b, c) - R * k * k * L) / (1 + L * L)
        assert third > goal > k * k
        print("k,L,flux,third", *(float(w) for w in (k, sqrt_up(L2), flux, third)))


def positive(name, x, y, z, xu, yu=F(0)):
    det = x * y * z - x * yu**2 - y * xu**2
    assert min(x, y, z, det) > 0
    print(
        name,
        "x,y,z,xu,yu,xz-xu^2,det",
        *(float(w) for w in (x, y, z, xu, yu, x * z - xu**2, det)),
    )
    return det


def refined():
    R = 1 / STRONG - 1
    for end, charge, rate in [
        (".35", ".490", ".301"),
        (".425", ".368", ".275"),
        (".472", ".268", ".235"),
    ]:
        k, g, c = map(F, (end, charge, rate))
        assert 0 < k <= LONG
        L = F(".34") if k <= SMALL else F(".40")
        # All-positive and three off-diagonal shear projections are orthogonal.
        gd = g + F(".41")
        left = min(MASS, ALL_PLUS - gd, SWAP_PLUS - g)
        assert left == SWAP_PLUS - g > 0 and RAW >= PRICE
        B = max(
            R * F(".3054") + TRACE / (4 * ZLO * gd),
            R * F(".364") + TRACE / (6 * ZLO * g),
        )
        D = (F(".5") + B / 3 + H2 / (9 * ZLO * gd)) * (k * L) ** 2
        flux = RAW * k * k * (F("1.8") + F(".425") * k * k * L) ** 2
        x = F(".5") - B - c
        y = left - flux - k * k * (1 / F(".625") - 1 + c) - D
        z = B2 - flux - k * k * (R + c) - D
        positive("All directions " + end, x, y, z, R * k / 2)
    k, c = LONG, F(".301")
    # S diagonal. Only the reflection-invariant part pays for curvature.
    g = F(".56")
    x = F(".5") - R * F(".3054") - TRACE / (4 * ZLO * g) - c
    flux = RAW * (F("1.8") * k) ** 2
    y = min(ALL_PLUS - g, MASS) - flux - k * k * (1 / F(".515") - 1 + c)
    z = BO - flux - k * k * (R + c)
    positive("Diagonal shear", x, y, z, R * k / 2)
    # S off diagonal. One pair of Z14 sites, and a centered mixed term.
    g = F(".455")
    x = F(".5") - R * F(".364") - TRACE / (6 * ZLO * g) - c
    h = F("1.23") * k
    l = h * F(".445") * k
    y = min(SWAP_PLUS - g, MASS) - PRICE * h * h - k * k * (1 / F(".625") - 1 + c)
    z = B2 - PRICE * l * l - k * k * (R + c)
    v = PRICE * h * l
    positive("Off-diagonal shear", x, y, z, F(".62") * R * k / 2, v)
    assert x * y * z - y * (R * k / 2) ** 2 - x * v * v < 0


def axial():
    """Upper bounds from two parity-related, exactly corrected trials."""
    # Trial w = -(7/8)(Z/8) <L,S y_mid>. Average three coordinate shears.
    A = list(map(F, [".438015", ".305231", ".552594"]))
    q = list(map(F, [".127", ".332", ".0065"]))
    s2 = list(map(F, ["1.25", "1.5", "1"]))
    R = list(map(F, [".491", ".506", ".65"]))
    H = list(map(F, [".131", ".080", "0"]))
    # F2 has |L_i| >= .5 in every coordinate.
    U = [F(0), F(".5"), F(0)]
    counts = [24, 24, 6]
    rho = F(7, 8)
    coef = rho * ZHI / 8
    mass = boundary = F(0)
    eps = F("2e-7")
    assert (1 + JREL) * F("1.016") / (1 - JREL) < F("1.017")
    for i in range(3):
        t = R[i] ** 2
        # Star-shaped projection about the site foot. The true mean of
        # the squared projected radius includes the material displacement.
        assert F("1.017") * t / 2 + 2 * R[i] * eps + eps**2 < F(".51") * t
        b = counts[i] * coef**2 / (12 * ZLO)
        h = H[i] ** 2
        base = (2 * s2[i] - U[i]) * h
        mass += b * A[i] * ((s2[i] - U[i]) * F(".51") * t + base)
        boundary += b * q[i] * ((s2[i] - U[i]) * t + base)
    # Residual of the projected gradient, and the curvature cross term.
    residual = (1 - rho) ** 2 / 2 + rho**2 * (ZHI**2 * F("3.025") ** 2 / 64 - ZLO) / (
        2 * ZLO
    )
    cross = 2 * sqrt_up(mass * FH / (6 * ZLO))
    energy = F(".5") + residual + cross + boundary
    assert (
        mass < F(".0271")
        and boundary < F(".0228")
        and residual < F(".011")
        and energy < F(".5891")
    )
    print(
        "Transverse trial M/Z, Robin/Z, gradient residual, limiting upper",
        *[float(p) for p in (mass, boundary, residual, energy)],
    )
    # h is the jump of +1 and -1 at the two y-axis Z14 chambers.
    mh = (8 * A[0] + 16 * A[1] + 8 * A[2]) / ZLO
    qh = (8 * q[0] + 16 * q[1] + 8 * q[2]) / ZLO
    assert mh < F("1.82") and qh < F(".91")
    area = 4 * F(".438011") + 8 * F(".305227") + 2 * F(".552589")

    def coefficient(k):
        assert 0 < k <= PI / 2
        # h is 2 on the two shared F3s. Each of four equivalent chambers
        # sees at most half the mass of w. Retain the exact mass quotient.
        denom = area + 2 * F(".552589") - F(".75") * k * k
        assert denom > 0 and 2 * F(".75") == F("1.38") + F(".12")
        c = sqrt_up(F("1.38") * mass * ZHI / 2) / denom
        p0 = k * k * (mass + k * k * c * c * mh)
        t = energy + k * k * (c * c * qh + 2 * c * sqrt_up(mh * residual))
        assert 0 < t < 1
        upper = (t + p0) / (1 + p0)
        print(
            "Axial k, correction, coefficient, absolute upper",
            *(float(t) for t in (k, c, upper, k * k * upper)),
        )
        return upper

    assert coefficient(PI / 2) * (PI / 2) ** 2 < F("1.73") < F("1.734")
    assert coefficient(PI / 3) < F(".629")
    assert coefficient(PI / 5) < F(".602")
    assert coefficient(PI / 9) < F(".593")
    assert coefficient(F(".35")) < F(".593")
    assert PI / 9 < F(".35")
    assert [m for m, *_ in CUBES] == list(range(3, 9))
    for m, _, goal, upper, _ in CUBES:
        k = PI / m
        assert k * k * coefficient(k) < F(upper) < F(goal)
        assert GAP * k * k < F(goal) < F("1.15")
        if m >= 7:
            assert k < LONG and F(".34") > F(goal)


def periods(bands):
    """Numerical comparisons after all interval and point tests succeed."""

    def outside(m, l):
        return max(F(g) for r, _, _, g in bands if F(r) ** 2 * m * m <= 4 * l)

    extra = {(m, l): F(g) for m, l, _, g, _ in EXTRA}
    assert 2 * F(".301") == GAP and 3 * F(".275") > GAP > F(".593")
    assert 2 * (PI / 9) ** 2 < LONG**2 and GAP * (PI / 14) ** 2 < OUTER
    for m, _, goal, _, _ in CUBES:
        k = PI / m
        if m <= 6:
            low = {3: F(".39"), 4: outside(4, 1)}.get(m, extra.get((m, 1)))
            assert low > F(".25") * k * k
        if m >= 4:
            assert outside(m, 4) > F(goal)
    # The only remaining comparisons are l=3 and l>=4 for 9 <= m <= 13.
    for m in range(9, 14):
        k = PI / m
        target = GAP * k * k
        assert target < F(".34")
        assert outside(m, 4) > target
        if 3 * k * k > SMALL**2:
            assert max(outside(m, 3), extra.get((m, 3), F(0))) > target
    print("Cubic m>=3: multiplicity 12, next >= .602 (pi/m)^2")
