"""Exact inequalities for the angular-gap refinement in corners.md.

Only standard-library arithmetic and the three companion programs.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
"""

from fractions import Fraction as F

import budget as b
import check as c
from budget import check, ph, pl, q
from crosscheck import add, mul, power, segment

q_star, quadratic = q(".306"), q(".964")
high = q("1.25")
isolated, full, repeated = q(".00105"), q(".00190"), q(".00105")
aggregate = b.mu * (4 * pl - 20 * b.OMEGA) - 12 * b.tax


def high_degree(k):
    check(7 <= k <= 14)
    return q(".006") if k == 7 else q(".001") * k


def local():
    """A13 with extra terms. Keep the number h of marked sectors."""
    Z = q("1.085") ** 2
    cap = b.cap
    gap = b.L * pl / 3 - cap(Z + 2 * b.L, F(1))[1] + cap(Z, F(1))[0]
    check(gap > 0)
    pieces = rows = states = 0

    def disk(k, r, R):
        a = R * R
        w = 1 + b.shift if k == 5 else 1 - b.shift
        return pl * a - (k - r) * cap(a, F(1))[1] - r * cap(a, w)[1]

    def endpoints(k, area, top, due, slope=F(1)):
        nonlocal pieces, rows
        rows += 1
        pieces += b.certify(k, b.coef(area), due)
        pieces += b.certify(k, b.coef(area + slope * top), due + b.u0 * top)

    R = q("1.31")
    w = 1 + b.shift
    for v in [q(".05"), q(".14")]:
        check(cap(R * R, w)[0] - cap(R * R, w + v)[1] > q("1.18") * b.yl(v))
    endpoints(5, disk(5, 0, q("1.236")), 5 * b.LOW, isolated - b.tax, q("1.16"))
    endpoints(5, disk(5, 5, R), 5 * b.LOW, 5 * b.gain + full - b.tax, q("1.18"))

    radii = [1155, 1141, 1126, 1111, 1096, 1080, 1062]
    for r, radius in enumerate(radii):
        for z in range(7 - r):
            ell = r + z
            for m in range(1, ell + 1):
                h = 2 * ell - m
                if h > 6 or (ell < 6 and m == ell):
                    continue
                states += 1
                due = -r * b.charge - z * b.loss + m * repeated
                endpoints(6, disk(6, r, F(radius, 1000)), 6 * b.HIGH, due)
                area = disk(6, r, q("1.085")) + (6 - h) * gap
                endpoints(6, area, 6 * b.HIGH + h * ph * b.L / 3, due)

    for k in range(7, 15):
        area = disk(k, 0, q("1.085"))
        due = (k - 6) * b.big + high_degree(k)
        # v=0 on this disk works also for negative Delta.
        if k == 7:
            endpoints(k, area, k * b.HIGH, due)
            endpoints(k, area + gap, k * b.HIGH + 5 * ph * b.L / 3, due)
        else:
            endpoints(k, area, k * b.HIGH + 2 * ph * b.L, due)
    print("Degree-six states", states, "endpoint pairs", rows, "Bernstein pieces", pieces)


def triangulation():
    # Cost of two changes of type around a 5-vertex.
    step = full / 2
    check(isolated <= full)
    check(repeated + b.mu * b.OMEGA / 3 > 2 * step)
    check(high_degree(7) >= 6 * step)
    for k in range(8, 15):
        check(high_degree(k) >= k * step)
    for k in range(2, 5):
        rate = b.small[k] + b.tax * (6 - k) - b.loss * k - b.mu * b.OMEGA * (8 * k - 30) / 3
        check(rate > q(".0109"))
        check(aggregate + 12 * isolated + rate - (6 - k) * isolated > q_star)
    check(aggregate + 13 * isolated > q_star)
    check(aggregate + 10 * isolated + 2 * full > q_star)
    print("Triangulation surplus >=", b.floor_text(aggregate + 13 * isolated))


def other_faces():
    check(6 * b.d0 < q_star < 8 * b.d0)
    check(0 < q_star - 6 * b.d0 < q(".04"))
    check(q_star - 4 * b.d0 < q(".12"))
    b.certify(15, q("1.904"), q_star)
    check(b.extra > q_star - 2 * b.d0)
    b.single(6, 14, high)
    s = q(".525")
    t = (s - s**3 / 6 + s**5 / 120) / b.cos_low(s)

    def sin_lower(x):
        return x - x**3 / 6 + x**5 / 120 - x**7 / 5040

    check(t < sin_lower(q(".62")) and t**2 < sin_lower(q(".35")))
    fee = b.credit(2 * s)
    check(b.yh(fee) / (2 * b.L) == q(".103"))
    check(b.yl(fee) / (2 * b.L) > q(".313"))
    check(b.limit - high > q(".21"))
    check(6 * q(".103") + 4 * q(".21") > q("1.45"))
    quad = q("2.15")
    check(2 * q("1.24") - 4 * q(".103") < quad and q("1.24") + q(".70") < quad)
    for d in range(1, 4):
        loss = 4 * b.limit - 2 * pl + 19 * (q_star - 2 * b.d0 * d)
        if d == 1:
            check(loss - q("1.45") < quad)
            loss = quad
        penalty = b.mu * b.gaps[3] if d == 2 else 0
        floor = (
            aggregate
            - penalty
            + d * (2 * b.d0 - 2 * b.tax - b.loss - b.mu * (10 * b.OMEGA / 3 + loss))
        )
        check(floor > q_star)
        print("Deficit", d, "surplus >=", b.floor_text(floor))


def one_tangent():
    """A second comparison with much coarser rational constants."""
    L, R = q("4.886"), q("4.907")
    m, Z, z = q("5661.02"), q("5.0393"), q(".208")
    pi_l, pi_h, rho, a = map(q, ("3.14159265", "3.14159266", "1.7320508", "1.03579429"))
    check(pi_l < pl < ph < pi_h and rho < b.rl)
    check(a < pi_l / 3 - 2 * b.atan(z, 9) + 2 * z / (1 + z * z))
    slope, c2, k = pi_h / (9 * rho * m), 2 / (3 * (1 + z * z)), 2 * rho * a * a

    def u(s):
        return slope * (Z + m * (Z - s)) ** 2 + q(".00003") + c2 * s * s

    def du(s):
        return -2 * m * slope * (Z + m * (Z - s)) + 2 * c2 * s

    def g(v):
        return (1 - 2 * v) ** 2 / (1 - v)

    check(35 < u(R) < u(L) < 43 and du(R) < -297 and 0 < 2 * (m * m * slope + c2) < 2284)
    check(3 * 297**2 > 43 * 2284)
    check(g(q(".02")) < 36 * pi_l / R**3 < 36 * pi_l / L**3 < 1)
    s = q("4.894043")
    gamma = 36 * pi_l / s**3
    a0, b0 = q(".011771381"), q(".011771382")
    check(g(a0) > gamma > g(b0))

    def derivative(v):
        return 3 * gamma / s / (4 - 1 / (1 - v) ** 2)

    p = k * s / u(s) ** 2
    y = b.B0 * p + quadratic * p * p
    dy = (b.B0 + 2 * quadratic * p) * k * (u(s) - 2 * s * du(s)) / u(s) ** 3
    low, high = q(".1987300"), q(".1987305")
    check(y > q(".011771396"))
    check(low < derivative(a0) < derivative(b0) < high and low < dy < high)
    check(0 < s - L < q(".013") and 0 < R - s < q(".013"))
    margin = q(".011771396") - b0 - (high - low) * q(".013")
    check(margin == q(".0000000075"))
    print("Global tangent margin >", b.floor_text(margin, 10))


def threshold():
    check(b.B0 - b.B <= q(".03135") * b.P)
    check(12 * (b.d0 + b.d1) + q_star - q(".03135") >= quadratic)
    check(b.B0 + quadratic * b.P < q("1.03"))
    m, Z, z = q("5661.02"), q("5.0393"), q(".208")
    err = q(".00003")
    lo, hi = q("4.886"), q("4.907")
    check(Z + m * (Z - hi) > 300)
    check(err * m * 300 > q("7.23"))
    a = b.trunc(pl / 3 - 2 * b.atan(z, 17) + 2 * z / (1 + z * z), 16)
    check(a > 0)
    S = [0, F(1)]
    X = [Z * (1 + m), -m]
    U = add(mul(ph / (9 * b.rl * m), X, X), [err], mul(2 / (3 * (1 + z * z)), S, S))
    num, den = mul(2 * b.rl * a**2, S), mul(U, U)
    N = mul(num, add(mul(b.B0, den), mul(quadratic, num)))
    H = mul(den, den)
    T = add(H, mul(-2, N))
    diff = add(mul(36 * pl, H, add(H, mul(-1, N))), mul(-1, power(S, 3), T, T))
    print(
        "m =",
        m,
        "degree",
        len(diff) - 1,
        "Bernstein pieces",
        segment(T, lo, hi),
        segment(diff, lo, hi),
    )
    c.control(q("4.89406"), 5662, b.B0, quadratic)


if __name__ == "__main__":
    local()
    triangulation()
    other_faces()
    one_tangent()
    threshold()
