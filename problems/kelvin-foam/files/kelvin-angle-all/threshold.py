"""Bernstein proof for a necessary size, plus a two-sided failure check.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6). Only standard Python.
"""

from fractions import Fraction as F
from math import comb

from bounds import PI, SPHERE, I, Z


# Polynomials have rational coefficients, in ascending order.
def mul(*factors):
    p = [1]
    for f in factors:
        if isinstance(f, (int, F)):
            f = [f]
        q = [0] * (len(p) + len(f) - 1)
        for i, u in enumerate(p):
            for j, v in enumerate(f):
                q[i + j] += u * v
        p = q
    return p


def add(*terms):
    p = [0] * max(map(len, terms))
    for t in terms:
        for i, u in enumerate(t):
            p[i] += u
    return p


def powers(p, n):
    return mul(*([p] * n))


def bernstein(p, a, b):
    """Coefficients for s=a+(b-a)t in the Bernstein basis on [0,1]."""
    n = len(p) - 1
    q = [
        (b - a) ** j * sum(comb(i, j) * p[i] * a ** (i - j) for i in range(j, n + 1))
        for j in range(n + 1)
    ]
    return [sum(q[j] * F(comb(i, j), comb(n, j)) for j in range(i + 1)) for i in range(n + 1)]


def positive(b, depth=0):
    if min(b) > 0:
        return len(b)
    assert depth < 10
    left = [b[0]]
    right = [b[-1]]
    while len(b) > 1:
        b = [(x + y) / 2 for x, y in zip(b, b[1:])]
        left.append(b[0])
        right.append(b[-1])
    return positive(left, depth + 1) + positive(right[::-1], depth + 1)


def bridge():
    # Only the changes to the two-graph estimate.
    u = I("4.910")
    gamma = 36 * PI / u**3
    v = (4 - gamma - (gamma * (8 + gamma)).root()) / 8
    t = I(".015")
    print("bridge gamma and v*", gamma, v)
    assert gamma > I(".955") and v < t
    assert 3 * PI / u**3 > I(".02")
    assert I("1.0065") + I(".6894") * t < I("1.03")
    assert I(".26") > (8 + 2 * I("1.03") ** 2) * t
    assert I(".987") / (I(".955") * (1 - t / 2)) < I("1.05")
    assert t / (1 - t / 2) < I(".01512")
    x = I("1.16") ** 2
    loss = I(".00061") * I(".08868") * x * (5 * x - I(".5"))
    print("coefficient loss upper estimate", loss)
    assert loss < I(".000569")


def compare(a, b, B, Q, demand):
    # H = Y / X <= B*(2 sqrt3 S/G0^2)+Q*(2 sqrt3 S/G0^2)^2
    s = [0, 1]
    g0 = add(demand, mul(F(17, 24), s, s))
    C = powers(g0, 2)
    X = mul(C, C)
    Y = add(mul(B, 2 * I(3).root().l, s, C), mul(12, Q, s, s))
    D = add(X, mul(-2, Y))
    poly = add(mul(36 * PI.l, X, add(X, mul(-1, Y))), mul(-1, powers(s, 3), D, D))
    # Certify each polynomial on its own partition.
    big = positive(bernstein(poly, a, b))
    small = positive(bernstein(D, a, b))
    assert small == len(D)
    # The lower-degree one needs no subdivision.
    print(
        "interval",
        a,
        b,
        "degree",
        len(poly) - 1,
        "positive coefficients",
        small,
        big,
    )
    return small + big


def main():
    s = SPHERE
    print("pi, sphere", PI, s)
    assert Z.l == Z.h == F("5.0393")
    assert I("4.8359") < s < I("4.836")
    K0 = s * (10 * PI / 9).root()
    a = ((6 * K0 / 16) ** 2).root(5)
    print("K0, a, 5a", K0, a, 5 * a)
    bridge()
    m = 5950
    count = 0
    z = Z.l
    r = [z, -1]
    for lo, hi, B, Q in [
        ("4.8359", "4.907", "1.007069", ".6894"),
        ("4.907", "4.910", "1.0065", ".6894"),
        ("4.910", "5.0393", "1", ".5742"),
    ]:
        for demand in (mul(110, r), mul(F(1, 6 * m), powers(add(mul(m, r), [z]), 2))):
            count += compare(F(lo), F(hi), F(B), F(Q), demand)
    print("number of positive coefficients", count)
    y = Z + I(".05")
    assert y < 4 * s / 3
    cost = (2 * I(3).root()).root() * (s + 3 * (y - s) / 2) / (y - s).root() - 17 * y**2 / 24
    print("cost lower at Z+.05", cost)
    assert cost > I(".94") and y**2 / I(".30") < 110
    # Failure at one more unit of the quadratic demand parameter.
    u = I("4.90036")
    gamma = 36 * PI / u**3
    v = (4 - gamma - (gamma * (8 + gamma)).root()) / 8
    B = I("1.007069")
    p = 2 * v / (B + (B**2 + 4 * I(".6894") * v).root())
    required = (2 * I(3).root() * u / p).root() - 17 * u**2 / 24
    for j in (m, m + 1):
        gap = required - (Z + j * (Z - u)) ** 2 / (6 * j)
        print("first branch at 4.90036, m and gap", j, gap)
        if j == m:
            gap.inside(".00125", ".00126")
        else:
            gap.inside("-.00196", "-.00195")
    print("PASS: n must be at least 5952")


if __name__ == "__main__":
    main()
