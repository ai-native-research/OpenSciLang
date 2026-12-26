"""Alternative box check in (u,r,d), with r<=d<=1. Only verifies mixed.md.
Run python3 -IBS cross.py. Python >=3.9, standard library.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0.
"""

from collections import Counter
from fractions import Fraction as F
from math import isqrt

S = 1 << 40
eps = F(1, S)
pl = F("3.1415926535897")
q = F(143, 100)
z = F("5.1326")
T = F(1, 46)
c, h = F(46, 100), F(91, 100)
k = F(9, 10)
C, D, e = map(F, (".0747513", ".0012976", ".44"))
intercept = 1 + 3 * C / (2 * e) + 2 * D / e**2
slope = C / (2 * e**3) + D / e**4


def low(x):
    return F(x.numerator * S // x.denominator, S)


def high(x):
    return -low(-x)


def sq(x):
    return F(isqrt(x.numerator * S * S // x.denominator), S)


def cb(x):
    n = x.numerator * S**3 // x.denominator
    a = 0
    for i in range(42, -1, -1):
        if (a + (1 << i)) ** 3 <= n:
            a += 1 << i
    if not (a**3 <= n < (a + 1) ** 3):
        raise ValueError()
    return F(a, S)


def verify(x, y, l, r, a, b):
    if r * r * y**3 < 36 * pl or b < l:
        return "empty"
    a = max(a, l)
    r = min(r, b)
    if r * r * y**3 < 36 * pl:
        return "empty"
    # d=s/X, direct subdivision. m0 by rational bisection of the area condition.
    X = low(x * T / 3)
    Y = high(y * T / 3)
    A = high(y * (1 - a * X) ** 2)
    rho = low((1 - b * Y) ** 2)
    fee = high(1 + 2 * k * r * Y + (k * Y) ** 2 + q * (z / x - 1))
    # Find a test m with phi(A*m^2) >= fee/rho, hence below the actual m0.
    H = high(fee / rho)
    if H >= intercept:
        return None
    if H <= 1:
        return "fee"
    # Integer-only bisection: on the curved branch test C^2*W >= ((H-1)W-D)_+^2.
    n0 = intercept - H
    n1 = H - 1
    den = A.denominator * (1 << 32)
    num = A.numerator
    v = e * e
    n2 = n0 / slope
    u1 = n1.numerator * D.denominator
    u2 = D.numerator * den * n1.denominator
    u3 = C.numerator**2 * den * (n1.denominator * D.denominator) ** 2
    u4 = C.denominator**2
    j = 0
    for i in range(16, -1, -1):
        p = j + (1 << i)
        if p > 65536:
            continue
        W = p * p * num
        if W * v.denominator <= v.numerator * den:
            ok = W * n2.denominator <= n2.numerator * den
        else:
            ok = max(0, u1 * W - u2) ** 2 * u4 <= u3 * W
        if ok:
            j = p
    m = F(j, 65536)
    val = A * m * m
    if val <= v:
        if intercept - val * slope < H:
            raise ArithmeticError("tangent")
    elif max(0, (H - 1) * val - D) ** 2 > C * C * val:
        raise ArithmeticError("curve")
    if m == 1:
        return "fee"
    # Independent crude bounds without monotonicity of the quotient.
    gamma = low(36 * pl / y**3)
    V = low(1 - 3 * Y + 3 * l * X * X - r * r * Y**3)
    area = high((1 - a * X) ** 2)
    if min(V, rho, area, gamma) <= 0:
        raise ArithmeticError("positivity")
    G = low(gamma * V * V / area**3)

    def cap(t):
        return 1 - 3 * t * t / 4 + t**3 * m / 4

    f = 1 - c * m
    if G * cap(c) > f**3:
        return "volume"
    # Bound M_t using S/S0>=sqrt(rho), S/S0<=1-lX.
    loss = (r * r - gamma) * ((1 - l * X) ** 2 - rho)
    if loss < 0:
        raise ArithmeticError("negative loss")
    R = low(V * (l * (1 - b * Y) - sq(loss) - eps) / (area * area))
    if R <= 0 or R * R <= G:
        return None
    if R > 1:
        return "r"
    W = min(F(1), high(f**3 / G))
    alpha = low((cb(W) ** 2 * cb(cap(c * h)) - h * W) / (1 - h))
    if alpha > 1:
        return "area"
    if alpha <= 0 or 3 * R * R * alpha < G * (1 + 2 * alpha):
        return None
    U = f + sq((1 - R) * (f * f - sq(G * cap(c) * f))) + eps
    L = sq(R * R * (1 + 2 * alpha) / 3) - sq((R * R - G) * (1 - alpha) / 3) - eps
    if U < L:
        return "mixed"
    return None


if __name__ == "__main__":

    def atan_partial(n, length):
        return sum(F((-1) ** i, (2 * i + 1) * n ** (2 * i + 1)) for i in range(length))

    if not (F("4.83") ** 3 < 36 * pl and F(".72") ** 2 * 6**3 < 36 * pl):
        raise ArithmeticError("box")
    if not pl < 16 * atan_partial(5, 12) - 4 * atan_partial(239, 5):
        raise ArithmeticError("pi")
    stack = [((F("4.83"), F(6), F(".72"), F(1), F(".72"), F(1)), 0)]
    counts = Counter()
    deep = 0
    while stack:
        box, level = stack.pop()
        tag = verify(*box)
        if tag:
            counts[tag] += 1
            deep = max(level, deep)
            continue
        if level > 50:
            raise ValueError(box)
        size = [(box[2 * i + 1] - box[2 * i]) * mult for i, mult in enumerate((5, 1, F(4, 10)))]
        j = 2 * size.index(max(size))
        center = (box[j] + box[j + 1]) / 2
        stack.append((box[:j] + (center,) + box[j + 1 :], level + 1))
        stack.append((box[: j + 1] + (center,) + box[j + 2 :], level + 1))
    print("cross-check", counts, "depth", deep)
