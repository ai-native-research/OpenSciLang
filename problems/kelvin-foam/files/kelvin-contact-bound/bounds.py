"""Rational checks for transport.md and mixed.md, Python 3.9+, standard library only.

dainuofei, OpenAI Codex (GPT-6), CC BY 4.0.
https://creativecommons.org/licenses/by/4.0/
Run python3 -I -B -S bounds.py. Checks scalars only.
"""

from collections import Counter
from fractions import Fraction as F
from math import factorial, isqrt


def need(c):
    if not c:
        raise ArithmeticError("failed")


def pi_bounds():
    def pair(x):
        lo = sum(F((-1) ** j, (2 * j + 1) * x ** (2 * j + 1)) for j in range(26))
        return lo, lo + F(1, 53 * x**53)

    a, b = pair(2)
    c, d = pair(3)
    pl, ph = F("3.14159265358979"), F("3.14159265358980")
    need(pl < 4 * (a + c) < 4 * (b + d) < ph)
    return pl, ph


pl, ph = pi_bounds()
scale = 10**12
step = F(1, scale)


def down(x):
    return F(x.numerator * scale // x.denominator, scale)


def up(x):
    return -down(-x)


def root(x):
    n = isqrt(x.numerator * scale**2 // x.denominator)
    need(n**2 * x.denominator <= x.numerator * scale**2 < (n + 1) ** 2 * x.denominator)
    return F(n, scale)


def cubert(x):
    m = x.numerator * scale**3 // x.denominator
    n = 1 << ((m.bit_length() + 2) // 3)
    while n**3 > m:
        n = (2 * n + m // n**2) // 3
    need(n**3 <= m < (n + 1) ** 3)
    return F(n, scale)


t = F(1, 46)
k, h, b, q, chi = map(F, (".9", ".97", ".874", "1.43", "1.27"))
lam, mu = map(F, (".46", ".91"))
d0, C, D = map(F, (".44", ".0747513", ".0012976"))
high = 1 + 3 * C / (2 * d0) + 2 * D / d0**2
slope = C / (2 * d0**3) + D / d0**4
switch = 1 + C / d0 + D / d0**2
need(0 < D < b * pl * t * t and C**2 < 4 * h * h * t * t * pl and high < chi)
need(0 < lam < 1 and 0 < mu < 1 and (F(2, 3) / mu) ** 3 < 1 - 3 * lam**2 / 4)
need(1 < switch < high and slope > 0)


def strips():
    # Equation (7) and strip length, transport.md.
    angle = F(".45102")
    need(sum((-1) ** i * angle ** (2 * i) / factorial(2 * i) for i in range(6)) > k)
    need(1 - root(1 - k * k) - step + k * angle > h)
    count, covered = 0, F(0)
    stack = [(k / 2, F(1), 0)]
    while stack:
        l, r, n = stack.pop()
        d = max(0, root(1 - (k - l) ** 2) - root(1 - l * l) - step)
        if 2 * k * k * (1 - r) + 2 * k * root(1 - r * r) * d + l * d * d >= b:
            covered += r - l
            count += 1
        else:
            need(n < 28)
            mid = (l + r) / 2
            stack.extend(((l, mid, n + 1), (mid, r, n + 1)))
    need(covered == 1 - k / 2)
    print("vertex bound", b, "intervals", count, flush=True)


def mixed(g, lo, m):
    # m lower bound on patch concentration, lo <= eroded normalized curvature.
    f = up(1 - lam * m)
    w = down(1 - 3 * lam**2 / 4 + lam**3 * m / 4)
    need(0 < g <= 1 and 0 < lo <= 1 and 0 <= m < 1 and f**3 >= g * w)
    if lo**2 <= g:
        return None
    top = min(F(1), up(f**3 / g))
    wm = down(1 - 3 * (mu * lam) ** 2 / 4 + (mu * lam) ** 3 * m / 4)
    alpha = down((cubert(top * top * wm) - mu * top) / (1 - mu))
    if alpha > 1:
        return "area"
    # One test makes the lower function increasing in the actual curvature
    # and decreasing in xi throughout its interval.
    if alpha <= 0 or 3 * alpha * lo * lo < g * (1 + 2 * alpha):
        return None
    gap = lo * root((1 + 2 * alpha) / 3) - root((1 - alpha) * (lo * lo - g) / 3) - step - f
    if gap <= 0:
        return None
    v = (1 - lo) * f * f - gap * gap
    if v < 0 or v * v < (1 - lo) ** 2 * g * w * f:
        return "mixed"
    return None


def exclude(x, y, l, R, p, P, z):
    # u in [x,y], r in [l,R], beta in [p,P]. Upper X, lower/upper d.
    g0 = down(36 * pl / y**3)
    if R * R < g0:
        return "curvature"
    X = t * y / 3
    dl = l + (1 - l) * p
    dr = R + (1 - R) * P
    w0 = 1 - X * dr
    w1 = 1 - t * x * dl / 3
    need(0 < w0 <= w1 <= 1 and q * (1 - z / x) < 1)
    H = up((1 + 2 * k * X * R + k * k * X * X - q * (1 - z / x)) / w0**2)
    if H <= 1:
        return "density"
    if H >= high:
        return None
    if H >= switch:
        eff = down((high - H) / slope)
    else:
        eff = down(((C + root(C * C + 4 * D * (H - 1))) / (2 * (H - 1))) ** 2)
    # Rational witness phi(eff) >= H guarantees the inverse is rounded down.
    if eff <= d0 * d0:
        need(eff >= 0 and high - slope * eff >= H)
    else:
        need(max(0, (H - 1) * eff - D) ** 2 <= C * C * eff)
    m = root(eff / (y * w1 * w1))
    if m >= 1:
        return "weight"
    # Lower bound for (v_t/v)/(A_t/A)^(3/2).
    tau = down((1 - 3 * X + 3 * l * X**2 - l * l * X**3) / (1 - X * dl) ** 3)
    g = down(g0 * tau * tau)
    if g > 1:
        return "isoperimetry"
    f = up(1 - lam * m)
    w = down(1 - 3 * lam**2 / 4 + lam**3 * m / 4)
    if f**3 < g * w:
        return "caps"
    # (1-rX)/sqrt(A_t/A) <= 1+ X*(1-l)*P/w0
    a = up(X * (1 - l) * P / w0)
    lo = down(tau * (l - root((R * R - g0) * a * (2 + a)) - step))
    if lo <= 0:
        return None
    if lo > 1:
        return "curvature"
    return mixed(g, lo, m)


def cover(z, ratio=5, power=80):
    # Robust finite families with gaps (transport.md, Secs. 2 to 6).
    E = F(1, 1600)
    K = k + F(2, 40)
    X = 2 * t
    need(9 * (1 + E) ** 2 < 12 and 4 * ((1 + E) ** 2 - 1) < 1)
    need(2 + 5 * E <= 4 and K < 1)
    need(C / d0**2 + 2 * D / d0**3 < F(".42"))
    need(4 * X * (1 + X) + (1 + X) ** 2 / 40 < F(".21") and F(".21") * 6 <= q)
    need(chi / q == F(127, 143) and 2 * chi / (q * t) < 82)
    need((12 * F(".42")) ** 2 < 52**2 * (q * lam) ** 2 * t)
    need(1 - 8 * t > F(2, 3) ** 3)
    need(q * z / 8**3 > (1 - (1 + E) * K * K) * t * t / 9)
    need(1 - 3 * (2 * t) > 0 and 2 * t < 1)
    for u in (6, 8):
        need((1 + E) * (1 + K * u * t / 3) ** 2 - (1 - u * t / 3) ** 2 <= q * (1 - z / u))
    for u in (8, 1 / t):
        need(chi - 1 + t * u <= q * (1 - z / u))
    need(F("4.83") ** 3 < 36 * pl and F(".72") ** 2 < 36 * pl / 6**3)
    start = (F("4.83"), F(6), F(".72"), F(1), F(0), F(1))
    stack = [(start, 0)]
    cnt = Counter()
    depth = 0
    volume = F(0)
    while stack:
        box, n = stack.pop()
        x, y, l, R, p, P = box
        tag = exclude(*box, z)
        if tag is not None:
            cnt[tag] += 1
            depth = max(depth, n)
            volume += (y - x) * (R - l) * (P - p)
            continue
        if n >= 58:
            raise ArithmeticError(("unresolved", box))
        widths = (ratio * (y - x), R - l, (P - p) / power)
        i = 2 * widths.index(max(widths))
        center = (box[i] + box[i + 1]) / 2
        stack.extend(
            (
                (box[: i + 1] + (center,) + box[i + 2 :], n + 1),
                (box[:i] + (center,) + box[i + 1 :], n + 1),
            )
        )
    need(volume == (6 - start[0]) * (1 - start[2]))
    print(
        "z",
        z,
        "leaves",
        sum(cnt.values()),
        "depth",
        depth,
        "counts",
        sorted(cnt.items()),
        flush=True,
    )


if __name__ == "__main__":
    strips()
    test = tuple(map(F, ("5.11", "5.11", ".98", ".98", ".25", ".25")))
    need(exclude(*test, F("5.1326")) == "mixed")
    need(exclude(*test, F("5.14")) is None)
    print("control: z=5.14 unresolved at (u,r,beta)=(5.11,0.98,0.25)", flush=True)
    cover(F("5.1326"))
