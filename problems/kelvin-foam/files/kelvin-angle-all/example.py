"""Exact directions, intervals and separating estimates for example.md.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6). Python 3.9+, no packages.
"""

from collections import Counter
from fractions import Fraction as R
from functools import cmp_to_key
from itertools import combinations, product

from bounds import PI, I, Z, atan


class Q:
    """a+b*sqrt(5). Only exact rational arithmetic."""

    def __init__(self, a, b=0):
        self.a = R(a)
        self.b = R(b)

    def __add__(self, v):
        v = q(v)
        return Q(self.a + v.a, self.b + v.b)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.a, -self.b)

    def __sub__(self, v):
        return self + -q(v)

    def __rsub__(self, v):
        return q(v) - self

    def __mul__(self, v):
        v = q(v)
        return Q(self.a * v.a + 5 * self.b * v.b, self.a * v.b + self.b * v.a)

    __rmul__ = __mul__

    def __eq__(self, v):
        return self.key() == q(v).key()

    def key(self):
        return self.a, self.b

    def sign(self):
        a, b = self.a, self.b
        if not a and not b:
            return 0
        if a * a > 5 * b * b:
            return 1 if a > 0 else -1
        assert a * a < 5 * b * b
        return 1 if b > 0 else -1

    def __abs__(self):
        return self * self.sign()


def q(v):
    return v if isinstance(v, Q) else Q(v)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def det(x, y, z):
    return sum(x[i] * (y[(i + 1) % 3] * z[i - 1] - y[i - 1] * z[(i + 1) % 3]) for i in range(3))


def projection(v, others):
    """Order 18 signed rays modulo 2 pi by half-plane, then determinant."""
    rays = [tuple(s * x for x in u) for u in others for s in (1, -1)]
    start = rays[0]

    def inner(x, y):
        return 3 * dot(x, y) - dot(v, x) * dot(v, y)

    def half(x):
        sign = det(v, start, x).sign()
        if sign:
            return int(sign < 0)
        return int(inner(start, x).sign() < 0)

    def cmp(x, y):
        h = half(x) - half(y)
        return h if h else -det(v, x, y).sign()

    order = sorted(rays, key=cmp_to_key(cmp))
    assert all(cmp(x, y) < 0 for x, y in combinations(order, 2))
    gaps = []
    for x, y in zip(order, order[1:] + order[:1]):
        # Strictly between 0 and pi/2.
        assert det(v, x, y).sign() == 1 and inner(x, y).sign() == 1
        top = inner(x, y) * inner(x, y)
        bottom = inner(x, x) * inner(y, y)
        choices = [
            d
            for d, c in (("a", Q(7, 3) * R(1, 16)), ("b", Q(23, 3) * R(1, 32)))
            if top == c * bottom
        ]
        assert len(choices) == 1
        gaps.append(choices[0])
    assert Counter(gaps) == {"a": 12, "b": 6}
    return "".join(gaps)


def exact_geometry():
    phi = Q(1, 1) * R(1, 2)
    axes = [tuple(map(q, (1, u, v))) for u, v in product((1, -1), repeat=2)]
    for sign in (1, -1):
        x = (Q(0), phi - 1, sign * phi)
        axes.extend(x[i:] + x[:i] for i in range(3))
    assert len(axes) == 10 and all(dot(x, x) == 3 for x in axes)
    vols = [abs(det(*triple)) for triple in combinations(axes, 3)]
    assert len(vols) == 120 and all(x.sign() == 1 for x in vols)
    assert sum(vols) == Q(140, 80)
    scalar = Counter(abs(dot(x, y)).key() for x, y in combinations(axes, 2))
    assert scalar == {(1, 0): 30, (0, 1): 15}
    print("Volume 140+80 sqrt(5), area 60+120 sqrt(2), 90 faces")
    for i, x in enumerate(axes):
        print("projection", i, projection(x, axes[:i] + axes[i + 1 :]))


def solve():
    rt = I(5).root()
    scale = (140 + 80 * rt).root(3)
    S = (60 + 120 * I(2).root()) / scale**2
    l = I(3).root() / scale
    ca = ((7 + 3 * rt) / 16).root()
    cb = (1 + 3 * rt) / 8
    sa = (1 - ca**2).root()
    sb = (1 - cb**2).root()
    a, b = atan(sa / ca), atan(sb / cb)
    assert 0 < b < a < PI / 8
    # 12a+6b=2pi by the exact circular enumeration, not this enclosure.
    assert (2 * a + b - PI / 3).l <= 0 <= (2 * a + b - PI / 3).h
    C, D, E, F = 2 * a, a + b, (PI + b) / 2, 2 * b
    tc = ca / sa
    td = (1 + ca * cb - sa * sb) / (sa * cb + ca * sb)
    half = ((1 - cb) / 2).root()
    te = ((1 - half) / (1 + half)).root()
    tf = cb / sb
    p2 = 4 * (tc + td + te)
    p = p2.root()
    print("a,b", a, b)
    print("S,l,p", S, l, p)
    p.inside("4.99705", "4.99706")
    r = Z - S
    assert 0 < r < I(".118") and Z / r < 18108
    assert l > I(".25352")
    for N, lo, hi in [
        (18107, "5.0393018487", "5.0393018488"),
        (18108, "5.0392985988", "5.0392985989"),
    ]:
        H = 40 * N * l
        average = (N * S + p * H.root() + 2 / H) / (N + 1)
        print("N, height, mean", N, H, average)
        average.inside(lo, hi)
        assert average > Z if N == 18107 else average < Z

    k = 18 / p2
    K = k / 4
    x = (3 + k * tc - k * td) / 3
    y = 3 - 2 * x
    eps = 2 * x - k * tc
    t = (PI - b) / 2
    c = k / (1 + half)

    def line(u):
        return y / 2 + c * (u - t)

    print("k,K,x,y,epsilon", k, K, x, y, eps)
    print("t,c,rim", t, c, line(PI / 2))
    x.inside(".885", ".886")
    y.inside("1.229", "1.230")
    eps.inside(".0071", ".0072")
    k.inside(".7208", ".7209")
    c.inside(".635", ".636")
    line(PI / 2).inside("0", ".702")
    for u, z in [(C, 2 * x), (D, x + y), (F, 2 * y)]:
        assert z > 0 and z > line(PI - u)
    assert 2 * y < k * tf - 2 * eps
    assert 0 < F < D < C < PI / 3 and 2 * D > 1 and k / 2 > 2 * eps
    assert C < PI / 2 < E < PI - a < PI - b
    assert y + c * (b - a) > x and y + 2 * c * (PI - a - t) > 2 * y
    assert y / 2 + c * (PI - t) > 0
    for v in [x + y - k * td - eps, k * te - y / 2 - 2 * eps]:
        assert v.l <= 0 <= v.h
    # Signs and arithmetic in section 4.
    assert 3 * (2 * PI).root(3) - Z > I(".49")
    assert K < I(".181") and I(".702") ** 2 / (4 * (I(".702") - K)) < I(".24")
    assert 4 * PI / (PI - 2 * a) < I("5.32")
    assert 2 * Z + Z**2 / I(".49") < 63
    assert 180 * l / I(".24") / I(".118") - 63 > 1548
    assert I(1548) / I(".118") > 13000
    assert I(".118") * 18107 - 1548 < 600 and I(".118") * 18107 + Z < 2143
    assert 180 * l * 13000 / I("5.32") - 33150 > 78000
    assert I(".702") * 2143 * 2 / 78000 < I(".04")
    assert 2 * K * (1548 + Z) > I(".24") * 663
    for n in (13000, 18107, 18108):
        margin = 180 * l * n - K * (r * n + Z) ** 2
        print("N, lower comparison margin", n, margin)
        assert margin > 25 if n < 18108 else margin < 0
    print("PASS: first crossing in the stated family at 18108 + 1 cells")


if __name__ == "__main__":
    exact_geometry()
    solve()
