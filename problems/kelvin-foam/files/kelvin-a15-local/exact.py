"""Exact cubic field and dyadic intervals for the flat A15 certificate.
Original attachment by dainuofei, CC BY 4.0. Python 3.9+ standard library.
"""

from functools import lru_cache
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Enable assertions (no -O or PYTHONOPTIMIZE)")

BITS = 224
U = 1 << BITS


class I:
    """Closed [lo/U, hi/U], exact integers, rounding outward."""

    __slots__ = ("hi", "lo")

    def __init__(self, lo, hi=None):
        if hi is None:
            lo = hi = lo * U
        assert type(lo) is int and type(hi) is int and lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        if type(other) is int:
            return I(self.lo + other * U, self.hi + other * U)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.lo * other, self.hi * other
            return I(min(a, b), max(a, b))
        a, b = self.lo, self.hi
        x, y = other.lo, other.hi
        p = (a * x, a * y, b * x, b * y)
        return I(min(p) // U, -((-max(p)) // U))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo * self.hi > 0
        return I(U * U // self.hi, -((-U * U) // self.lo))

    def __truediv__(self, other):
        if type(other) is int:
            if other < 0:
                return (-self) / (-other)
            return I(self.lo // other, -((-self.hi) // other))
        return self * other.inv()

    def __rtruediv__(self, other):
        return self.inv() * other

    def digits(self, n):
        """Common prefix after rounding both endpoints down, for display only."""
        a, b = self.lo * 10**n // U, self.hi * 10**n // U
        if a != b:
            return f"[{a},{b + 1}]*10^-{n}"
        z = str(abs(a)).zfill(n + 1)
        return ("-" if a < 0 else "") + z[:-n] + "." + z[-n:]


def sqrt_int(n):
    a = isqrt(n * U * U)
    return I(a, a + int(a * a != n * U * U))


def cube_root_two():
    a, b = U, 2 * U
    while b > a + 1:
        t = (a + b) // 2
        if t**3 < 2 * U**3:
            a = t
        else:
            b = t
    assert a**3 < 2 * U**3 < b**3
    return I(a, b)


CI = cube_root_two()


class K:
    """(a + b*c + z*c^2) / d, c^3 = 2, unique reduced representation."""

    __slots__ = ("a", "b", "d", "z")

    def __init__(self, a=0, b=0, z=0, d=1):
        assert d != 0
        g = gcd(a, b, z, d) * (1 if d > 0 else -1)
        self.a, self.b, self.z, self.d = a // g, b // g, z // g, d // g

    def data(self):
        return self.a, self.b, self.z, self.d

    def __repr__(self):
        return "K" + str(self.data())

    def __bool__(self):
        return bool(self.a or self.b or self.z)

    def __hash__(self):
        if not self.b and not self.z and self.d == 1:
            return hash(self.a)
        return hash(self.data())

    def __eq__(self, other):
        if type(other) is int:
            return not self.b and not self.z and self.d == 1 and self.a == other
        return isinstance(other, K) and self.data() == other.data()

    def __neg__(self):
        return K(-self.a, -self.b, -self.z, self.d)

    def __add__(self, other):
        a, b, z, d = self.data()
        if type(other) is int:
            return K(a + other * d, b, z, d)
        x, y, w, h = other.data()
        return K(a * h + x * d, b * h + y * d, z * h + w * d, d * h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        a, b, z, d = self.data()
        if type(other) is int:
            return K(a * other, b * other, z * other, d)
        x, y, w, h = other.data()
        return K(
            a * x + 2 * (b * w + z * y), a * y + b * x + 2 * z * w, a * w + b * y + z * x, d * h
        )

    __rmul__ = __mul__

    def inv(self):
        a, b, z, d = self.data()
        x, y, w = a * a - 2 * b * z, 2 * z * z - a * b, b * b - a * z
        q = K(d * x, d * y, d * w, a * x + 2 * (b * w + z * y))
        assert self * q == 1
        return q

    def __truediv__(self, other):
        if type(other) is int:
            return K(self.a, self.b, self.z, self.d * other)
        return self * other.inv()

    def __rtruediv__(self, other):
        return self.inv() * other

    @lru_cache(maxsize=8192)  # noqa: B019 - bounded cache of immutable field values
    def box(self):
        return (self.a + CI * (self.b + CI * self.z)) / self.d

    def sign(self):
        if not self:
            return 0
        a = self.box()
        assert a.lo > 0 or a.hi < 0, "increase BITS"
        return 1 if a.lo > 0 else -1


c = K(0, 1)


def solve(a, b):
    """Gauss-Jordan over K for a square system and several right sides."""
    n = len(a)
    m = [list(row) + list(rhs) for row, rhs in zip(a, b)]
    for j in range(n):
        i = next(i for i in range(j, n) if m[i][j])
        m[j], m[i] = m[i], m[j]
        p = m[j][j].inv()
        m[j] = [x * p for x in m[j]]
        for i in range(n):
            if i != j and m[i][j]:
                t = m[i][j]
                m[i] = [x - t * y for x, y in zip(m[i], m[j])]
    return [row[n:] for row in m]


def positive(a, label, verbose=True):
    """Interval Schur complements, unpivoted, lower triangle. Input unchanged."""
    n = len(a)
    b = [row[: i + 1] for i, row in enumerate(a)]
    margins = []
    for k in range(n):
        h = b[k][k]
        assert h.lo > 0, (label, k, h.digits(10))
        margins.append(h.lo)
        inv = h.inv()
        for i in range(k + 1, n):
            w = b[i][k] * inv
            for j in range(k + 1, i + 1):
                b[i][j] = b[i][j] - w * b[j][k]
    lower = min(margins) * 10**8 // U
    if verbose:
        print(f"{label}: {n} pivots, all >= {lower} * 1e-8")
    return lower
