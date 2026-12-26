"""Small outward rational intervals. No binary floating point in comparisons.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Keep assertions enabled")
SCALE = 10**40


def root_floor(x, n):
    """Floor of SCALE*x**(1/n), with integer recheck."""
    assert x >= 0 and n >= 1
    v = x.numerator * SCALE**n // x.denominator
    low, high = 0, 1 << (1 + v.bit_length() // n)
    while high - low > 1:
        m = (low + high) // 2
        if m**n <= v:
            low = m
        else:
            high = m
    assert low**n <= v < (low + 1) ** n
    return low


def grid(x):
    return F((x * SCALE).__floor__(), SCALE)


class I:
    """Two outward endpoints on a 40-place decimal grid."""

    def __init__(self, a, b=None):
        if b is None:
            b = a
        assert not isinstance(a, float) and not isinstance(b, float)
        a, b = F(a), F(b)
        assert a <= b
        self.l = grid(a)
        self.h = -grid(-b)

    def __add__(self, y):
        y = as_i(y)
        return I(self.l + y.l, self.h + y.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, y):
        return self + (-as_i(y))

    def __rsub__(self, y):
        return as_i(y) - self

    def __mul__(self, y):
        y = as_i(y)
        v = (self.l * y.l, self.l * y.h, self.h * y.l, self.h * y.h)
        return I(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = as_i(y)
        assert y.l * y.h > 0
        return self * I(1 / y.h, 1 / y.l)

    def __rtruediv__(self, y):
        return as_i(y) / self

    def __pow__(self, n):
        assert type(n) is int and n >= 0
        if n == 0:
            return I(1)
        v = [self.l**n, self.h**n]
        if self.l <= 0 <= self.h:
            v.append(0)
        return I(min(v), max(v))

    def root(self, n=2):
        return I(F(root_floor(self.l, n), SCALE), F(root_floor(self.h, n) + 1, SCALE))

    def __lt__(self, y):
        return self.h < as_i(y).l

    def __gt__(self, y):
        return as_i(y).h < self.l

    def inside(self, low, high):
        assert F(low) < self.l <= self.h < F(high), (self, low, high)

    def __repr__(self):
        def decimal(n):
            q, r = divmod(abs(n), 10**16)
            return ("-" if n < 0 else "") + f"{q}.{r:016d}"

        a = (self.l * 10**16).__floor__()
        b = (self.h * 10**16).__ceil__()
        return f"[{decimal(a)}, {decimal(b)}]"


def as_i(x):
    return x if isinstance(x, I) else I(x)


def atan(x):
    """The alternating series and the next term on [0,1/2]."""
    x = as_i(x)
    assert 0 <= x.l <= x.h <= F(1, 2)
    z = -(x**2)
    t = I(0)
    for i in reversed(range(70)):
        t = t * z + F(1, 2 * i + 1)
    s = x * t
    return s + I(0, (x**141).h / 141)


PI = 16 * atan(I(1) / 5) - 4 * atan(I(1) / 239)
SPHERE = (36 * PI).root(3)
Z = I("5.0393")
PI.inside("3.1415926535897932384626433832795028", "3.1415926535897932384626433832795029")
