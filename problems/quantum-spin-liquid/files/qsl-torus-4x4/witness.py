"""Rational trial states, residuals and decimal enclosures. dainuofei, CC BY 4.0."""

from fractions import Fraction as F
from math import isqrt, lcm

import numpy as np
from sectors import Block

G = "0+/0+/+/+"
B = "0+/0+/-/+"
M = "2+/2+/+/-"
X = "0+/2+/0/-"


def sqrt_up(x, digits=45):
    assert x >= 0
    if not x:
        return F(0)
    den = 10**digits
    return F(isqrt(x.numerator * den**2 // x.denominator) + 1, den)


def fixed(z, digits):
    """Format a signed integer z scaled by 10**(-digits)."""
    q, r = divmod(abs(z), 10**digits)
    return ("-" if z < 0 else "") + str(q) + "." + str(r).zfill(digits)


def down(x, digits):
    return fixed(int(x * 10**digits // 1), digits)


def up(x, digits):
    return fixed(-int(-x * 10**digits // 1), digits)


def rounded(x, digits, radius=0):
    lo = round((x - radius) * 10**digits)
    hi = round((x + radius) * 10**digits)
    assert lo == hi, (down(x - radius, digits + 3), up(x + radius, digits + 3))
    return fixed(lo, digits)


def lift_int(block, r):
    """Return a short integer vector and its three exact images."""
    assert np.isfinite(r).all() and np.max(abs(r)) <= 2**54
    v = np.rint(r).astype(np.int64)
    return tuple(t.astype(object) for t in (v, block.h @ v, block.j @ v, block.spin @ v))


class Witness:
    """One rational ray in the unnormalised signed orbit coordinates."""

    def __init__(self, block: Block, data):
        self.block = block
        self.v, self.hv, self.jv, self.sv = data
        self.dv = block.d * self.v
        self.norm = self.dv @ self.v
        assert type(self.norm) is int and self.norm > 0
        self.h = F(self.dv @ self.hv, 4 * self.norm)
        self.j = F(self.dv @ self.jv, 4 * self.norm)
        self.spin = F(self.dv @ self.sv, self.norm)

    def ray(self, a, b, c=0):
        return a * self.h + b * self.j + c * self.spin

    def error(self, a, b, c=0):
        """Return (H-rho)v as an integer vector and a positive denominator."""
        a, b, c = F(a), F(b), F(c)
        rho = self.ray(a, b, c)
        m = lcm(a.denominator, b.denominator, c.denominator, rho.denominator)
        w = int(a * m) * self.hv + int(b * m) * self.jv
        w += int(4 * m * c) * self.sv - int(4 * m * rho) * self.v
        return w, 4 * m

    def variance(self, a, b, c=0):
        w, k = self.error(a, b, c)
        return F((self.block.d * w) @ w, self.norm * k**2)

    def identify(self, angle):
        # S^2 commutes with H. In a block with a simple isolated level,
        # the error in <S^2> is at most 72 sin^2(theta).
        ok = [s for s in range(9) if abs(self.spin - s * (s + 1)) <= 72 * angle**2]
        assert len(ok) == 1
        return ok[0]


def trial(block, a, b, vec=None, refine=True, c=0):
    """Use floats to propose an integer vector. Optionally correct it once."""
    if vec is None:
        vec = block.eigen(a, b, c=c)[1][:, 0]
    top = lift_int(block, vec * 2**54)
    first = Witness(block, top)
    if not refine:
        return first
    r, den = first.error(a, b, c)
    rhs = np.array([x / (den * 2**54) for x in r])
    A = (float(a) * block.h + float(b) * block.j) * 0.25
    if c:
        A += float(c) * block.spin
    A[np.diag_indices(block.n)] -= float(first.ray(a, b, c))
    A += np.outer(vec, vec * block.d)
    delta = np.linalg.solve(A, rhs)
    low = lift_int(block, -delta * (2.0**92))
    return Witness(block, tuple((hi << 38) + lo for hi, lo in zip(top, low)))
