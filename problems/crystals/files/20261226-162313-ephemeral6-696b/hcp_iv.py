"""Rigorous (mpmath interval) Ewald sums for the standard two-parameter HCP family.

Units: in-plane edge 1, layer spacing sqrt(x), so a point in layer k at in-plane
offset rho has squared distance s = p/3 + q*x with p = 3*rho^2 an integer, q = k^2.
S_m(x) = sum_{y != 0} s^-m,  A = S_3,  B = S_6,  P(x) = -A^2/(2B).
Only intended for 0.55 <= x <= 0.75.

Ewald split at z = alpha (Gamma(m) s^-m = int_0^inf z^(m-1) e^(-zs) dz):
  S_m = sum_{s<=R2} e^(-alpha s) T_{m-1}(alpha s) s^-m           (real part, exact groups)
      + tail_real                                                 (s > R2, bounded below)
      + [2 pi^1.5 alpha^(m-3/2) / (sqrt(3x) (m-3/2)) - alpha^m/m] / (m-1)!   (G = 0, origin)
      + NZ / (m-1)!                                               (G != 0, bounded below)
Derivatives in x act on s (ds/dx = q) and on the cell volume / G_z = pi l / sqrt(x).

Bounds used (derivations in the record):
 * real-space tail: e^(-y) T_n(y) is decreasing in y; |y|^-2m is subharmonic, so with
   balls of radius delta/2 around the points (delta = minimum distance),
   sum_{|y|>R} |y|^-2m <= 24 (R - delta/2)^(3-2m) / (delta^3 (2m-3)); and q <= s/x.
 * NZ: structure factor 1 + e^{i G.t} has modulus <= 2 and vanishes for G_par = 0, l odd;
   all other G != 0 have |G|^2 >= min(16 pi^2/3, 4 pi^2/x) >= 52.6 for x <= 0.75.
   int_0^alpha z^b e^(-C/z) dz <= alpha^(b+2) e^(-C/alpha) / C  (b >= -2);
   t^n e^(-0.1 t) <= (10 n / e)^n;  #{(h,k): h^2-hk+k^2 = N} <= 17 N  (N >= 1).
"""
import math
from fractions import Fraction
import numpy as np
from mpmath import iv

iv.prec = 120
ALPHA = Fraction(1, 8)
R2 = 400


def groups(R2=R2, xmin=Fraction(11, 20)):
    """Exact integer groups (p, k>=0, multiplicity); +-k merged; origin excluded.
    Complete for every x >= xmin: all points with p/3 + k^2 x <= R2."""
    out = {}
    R = math.sqrt(R2)
    imax = int(2 * R + 3)
    rng = np.arange(-imax, imax + 1, dtype=np.int64)
    I, J = np.meshgrid(rng, rng, indexing="ij")
    k = 0
    while Fraction(k * k) * xmin <= R2:
        e = k % 2
        u = 3 * I + e
        v = 3 * J + e
        num = u * u + u * v + v * v
        assert np.all(num % 3 == 0)
        p = num // 3
        lim = Fraction(R2) - Fraction(k * k) * xmin  # p/3 <= lim
        sel = p <= int(3 * lim)
        pv = p[sel]
        if k == 0:
            pv = pv[pv > 0]
        vals, cnt = np.unique(pv, return_counts=True)
        mult = 1 if k == 0 else 2
        for a, c in zip(vals.tolist(), cnt.tolist()):
            out[(a, k)] = out.get((a, k), 0) + mult * c
        k += 1
    return sorted((a, b, m) for (a, b), m in out.items())


def ivf(fr):
    fr = Fraction(fr)
    return iv.mpf(fr.numerator) / iv.mpf(fr.denominator)


class HCP:
    def __init__(self, R2=R2, alpha=ALPHA):
        self.R2 = R2
        self.alpha = Fraction(alpha)
        self.G = groups(R2)
        self.a = ivf(self.alpha)
        # x-independent factors e^(-alpha p / 3)
        ps = sorted({p for p, _, _ in self.G})
        self.ep = {p: iv.exp(-self.a * ivf(Fraction(p, 3))) for p in ps}
        self.p3 = {p: ivf(Fraction(p, 3)) for p in ps}
        self.pi = iv.pi

    @staticmethod
    def T(n, y):
        s = iv.mpf(1)
        t = iv.mpf(1)
        for i in range(1, n + 1):
            t = t * y / i
            s = s + t
        return s

    def nz_bound(self, x, m, j):
        """Bound on |d^j/dx^j NZ_m| (before division by (m-1)!), x in [0.55, 0.75]."""
        a = self.a
        xi = ivf(x)
        b = m - Fraction(5, 2)
        pi = self.pi
        gmin = ivf(Fraction(263, 5))  # min |G|^2 for contributing G (x <= 0.75)
        # S01 >= sum over all G of e^(-0.1 |G|^2): product of l-sum and N-sum bounds
        kap = ivf(Fraction(1, 10)) * pi ** 2 / ivf(Fraction(3, 4))   # 0.1*pi^2/x >= this
        lam = ivf(Fraction(1, 10)) * 16 * pi ** 2 / 3
        lsum = 1 + 2 / (iv.exp(kap) - 1)
        nsum = 1 + 17 * iv.exp(lam) / (iv.exp(lam) - 1) ** 2
        S01 = lsum * nsum
        # per G: int bound with C = |G|^2/4 and exponent factor theta = 0.9 for j>0
        # |I| <= alpha^(b+2) e^(-C/alpha)/C ; |I'|,|I''| use 0.9C.
        ab2 = iv.exp(ivf(b + 2) * iv.log(a))
        # sum_G e^(-0.9 C/alpha)/(0.9 C): C/alpha = 2|G|^2
        #   e^(-1.8|G|^2) / (0.225|G|^2) <= e^(-1.7 gmin) / (0.225 gmin) * e^(-0.1|G|^2)
        SG9 = iv.exp(-ivf(Fraction(17, 10)) * gmin) / (ivf(Fraction(9, 40)) * gmin) * S01
        SG0 = iv.exp(-ivf(Fraction(19, 10)) * gmin) / (ivf(Fraction(1, 4)) * gmin) * S01
        I0 = ab2 * SG0 if j == 0 else ab2 * SG9  # with SG9 >= SG0 used for j>0 parts
        I0full = ab2 * SG9
        I1 = (10 / iv.e) / xi * ab2 * SG9
        I2 = ((20 / iv.e) ** 2 + 2 * 10 / iv.e) / xi ** 2 * ab2 * SG9
        pref = 2 * pi ** 1.5 / iv.sqrt(3)
        if j == 0:
            F = xi ** (-0.5) * I0
        elif j == 1:
            F = 0.5 * xi ** (-1.5) * I0full + xi ** (-0.5) * I1
        else:
            F = 0.75 * xi ** (-2.5) * I0full + xi ** (-1.5) * I1 + xi ** (-0.5) * I2
        return pref * F

    def sums(self, x, deriv=0):
        """Interval enclosures of S_m^{(j)}(x), m in (3,6), j <= deriv. x a Fraction."""
        x = Fraction(x)
        assert Fraction(11, 20) <= x <= Fraction(3, 4)
        xi = ivf(x)
        a = self.a
        acc = {(m, j): iv.mpf(0) for m in (3, 6) for j in range(deriv + 1)}
        ek = {}
        for p, k, mult in self.G:
            if Fraction(p, 3) + k * k * x > self.R2:
                continue
            q = k * k
            if k not in ek:
                ek[k] = iv.exp(-a * q * xi)
            s = self.p3[p] + q * xi
            E = self.ep[p] * ek[k]
            y = a * s
            inv = 1 / s
            Ts = [self.T(n, y) for n in range(2, 8)]  # T_2..T_7
            for m in (3, 6):
                sm = inv ** m
                acc[(m, 0)] += mult * E * Ts[m - 1 - 2] * sm
                if deriv >= 1:
                    acc[(m, 1)] -= mult * q * m * E * Ts[m - 2] * sm * inv
                if deriv >= 2:
                    acc[(m, 2)] += mult * q * q * m * (m + 1) * E * Ts[m + 1 - 2] * sm * inv * inv
        out = {}
        R = iv.sqrt(iv.mpf(self.R2))
        d2 = min(Fraction(1), Fraction(1, 3) + x, 4 * x)
        delta = iv.sqrt(ivf(d2))
        yR = a * self.R2
        for m in (3, 6):
            fac = math.factorial(m - 1)
            Km = 2 * self.pi ** 1.5 * a ** (m - 1.5) / (iv.sqrt(3) * (m - 1.5))
            g = [Km * xi ** (-0.5) - a ** m / m,
                 -0.5 * Km * xi ** (-1.5),
                 0.75 * Km * xi ** (-2.5)]
            tailbase = 24 * (R - delta / 2) ** (3 - 2 * m) / (delta ** 3 * (2 * m - 3))
            for j in range(deriv + 1):
                coef = [1, m, m * (m + 1)][j]
                tail = coef * xi ** (-j) * iv.exp(-yR) * self.T(m + j - 1, yR) * tailbase
                nz = self.nz_bound(x, m, j) / fac
                val = acc[(m, j)] + g[j] / fac
                sgn_tail = iv.mpf([0, 1]) * tail * (1 if j % 2 == 0 else -1)
                out[(m, j)] = val + sgn_tail + iv.mpf([-1, 1]) * nz
        return out

    def P(self, x):
        o = self.sums(x, 0)
        A, B = o[(3, 0)], o[(6, 0)]
        return -A * A / (2 * B)


def mid(v):
    return (v.a + v.b) / 2


if __name__ == "__main__":
    import time
    H = HCP()
    print("groups", len(H.G))
    t = time.time()
    for x in (Fraction(3, 5), Fraction(2, 3), Fraction(73, 100)):
        v = H.P(x)
        print(x, iv.nstr(v, 30), "width", iv.nstr(v.b - v.a, 3))
    print("time", time.time() - t)
    o = H.sums(Fraction(2, 3), 2)
    for k in sorted(o):
        print(k, iv.nstr(o[k], 25))
