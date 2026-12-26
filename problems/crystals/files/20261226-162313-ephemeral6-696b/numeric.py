"""Non-rigorous exploration: c_max(tau) = inf { (P(x)-e*)/(x-x*)^2 : P(x)-e* < tau }.
Uses the midpoints of the interval sums in hcp_iv.py (accuracy ~1e-21)."""
import sys
from fractions import Fraction
from mpmath import mp, mpf
from hcp_iv import HCP, mid

mp.prec = 120
H = HCP()


def tofrac(x):
    if isinstance(x, Fraction):
        return x
    m, e = mpf(x).man_exp
    return Fraction(int(m)) * Fraction(2) ** int(e)


def Pm(x):
    return mid(H.P(tofrac(x)))


def golden_min(lo, hi, it=90):
    g = (mpf(5).sqrt() - 1) / 2
    a, b = mpf(lo), mpf(hi)
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = Pm(c), Pm(d)
    for _ in range(it):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = Pm(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = Pm(d)
    return (a + b) / 2


def root(f, lo, hi, it=70):
    lo, hi = mpf(lo), mpf(hi)
    flo = f(lo)
    for _ in range(it):
        m = (lo + hi) / 2
        fm = f(m)
        if (fm > 0) == (flo > 0):
            lo, flo = m, fm
        else:
            hi = m
    return (lo + hi) / 2


if __name__ == "__main__":
    xs = golden_min("0.66", "0.67", 60)
    es = Pm(xs)
    print("x* ~", mp.nstr(xs, 15), " e* ~", mp.nstr(es, 22))
    # ratio on a grid (shape check)
    print("x, P-e*, ratio")
    for i in range(0, 27):
        x = mpf("0.60") + mpf(i) * mpf("0.005")
        if abs(x - xs) < mpf("0.001"):
            continue
        d = Pm(x) - es
        print(mp.nstr(x, 5), mp.nstr(d, 10), mp.nstr(d / (x - xs) ** 2, 10))
    print("tau, x_left, x_right, tau/(x*-xl)^2, tau/(xr-x*)^2")
    for tau in ("0.001", "0.005", "0.01", "0.02", "0.03", "0.04", "0.05"):
        t = mpf(tau)
        xl = root(lambda x: Pm(x) - es - t, mpf("0.59"), xs)
        xr = root(lambda x: Pm(x) - es - t, xs, mpf("0.74"))
        print(tau, mp.nstr(xl, 14), mp.nstr(xr, 14), mp.nstr(t / (xs - xl) ** 2, 12), mp.nstr(t / (xr - xs) ** 2, 12))
