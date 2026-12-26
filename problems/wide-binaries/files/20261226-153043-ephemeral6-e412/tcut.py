"""Independent check of the semimajor-axis cutoff table (wide-binaries / wide-cutoff).

Own derivation (does not use the record's K(t)):
  full thermal f(e)=2e + uniform mean anomaly  ==  microcanonical shell at fixed a.
  Units a = GM = 1.  Radial density p(R) ~ R^{3/2} sqrt(2-R), velocity direction
  isotropic and independent of position direction.
  S = s/r = sin(theta), density S/sqrt(1-S^2);  P(sin^2 theta' > q) = sqrt(1-q).
  u^2 = (2-R) S sin^2 theta'.  g = R S = s/a.  Weight at fixed s: g^{-1-gamma}, cut g >= x.
  Numerator inner:   S^{-1-gamma} * Int_{x/S}^{2-d/S} R^{1/2-gamma} sqrt(2-d/S-R) dR
  Denominator inner: S^{-1-gamma} * Int_{x/S}^{2}     R^{1/2-gamma} sqrt(2-R)     dR
  Both are incomplete beta functions; outer integral over S in (0,1) by tanh-sinh.
Usage: python tcut.py
"""
import mpmath as mp

mp.mp.dps = 40


def inner(S, c, x, p):
    # Int_{x/S}^{c} R^p sqrt(c-R) dR  (0 if empty)
    L = x / S
    if c <= 0 or L >= c:
        return mp.mpf(0)
    return c ** (p + mp.mpf(3) / 2) * mp.betainc(p + 1, mp.mpf(3) / 2, L / c, 1)


def num(x, d, gam):
    p = mp.mpf(1) / 2 - gam
    lo = (x + d) / 2  # need S > (x+d)/2
    if lo >= 1:
        return mp.mpf(0)
    f = lambda S: (S ** (-gam) / mp.sqrt(1 - S * S) * inner(S, 2 - d / S, x, p)) if S < 1 else mp.mpf(0)
    return mp.quad(f, [lo, (lo + 1) / 2, 1])


def den(x, gam):
    return num(x, mp.mpf(0), gam)


def T(x, d, gam):
    return num(x, d, gam) / den(x, gam)


def peak(d, gam, hi):
    # golden-section maximisation of T on (0, hi)
    f = lambda x: T(x, d, gam)
    a, b = mp.mpf(0), mp.mpf(hi)
    r = (mp.sqrt(5) - 1) / 2
    c1, c2 = b - r * (b - a), a + r * (b - a)
    f1, f2 = f(c1), f(c2)
    for _ in range(90):
        if f1 < f2:
            a, c1, f1 = c1, c2, f2
            c2 = a + r * (b - a)
            f2 = f(c2)
        else:
            b, c2, f2 = c2, c1, f1
            c1 = b - r * (b - a)
            f1 = f(c1)
        if b - a < mp.mpf(10) ** -14:
            break
    xm = (a + b) / 2
    return xm, f(xm)


def ret(d, gam, xp, T0):
    # x > xp where T(x) = T0 again
    g = lambda x: T(x, d, gam) - T0
    lo, hi = xp, xp
    while g(hi) > 0:
        hi = hi * 2
    return mp.findroot(g, (lo, hi), solver='anderson')


def row(job):
    dn, gam = job
    d = mp.mpf(dn) ** 2
    g = mp.mpf(gam)
    T0 = T(mp.mpf(0), d, g)
    hi = 0.2 if dn == '1' else 0.05
    xp, Tp = peak(d, g, hi)
    xr = ret(d, g, xp * mp.mpf('1.0001'), T0)
    return gam, dn, mp.nstr(T0, 10), mp.nstr(xp, 8), mp.nstr(Tp / T0 - 1, 6), mp.nstr(xr, 8)


if __name__ == '__main__':
    # sanity: <r>/a for thermal should be 1 + <e^2>/2 = 1.25
    m1 = mp.quad(lambda R: R ** 2.5 * mp.sqrt(2 - R), [0, 2])
    m0 = mp.quad(lambda R: R ** 1.5 * mp.sqrt(2 - R), [0, 2])
    print('control <r>/a =', mp.nstr(m1 / m0, 15), '(expect 1.25)')
    from multiprocessing import Pool
    jobs = [(dn, gam) for dn in ['1', '1.2'] for gam in ['-0.5', '-1', '-1.5', '-2']]
    with Pool(8) as pool:
        out = pool.map(row, jobs)
    print('gamma threshold T0 x_peak rel_rise x_return')
    for o in out:
        print(*o)
