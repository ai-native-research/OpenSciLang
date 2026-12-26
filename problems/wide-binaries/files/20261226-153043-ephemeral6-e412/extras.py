"""Extra checks of individual numbers in wide-cutoff, using tcut.py quadrature.
Usage: python extras.py
"""
import mpmath as mp
from tcut import num, den, T

mp.mp.dps = 30
one = mp.mpf(1)
g1 = mp.mpf(-1)

# (a) gamma=-1, full thermal: eps(0.1), drop of P(u>1) at x=0.1, value at x=0.5
eps = 1 - den(mp.mpf('0.1'), g1) / den(0, g1)
T0 = T(0, one, g1)
print('eps(x=0.1,gamma=-1) =', mp.nstr(eps, 8), '(record 0.008618)')
print('T0 - T(0.1) =', mp.nstr(T0 - T(mp.mpf('0.1'), one, g1), 6), '(record ~0.000267)')
print('T(0.5) =', mp.nstr(T(mp.mpf('0.5'), one, g1), 8), '(record 4.5519%)')

# (b) hard zero: u^2 <= 2 - x  ->  P(u>1.2)=0 for x>=0.56
for x in ['0.5599', '0.56', '0.5601']:
    print('P(u>1.2) at x=%s gamma=-1:' % x, mp.nstr(T(mp.mpf(x), mp.mpf('1.44'), g1), 6))

# (c) median for gamma=-0.5
gh = mp.mpf('-0.5')


def med(x):
    return mp.sqrt(mp.findroot(lambda d: T(x, d, gh) - mp.mpf(1) / 2, mp.mpf('0.32')))


print('median x=0:', mp.nstr(med(mp.mpf(0)), 10), '(record 0.561780)')
a, b = mp.mpf(0), mp.mpf('0.6')
r = (mp.sqrt(5) - 1) / 2
c1, c2 = b - r * (b - a), a + r * (b - a)
f1, f2 = med(c1), med(c2)
for _ in range(60):
    if f1 < f2:
        a, c1, f1 = c1, c2, f2
        c2 = a + r * (b - a); f2 = med(c2)
    else:
        b, c2, f2 = c2, c1, f1
        c1 = b - r * (b - a); f1 = med(c1)
xm = (a + b) / 2
print('max median at x=', mp.nstr(xm, 8), 'value', mp.nstr(med(xm), 12), '(record 0.5710744..0.5710745)')

# (d) step-h counterexample, gamma=-1: h=1 on a in [0.25,1], 0.001 on (1,1000], 0 beyond
h = mp.mpf('0.001')
Nl = lambda x: num(mp.mpf(x), one, g1)
Dl = lambda x: den(mp.mpf(x), g1)
f_s1 = (h * (Nl('0.001') - Nl(1)) + Nl(1)) / (h * (Dl('0.001') - Dl(1)) + Dl(1))
f_s2 = Nl('0.002') / Dl('0.002')
print('step-h s=1:', mp.nstr(f_s1, 6), 's=2:', mp.nstr(f_s2, 6), 'ratio', mp.nstr(f_s2 / f_s1, 6),
      '(record 0.000137, 0.06644, >484)')
