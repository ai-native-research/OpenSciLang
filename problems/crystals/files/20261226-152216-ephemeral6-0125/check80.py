# Independent check of the lj-fixed-80 certificate as encoded in 19fa's Data.lean.
# Usage: python check80.py lower.json Data.lean
import sys, json, re, math
from fractions import Fraction as F
from math import factorial, comb, lcm
import sympy as sp

low = json.load(open(sys.argv[1]))
p = [F(x) for x in low['p']]
s = F(low['s'])
assert s == 2
den = 1
for c in p: den = lcm(den, c.denominator)
pc = [int(c * den) for c in p]
assert all(F(a, den) == c for a, c in zip(pc, p))
print('deg p =', len(p) - 1, ' bits(den) =', den.bit_length())

txt = open(sys.argv[2], encoding='utf8').read()
def grab(name):
    m = re.search(r'def ' + name + r' : [^=]*:= (\[[^\]]*\]|-?\d+)', txt)
    return json.loads(m.group(1)) if m.group(1).startswith('[') else int(m.group(1))
print('den80 == lcm:', grab('den80') == den, ' pc80 == den*p:', grab('pc80') == pc)

# H(0)/(4 pi) = int k^2 * W, W = e^-k k^2 den p  -> sum pc_n (n+4)!
orig = sum(c * factorial(n + 4) for n, c in enumerate(pc))
bound = F(-orig, 2 * den)
print('bound = -orig/(2 den) =', bound.numerator, '/', bound.denominator)
print('       ~', sp.Float(sp.Rational(bound.numerator, bound.denominator), 25))
print('bound >= -9.131675567:', bound >= F(-9131675567, 10**9), '  bound >= -9.131675566:', bound >= F(-9131675566, 10**9))


import flint
from flint import fmpz_poly, arb
def nonneg_roots(coeffs):
    """Certified roots of an integer poly (low-first) whose ball meets [0,inf). Uses arb root isolation."""
    P = fmpz_poly(coeffs)
    out = []
    for z, mult in P.complex_roots():
        if z.imag.contains(0) and not (z.real < 0):
            out.append((z, mult))
    return out
def sign_at(coeffs, x):
    v = sum(F(c) * x**i for i, c in enumerate(coeffs))
    return (v > 0) - (v < 0)
pp = nonneg_roots(pc)
print('p: roots meeting real axis with Re>=0:', pp, ' p(0)>0:', pc[0] > 0, ' lead>0:', pc[-1] > 0)
print('p squarefree?', fmpz_poly(pc).gcd(fmpz_poly(pc).derivative()).degree() == 0)

M = len(pc) + 3
one_Y = fmpz_poly([1, 1])
T = fmpz_poly([0])
for n, c in enumerate(pc):
    m = n + 4
    imr = fmpz_poly([comb(m, 2*i+1) * (-1)**i for i in range((m + 1) // 2)])
    T += c * factorial(n + 3) * imr * one_Y ** (M - m)
Q = den * fmpz_poly([1, 0, 0, -128]) * one_Y ** M - fmpz_poly([0]*6 + [4096]) * T
qco = [int(c) for c in Q.coeffs()]
lit = grab('bigQlit')
print('deg Q =', Q.degree(), ' len(bigQlit) =', len(lit), ' Q == bigQlit:', qco == lit)
rq = nonneg_roots(qco)
print('Q: roots meeting real axis with Re>=0:', rq, ' Q(0)>0:', qco[0] > 0, ' lead>0:', qco[-1] > 0)
print('Q squarefree?', Q.gcd(Q.derivative()).degree() == 0)
import mpmath as mp
mp.mp.dps = 60
r = mp.mpf('0.7')
f = lambda kk: kk * mp.sin(r * kk) * mp.e**(-kk) * kk**2 * sum(mp.mpf(c) * kk**n for n, c in enumerate(pc))
num = mp.quad(f, [0, 10, 30, 60, 100, 200, 400]) / r
Tv = sum(mp.mpf(int(c)) * mp.mpf('0.49')**i for i, c in enumerate(T.coeffs()))
print('spot r=0.7: quad/closed-form - 1 =', mp.nstr(num / (Tv / mp.mpf('1.49')**M) - 1, 5))
# negative controls
print('control p with p0 := -1:', nonneg_roots([-1] + pc[1:])[:2])
print('diff indices:', [i for i in range(max(len(qco), len(lit))) if (qco[i] if i < len(qco) else 0) != (lit[i] if i < len(lit) else 0)][:10])
print('lit tail:', lit[-3:], ' qco tail:', qco[-2:])
for num_, dd in [(1001, 1000), (999, 1000), (999999, 1000000)]:
    Qb = dd * den * fmpz_poly([1, 0, 0, -128]) * one_Y ** M - num_ * fmpz_poly([0]*6 + [4096]) * T
    print('control Q with H scaled by %d/%d:' % (num_, dd), [ (z.real.mid(), m) for z, m in nonneg_roots([int(c) for c in Qb.coeffs()])], ' (r = sqrt of these)')
# where is Q/(den (1+Y)^M) smallest relative? evaluate margin  (den V(2r) - I/r) / den on a grid
import mpmath as mp
best = None
for i in range(1, 400):
    r = mp.mpf(i) / 100
    Yv = r*r
    Iv = sum(mp.mpf(int(c)) * Yv**j for j, c in enumerate(T.coeffs())) / (1 + Yv)**M / den
    Vv = (2*r)**-12 - 2*(2*r)**-6
    gap = Vv - Iv
    if best is None or gap < best[0]: best = (gap, r)
print('min gap V(2r)-H/(4 pi den) on grid r in (0,4):', mp.nstr(best[0], 6), 'at r =', best[1])
