# Independent recomputation of two-point dual ceilings (exact rationals for A6, A12, E).
# Usage: python dual_check.py dual-R5.json dual-R6.json
import sys, json
from fractions import Fraction as Fr
import mpmath as mp
mp.mp.dps = 40
d5 = json.load(open(sys.argv[1])); d6 = json.load(open(sys.argv[2]))
def load5():
    return [(Fr(r), Fr(w)) for r, w in d5['shells']], Fr(d5['R']), Fr(d5['tau'])
def load6():
    D = Fr(int(d6['common_denominator']))
    rs = json.loads(d6['shell_radius_numerators']) if isinstance(d6['shell_radius_numerators'], str) else d6['shell_radius_numerators']
    ws = json.loads(d6['shell_weight_numerators']) if isinstance(d6['shell_weight_numerators'], str) else d6['shell_weight_numerators']
    return [(Fr(int(r)) / D, Fr(int(w)) / D) for r, w in zip(rs, ws)], Fr(d6['R']), Fr(int(d6['D_numerator'])) / D
def A(S, R, t, n):  # sum w r^-n + tau * int_R^inf t^{2-n} dt
    return sum(w / r**n for r, w in S) + t * Fr(1, (n - 3)) / R**(n - 3)
def E(S, R, t):
    return Fr(1, 2) * (sum(w * (1 / r**12 - 2 / r**6) for r, w in S) + t * (Fr(1, 9) / R**9 - Fr(2, 3) / R**3))
def F(S, R, t, lam, c, k):
    k = mp.mpf(k)
    s = sum(mp.mpf(w.numerator) / w.denominator * mp.sinc(k * c * mp.mpf(r.numerator) / r.denominator) for r, w in S)
    Rm = mp.mpf(R.numerator) / R.denominator * c; tm = mp.mpf(t.numerator) / t.denominator
    tail = tm * (mp.sin(k * Rm) - k * Rm * mp.cos(k * Rm)) / (k * c)**3   # tau b_R(ck)
    return 1 + lam * (s - tail)
for name, (S, R, t), lam in [('R5 raw', load5(), Fr(1)), ('R5 lam=1.00326016176', load5(), Fr('1.00326016176')),
                             ('R6 lam=499323/500000', load6(), Fr(499323, 500000))]:
    a6, a12 = A(S, R, t, 6), A(S, R, t, 12)
    e1 = lam * E(S, R, t)
    ebest = -lam * a6**2 / (2 * a12)
    c = (mp.mpf(a12.numerator) / a12.denominator / (mp.mpf(a6.numerator) / a6.denominator)) ** (mp.mpf(1) / 6)
    # sanity identity: E(lam,c) = lam/2 (A12 c^-12 - 2 A6 c^-6)
    print(f'{name}: shells={len(S)} min w>=0:{min(w for _, w in S) >= 0} tau>=0:{t >= 0}  E(c=1)={mp.nstr(mp.mpf(e1.numerator)/e1.denominator, 15)}  E(best c)={mp.nstr(mp.mpf(ebest.numerator)/ebest.denominator, 16)}  c={mp.nstr(c, 12)}')
    # dense non-rigorous scan of F_lam(c k) over k in (0, 360/c]
    ks = [mp.mpf(i) / 50 for i in range(1, 18001)]
    vals = [(F(S, R, t, lam, 1, kk), kk) for kk in ks]
    m = min(vals)
    print(f'   min F over k=0.02..360 step 0.02 (unscaled k): {mp.nstr(m[0], 6)} at k={mp.nstr(m[1], 8)}')
S, R, t = load6()
for lam in [Fr(998646, 10**6), Fr(998647, 10**6)]:
    k0 = mp.mpf(73761413801) / 1250000000
    print('R6 control lam=%s: F at k0=59.0091310408: %s' % (lam, mp.nstr(F(S, R, t, lam, 1, k0), 6)))
