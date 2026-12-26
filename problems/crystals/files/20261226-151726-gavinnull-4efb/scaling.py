"""Exact checks for the free-scale step (record section 7, re-derived) and the inputs it needs."""
import math
from fractions import Fraction as Fr
from mpmath import iv
import vhw_core as V


def up(x, k):
    """decimal string >= the exact fraction x, k digits (outward rounding)"""
    return '%.*f' % (k, Fr(math.ceil(x * 10 ** k), 10 ** k))

# C12 = sum_{X != 0} r^-12 < 17.224 : finite part (intervals, grouped by q) + tail L_12
bonds = V.enum_bonds()
L = V.graph_dist(bonds)
grp = {}
for (i, j, k) in bonds:
    key = (3 * i * i + j * j, k * k)
    grp[key] = grp.get(key, 0) + 1
fin = iv.mpf(0)
for (n, k2), c in grp.items():
    q = V.A_IV ** 2 * n / 12 + V.H_IV ** 2 * k2
    fin += c * q ** -6
b = iv.mpf('0.48'); R = iv.mpf(16)
tail = 3 / (b ** 3 * 9 * (R - b) ** 9)          # 0 <= tail part <= this
C12 = iv.mpf([fin.a, (fin + tail).b])
print('C12 in', C12, ' < 17.224:', C12.b < 17.224)

# graph distances: BFS (vhw_core.graph_dist) vs the closed form L_X of the target's section 2
def Dtri(u, w):
    return max(abs(u), abs(w), abs(u + w))


def L_closed(i, j, k):
    e = k % 2
    m2 = (j - e) // 3; m1 = (i - m2 - e) // 2
    b0 = Dtri(m1, m2) if e == 0 else min(Dtri(m1, m2), Dtri(m1 + 1, m2), Dtri(m1, m2 + 1))
    return abs(k) + max(0, b0 - abs(k) // 2)


nbad = sum(L_closed(*x) != l for x, l in zip(bonds, L))
print('graph distance: BFS vs closed form L_X: %d bonds, %d mismatches, max L = %d' % (len(bonds), nbad, max(L)))

# path bound: max 0.972*L/r over non-nn bonds with r<=16, and nn lengths <= 0.972
mx = max(float((iv.mpf('0.972') * l / iv.sqrt(V.q_iv(*x))).b) for x, l in zip(bonds, L) if l > 1)
nnmax = max(float(iv.sqrt(V.q_iv(*x)).b) for x, l in zip(bonds, L) if l == 1)
print('max nn length %.12f (<0.972) ; max 0.972 L/r for r<=16: %.6f (<1.42)' % (nnmax, mx))

d = Fr(1, 16); D = Fr(142, 100) * d
p = {6: Fr(18, 100), 12: Fr(25, 1000)}
for j in (6, 12):
    # non-nn weight fraction <= 1 - 12 * 0.972^-j / 17.224
    lhs = 1 - 12 * Fr(1000, 972) ** j / Fr(17224, 1000)
    print('j=%d non-nn mass bound <= %s <= p_j=%s: %s' % (j, up(lhs, 6), p[j], lhs <= p[j]))
T = d + p[12] * (D - d)


def sec(j, r):
    lo, hi = (1 - r) ** -j, (1 + r) ** -j
    return (lo + hi) / 2, (hi - lo) / (2 * r)     # value at 0, slope


def U(j, m):
    a0, b0 = sec(j, d); a1, b1 = sec(j, D)
    diff = max(0, (a1 - a0) + (b1 - b0) * D, (a1 - a0) - (b1 - b0) * D)
    return a0 + b0 * m + p[j] * diff


def c(j):
    return 1 + d * d + p[j] * (D * D - d * d)


N = 4000
worst_hi = Fr(0); worst_lo = Fr(0)
for s in range(N):
    m1 = -T + 2 * T * s / N; m2 = -T + 2 * T * (s + 1) / N
    # U12(m)(c6+2m)^3 < 1.07^6 ; 0.935^6 U6(m) (c12+2m)^6 < 1 ; U linear and positive, (c+2m)^k increasing
    f1 = max(U(12, m1), U(12, m2)) * (c(6) + 2 * m2) ** 3
    f2 = Fr(935, 1000) ** 6 * max(U(6, m1), U(6, m2)) * (c(12) + 2 * m2) ** 6
    worst_hi = max(worst_hi, f1); worst_lo = max(worst_lo, f2)
print('T = %s = %.6f' % (T, float(T)))
print('max U12/L6 over |m|<=T  <= %s  vs 1.07^6 = %.8f : %s' % (up(worst_hi, 8), 1.07 ** 6, worst_hi < Fr(107, 100) ** 6))
print('max 0.935^6 U6/L12     <= %s  (<1): %s' % (up(worst_lo, 8), worst_lo < 1))
# case analysis numbers
mu_lo, mu_hi = Fr(935, 1000), Fr(107, 100)
print('mu<=1.05: max(|mu-1|+mu d) =', float(max(1 - mu_lo + mu_lo * d, Fr(105, 100) - 1 + Fr(105, 100) * d)), '< 1/8')
print('mu in (1.05,1.07): nn |v\'|/r <', float(Fr(7, 100) + mu_hi * d), '(<0.14); if X.v\'<0: |v\'|^2/q <',
      float((mu_hi * d) ** 2 - Fr(5, 100) ** 2), '(<0.0025)')
print('   non-nn |v\'|/r <', float(Fr(7, 100) + mu_hi * D), '(<0.17); X.v\'/q >', float(Fr(5, 100) - mu_hi * D), '(>-0.08)')
