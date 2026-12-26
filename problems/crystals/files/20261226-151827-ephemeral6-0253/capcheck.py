# Independent check of a "cap" measure: F(k)>=0 on [0,inf), mass within cap_radius <= K, ceiling.
import json, sys, numpy as np
from fractions import Fraction as Fr
d = json.load(open(sys.argv[1]))
h = float(sys.argv[2]) if len(sys.argv) > 2 else 2e-5
R = Fr(d['R']); tau = Fr(d['tau']); lam = Fr(d['lam']); rc = Fr(d['cap_radius']); K = Fr(d['K'])
sh = [(Fr(r), Fr(w)) for r, w in d['shells']]
assert lam == 1 and tau >= 0 and all(w >= 0 and r > 0 for r, w in sh)
mass = sum(w for r, w in sh if r <= rc)
print('shells', len(sh), 'mass(r<=%s)=%.9f  K=%s ok=%s' % (rc, float(mass), K, mass <= K))
# exact ceiling 1/2 (A12 - 2 A6), A_n = sum w r^-n + tau R^(3-n)/(n-3)
A = lambda n: sum(w / r**n for r, w in sh) + tau * R**(3 - n) / (n - 3)
ceil = (A(12) - 2 * A(6)) / 2
print('ceiling (exact rational) = %.12f' % float(ceil))
# curvature bound |F''| <= sum w r^2/3 + tau R^5/15  (second moment of |mu| along an axis)
M = float(sum(w * r * r for r, w in sh) / 3 + tau * R**5 / 15)
r = np.array([float(a) for a, b in sh]); w = np.array([float(b) for a, b in sh])
Rf = float(R); tf = float(tau)
def F(k):
    k = np.asarray(k, float)
    out = 1.0 + np.zeros_like(k)
    for ri, wi in zip(r, w):
        out += wi * np.sinc(k * ri / np.pi)
    x = k * Rf
    small = x < 0.05
    xs = np.where(small, 0.05, x)
    ball = np.where(small, Rf**3 * (1/3 - x**2/30 + x**4/840),
                    (np.sin(xs) - xs * np.cos(xs)) / np.where(small, 1, k)**3)
    return out - tf * ball
KT = 400.0
tail = 1 - float(sum(w / r for r, w in sh)) / KT - float(tau) * (1 + KT * Rf) / KT**3
print('F(0)=%.9f  M=%.4f  tail bound at k>=%g: %.6f ok=%s' % (F(np.array([0.0]))[0], M, KT, tail, tail > 0))
n = int(KT / h) + 1
worst = np.inf; wk = None; minF = np.inf
for s in range(0, n, 2_000_000):
    ks = np.arange(s, min(n, s + 2_000_001)) * h
    if len(ks) < 2: continue
    f = F(ks)
    lo = np.minimum(f[:-1], f[1:]) - M * h * h / 8
    i = np.argmin(lo)
    if lo[i] < worst: worst, wk = lo[i], ks[i]
    minF = min(minF, f.min())
print('grid h=%g: min F on grid %.3e; min certified lower bound %.3e near k=%.4f' % (h, minF, worst, wk))
print('VALID' if worst > 1e-9 and tail > 0 and mass <= K else 'NOT CERTIFIED')
