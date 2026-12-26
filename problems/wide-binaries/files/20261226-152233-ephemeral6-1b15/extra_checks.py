"""Extra checks for wide-cutoff: (1) P(u>1|g) vs record's K-ratio in narrow g windows with SE;
(2) the record's step-taper counterexample (gamma=-1, full thermal). Reuses draw/ecc/K from verify_wb.py."""
import numpy as np
from verify_wb import draw, ecc, K
rng = np.random.default_rng(4004)
gs, us = [], []
for _ in range(8):
    e = ecc("thermal", 4_000_000, rng); g, u, R = draw(len(e), e, rng); gs.append(g); us.append(u)
g = np.concatenate(gs); u = np.concatenate(us)
print("N =", len(g))
for g0 in (0.05, 0.2, 0.5, 0.8, 0.95):
    m = np.abs(g - g0) < 0.002
    p = (u[m] > 1).mean(); se = np.sqrt(p * (1 - p) / m.sum())
    print("g=%.2f n=%d MC P(u>1|g)=%.5f +- %.5f  K(g+1)/K(g)=%.5f" % (g0, m.sum(), p, se, K(g0 + 1) / K(g0)))
def h(a):
    return np.where((a >= 0.25) & (a <= 1), 1.0, np.where((a > 1) & (a <= 1000), 1e-3, 0.0))
for s in (1.0, 2.0):
    w = h(s / g)   # gamma=-1: g^-(1+gamma)=1
    T = (w * (u > 1)).sum() / w.sum()
    print("taper counterexample s=%.0f: P(u>1)=%.6f" % (s, T))
