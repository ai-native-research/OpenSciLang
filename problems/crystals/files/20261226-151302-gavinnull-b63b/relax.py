"""Heuristic generator (not part of the proof): relax a free core of a radially
shifted ideal-HCP cluster for the transferred potential V_lam(r) = V(r) + lam*r*V'(r),
V(r) = r^-12 - 2 r^-6, under a penalty for distances below the spacing target.
Writes integer coordinates (unit 1e-9).  Usage:
  python relax.py LAM SHIFT RF RM OUT.json [D=0.9712]
"""
import sys, json
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

lam, shift, RF, RM, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
D = float(sys.argv[6]) if len(sys.argv) > 6 else 0.9712
DEN = 10 ** 9
dd = D * (1 + 1e-6)          # lattice spacing before rounding
tgt = D * (1 + 3e-6)         # penalty target

def ideal_hcp(R, a):
    M = int(R / a) + 3
    pts = []
    for k in range(-M, M + 1):
        e = k % 2
        for j in range(-2 * M, 2 * M + 1):
            for i in range(-2 * M, 2 * M + 1):
                u = 2 * i + j + e; v = 3 * j + e
                q = 3 * u * u + v * v + 8 * k * k
                if 0 < q and q * a * a <= 12 * R * R:
                    pts.append((a * u / 2, a * v / np.sqrt(12), a * k * np.sqrt(2.0 / 3)))
    return np.array(pts)

X = ideal_hcp(RM, dd)
r = np.linalg.norm(X, axis=1)
X = X * (1 + shift / r)[:, None]
r = np.linalg.norm(X, axis=1)
free = r <= RF
F0 = X[free].copy(); FIX = X[~free]
nf = len(F0)
A, B = 1 - 12 * lam, 2 - 12 * lam      # V_lam = A r^-12 - B r^-6

def pairs(F):
    allp = np.vstack([F, FIX, np.zeros((1, 3))])
    t = cKDTree(allp)
    P = t.query_ball_point(F, 1.25 * D)
    I, J = [], []
    for i, lst in enumerate(P):
        for j in lst:
            if j != i and (j >= nf or j > i):
                I.append(i); J.append(j)
    return np.array(I), np.array(J)

def make_obj(I, J, mu):
    def obj(z):
        F = z.reshape(-1, 3)
        allp = np.vstack([F, FIX, np.zeros((1, 3))])
        r2 = (F * F).sum(1)
        e = (A * r2 ** -6 - B * r2 ** -3).sum()
        g = (-12 * A * r2 ** -7 + 6 * B * r2 ** -4)[:, None] * F
        dv = F[I] - allp[J]
        s2 = (dv * dv).sum(1)
        viol = np.maximum(0, tgt * tgt - s2)
        e += mu * (viol ** 2).sum()
        coef = -4 * mu * viol
        gp = coef[:, None] * dv
        np.add.at(g, I, gp)
        m = J < nf
        np.add.at(g, J[m], -gp[m])
        return e, g.ravel()
    return obj

z = F0.ravel()
for mu in [1e3, 1e5, 1e7, 1e9]:
    I, J = pairs(z.reshape(-1, 3))
    res = minimize(make_obj(I, J, mu), z, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-12, 'ftol': 1e-15})
    z = res.x
F = z.reshape(-1, 3)
allp = np.vstack([F, FIX])
ints = np.rint(allp * DEN).astype(np.int64)
# float diagnostics only
P = ints / DEN
rr = np.linalg.norm(P, axis=1)
t = cKDTree(P)
dmin = min(t.query(P, k=2)[0][:, 1].min(), rr.min())
S = (rr ** -12 - 2 * rr ** -6).sum(); W = (-12 * rr ** -12 + 12 * rr ** -6).sum()
print('lam %g shift %g RF %g RM %g  n %d free %d  min dist/D %.8f  S %.6f W %.5f  S+lam*W %.6f' % (lam, shift, RF, RM, len(P), nf, dmin / D, S, W, S + lam * W))
json.dump({'d': str(D), 'den': DEN, 'lam': lam, 'shift': shift, 'RF': RF, 'RM': RM, 'n_free': int(nf), 'points': ints.tolist()}, open(out, 'w'))
