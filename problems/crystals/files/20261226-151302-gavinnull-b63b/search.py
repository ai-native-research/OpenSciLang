"""Heuristic search (not part of the proof).  For the transferred potential
V_lam = (1-12 lam) r^-12 - (2-12 lam) r^-6 and spacing D, compare the centre sum of
relaxed perturbed clusters with the unperturbed ideal HCP truncated at the same
reference radius RM.  Start types:
  pert  random displacements (amplitude AMP) of all points with |x| <= RF
  ico   first shell replaced by a regular icosahedron at radius D, other points of the
        core randomly displaced by AMP
  fcc   points with |x| <= RF replaced by an FCC ball (close-packed plane = basal plane)
Usage: python search.py LAM TYPE AMP SEEDS RF RM [D]
"""
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

lam, typ, amp, nseed, RF, RM = float(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
D = float(sys.argv[7]) if len(sys.argv) > 7 else 0.9712
A, B = 1 - 12 * lam, 2 - 12 * lam
tgt = D * (1 + 3e-6)

def ideal_hcp(R, a):
    M = int(R / a) + 3; pts = []
    for k in range(-M, M + 1):
        e = k % 2
        for j in range(-2 * M, 2 * M + 1):
            for i in range(-2 * M, 2 * M + 1):
                u = 2 * i + j + e; v = 3 * j + e
                q = 3 * u * u + v * v + 8 * k * k
                if 0 < q and q * a * a <= 12 * R * R:
                    pts.append((a * u / 2, a * v / np.sqrt(12), a * k * np.sqrt(2.0 / 3)))
    return np.array(pts)

def fcc_ball(R, a):
    # FCC with nn a, (111) plane horizontal: ABC stacking of the same triangular layers
    M = int(R / a) + 3; pts = []
    for k in range(-M, M + 1):
        e = k % 3
        for j in range(-2 * M, 2 * M + 1):
            for i in range(-2 * M, 2 * M + 1):
                x = a * (i + j / 2 + e / 2); y = a * (j * np.sqrt(3) / 2 + e / (2 * np.sqrt(3)))
                z = a * k * np.sqrt(2.0 / 3)
                if 0 < x * x + y * y + z * z <= R * R:
                    pts.append((x, y, z))
    return np.array(pts)

def Vsum(X):
    r2 = (X * X).sum(1)
    return (A * r2 ** -6 - B * r2 ** -3).sum()

dd = D * (1 + 1e-6)
H = ideal_hcp(RM, dd)
base = Vsum(H)
print('lam %g type %s amp %g  ideal HCP (RM %g, %d pts) sum V_lam = %.6f' % (lam, typ, amp, RM, len(H), base), flush=True)
rH = np.linalg.norm(H, axis=1)
FIX = H[rH > RF]

def relax(F0):
    nf = len(F0)
    def pairs(F):
        allp = np.vstack([F, FIX, np.zeros((1, 3))])
        t = cKDTree(allp); P = t.query_ball_point(F, 1.25 * D)
        I, J = [], []
        for i, lst in enumerate(P):
            for j in lst:
                if j != i and (j >= nf or j > i):
                    I.append(i); J.append(j)
        return np.array(I), np.array(J)
    def make(I, J, mu):
        def obj(z):
            F = z.reshape(-1, 3); allp = np.vstack([F, FIX, np.zeros((1, 3))])
            r2 = (F * F).sum(1)
            e = (A * r2 ** -6 - B * r2 ** -3).sum()
            g = (-12 * A * r2 ** -7 + 6 * B * r2 ** -4)[:, None] * F
            dv = F[I] - allp[J]; s2 = (dv * dv).sum(1)
            viol = np.maximum(0, tgt * tgt - s2)
            e += mu * (viol ** 2).sum()
            gp = (-4 * mu * viol)[:, None] * dv
            np.add.at(g, I, gp); m = J < nf; np.add.at(g, J[m], -gp[m])
            return e, g.ravel()
        return obj
    z = F0.ravel()
    for mu in [1e1, 1e3, 1e5, 1e7, 1e9]:
        I, J = pairs(z.reshape(-1, 3))
        z = minimize(make(I, J, mu), z, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'gtol': 1e-12, 'ftol': 1e-15}).x
    F = z.reshape(-1, 3)
    allp = np.vstack([F, FIX])
    t = cKDTree(allp)
    dmin = min(t.query(allp, k=2)[0][:, 1].min(), np.linalg.norm(F, axis=1).min())
    return F, dmin

rng = np.random.default_rng(12345)
for s in range(nseed):
    if typ == 'fcc':
        core = fcc_ball(RF, dd)
    else:
        core = H[rH <= RF].copy()
    if typ == 'ico':
        g = (1 + 5 ** 0.5) / 2
        ico = np.array([(0, x, y * g) for x in (-1, 1) for y in (-1, 1)] + [(x, y * g, 0) for x in (-1, 1) for y in (-1, 1)] + [(y * g, 0, x) for x in (-1, 1) for y in (-1, 1)], float)
        ico = ico / np.linalg.norm(ico, axis=1)[:, None] * dd * 1.0001
        rc = np.linalg.norm(core, axis=1)
        core = np.vstack([ico, core[rc > 1.2]])
    core = core + amp * rng.standard_normal(core.shape) * (s > 0 or typ == 'pert')
    F, dmin = relax(core)
    allp = np.vstack([F, FIX])
    val = Vsum(allp)
    print('  seed %d  n_core %d  min dist/D %.6f  sum V_lam %.6f  minus ideal %.3e' % (s, len(F), dmin / D, val, val - base), flush=True)
