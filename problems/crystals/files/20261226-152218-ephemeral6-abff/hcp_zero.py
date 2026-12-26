# zero-class (p = 0) check: symmetric strain S (6 dims) + relative sublattice shift (3 dims), and reference accuracy
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
import importlib.util, sys
exec(open('hcp_harm.py').read().split('res = minimize')[0])
for rc in [20.0, 28.0]:
    r_ = minimize(lambda q: energy(q, rc), [0.97127, 0.79293], method='Nelder-Mead', options={'xatol': 1e-11, 'fatol': 1e-15, 'maxiter': 4000})
    print('rc=%g: a=%.9f h=%.9f e*=%.10f' % (rc, r_.x[0], r_.x[1], r_.fun))
a, h = 0.971273859360120, 0.792930158304216   # record values (independently confirmed to ~1e-5 above)
print('energy at record a,h (rc=28): %.10f' % energy((a, h), 28.0))
P, A, B = pairs(a, h, 16.0)
# basis of variables: S symmetric (6), d = u_B - u_A (3)
Sb = []
for i in range(3):
    for j in range(i, 3):
        M = np.zeros((3, 3)); M[i, j] = M[j, i] = 1; Sb.append(M)
def vlin(X, s, t, k):
    # v for basis vector k, for pairs from sublattice s to t
    if k < 6: return X @ Sb[k].T
    e = np.zeros(3); e[k - 6] = 1
    return np.tile(e * ((t == 1) - (s == 1)), (len(X), 1))
Q = np.zeros((9, 9)); G = np.zeros((9, 9))
for s, t, X, I in P:
    r = np.linalg.norm(X, axis=1)
    d1 = -12 * r ** -13 + 12 * r ** -7; d2 = 156 * r ** -14 - 84 * r ** -8
    xh = X / r[:, None]
    Hs = (d2 - d1 / r)[:, None, None] * xh[:, :, None] * xh[:, None, :] + (d1 / r)[:, None, None] * np.eye(3)
    nn = r < 1.05
    Vs = [vlin(X, s, t, k) for k in range(9)]
    for k in range(9):
        HV = np.einsum('nij,nj->ni', Hs, Vs[k])
        for l in range(9):
            Q[k, l] += np.sum(Vs[l] * HV)
            G[k, l] += np.sum((Vs[l] * Vs[k])[nn])
Q /= 8; G /= 4
w = eigh(Q, G, eigvals_only=True)
print('zero class (strain + sublattice shift): generalized eigenvalues Q/G:', np.round(w, 4))
