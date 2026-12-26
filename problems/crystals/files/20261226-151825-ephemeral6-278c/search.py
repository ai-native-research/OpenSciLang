# Small independent multi-start search in P3 (3 atoms per cell), per-atom energy at optimal scale.
import numpy as np, math, sys, json
from scipy.optimize import minimize
from multiprocessing import Pool
RC = 3.2
def reduce(B):
    B = B.copy()
    for _ in range(50):  # simple pairwise (Gauss-like) reduction
        ch = False
        for i in range(3):
            for j in range(3):
                if i == j: continue
                k = round(B[i] @ B[j] / (B[j] @ B[j]))
                if k:
                    B[i] = B[i] - k * B[j]; ch = True
        if not ch: break
    return B
def energy(p, rc=RC):
    L = np.array([[p[0], 0, 0], [p[1], p[2], 0], [p[3], p[4], p[5]]])
    v = abs(np.linalg.det(L))
    if v < 1e-6: return 0.0
    L = L * (3 / math.sqrt(2) / v) ** (1/3)
    f = np.vstack([[0, 0, 0], np.reshape(p[6:], (2, 3))])
    X = (f % 1.0) @ L
    B = reduce(L)
    if np.prod(np.linalg.norm(B, axis=1)) / abs(np.linalg.det(B)) > 30: return 0.0
    G = np.linalg.inv(B)
    diam = 2 * np.linalg.norm(X, axis=1).max() + np.linalg.norm(B, axis=1).sum()
    nm = [int(math.ceil((rc + diam) * np.linalg.norm(G[:, i]))) for i in range(3)]
    N = np.stack(np.meshgrid(*[np.arange(-n, n+1) for n in nm], indexing='ij'), -1).reshape(-1, 3)
    if len(N) > 300000: return 0.0
    T = N @ B
    S6 = S12 = 0.0
    for i in range(3):
        for j in range(3):
            D = T + (X[j] - X[i]); r2 = np.einsum('ij,ij->i', D, D)
            r2 = r2[(r2 > 1e-10) & (r2 <= rc * rc)]
            if len(r2) and r2.min() < 0.05: return 0.0
            S6 += (r2 ** -3).sum(); S12 += (r2 ** -6).sum()
    S6 /= 3; S12 /= 3
    n = math.sqrt(2)  # density, atoms per unit volume
    S6 += 4 * math.pi * n / (3 * rc ** 3); S12 += 4 * math.pi * n / (9 * rc ** 9)
    return -S6 * S6 / (2 * S12)
def run(seed):
    rs = np.random.default_rng(seed)
    p0 = np.concatenate([[1 + .3*rs.random(), rs.normal(0, .5), 1 + .3*rs.random(), rs.normal(0, .5), rs.normal(0, .5), 1 + .3*rs.random()], rs.random(6)])
    best = (energy(p0), p0)
    for meth in ['Nelder-Mead']:
        r = minimize(energy, best[1], method=meth, options={'maxfev': 5000, 'xatol': 1e-7, 'fatol': 1e-11})
        if r.fun < best[0]: best = (r.fun, r.x)
    return seed, best[0], list(best[1])
if __name__ == '__main__':
    n = int(sys.argv[1])
    with Pool(12) as P:
        res = P.map(run, range(n))
    res.sort(key=lambda t: t[1])
    json.dump(res, open('search.json', 'w'))
    for s, e, p in res: print(s, '%.7f' % e)
