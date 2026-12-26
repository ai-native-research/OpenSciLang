# Nonlinear adversarial test of lj-hcp-waves fixed-scale claim: E(Y)-e* >= G(Y)/10 when every NN |v| <= |X|/8.
# Periodic displacements u on n1 x n2 x n3 primitive-cell supercells, S = 0 (no homogeneous strain).
# Energies: same labelled pair list (reference distance < RC) for reference and deformed state (floating point).
import numpy as np, sys
from scipy.optimize import minimize
a, h = 0.971273859360120, 0.792930158304216
RC = 6.5
A = np.array([[a, 0, 0], [a / 2, a * np.sqrt(3) / 2, 0], [0, 0, 2 * h]])
B = np.array([[0, 0, 0], [a / 2, a / (2 * np.sqrt(3)), h]])
def build(n):
    n1, n2, n3 = n
    cells = [(i, j, k) for i in range(n1) for j in range(n2) for k in range(n3)]
    pos = []; idx = {}
    for c in cells:
        for s in range(2):
            idx[(c, s)] = len(pos); pos.append(np.array(c) @ A + B[s])
    pos = np.array(pos); N = len(pos)
    m = int(RC / min(a, 2 * h)) + 2
    I = np.array(np.meshgrid(*[np.arange(-m, m + 1)] * 3, indexing='ij')).reshape(3, -1).T
    ii, jj, XX = [], [], []
    for (c, s), i in idx.items():
        for t in range(2):
            X = I @ A + B[t] - B[s]
            r = np.linalg.norm(X, axis=1); sel = (r > 1e-9) & (r < RC)
            for d, Xv in zip(I[sel], X[sel]):
                cj = tuple((np.array(c) + d) % np.array(n))
                ii.append(i); jj.append(idx[(cj, t)]); XX.append(Xv)
    ii, jj, XX = np.array(ii), np.array(jj), np.array(XX)
    nn = np.linalg.norm(XX, axis=1) < 1.05
    return N, ii, jj, XX, nn
def run(n, trials, seed):
    N, ii, jj, XX, nn = build(n)
    assert np.all(np.bincount(ii[nn], minlength=N) == 12)
    def E(u):
        Y = XX + u[jj] - u[ii]; r2 = (Y * Y).sum(1)
        return 0.5 * np.sum(r2 ** -6 - 2 * r2 ** -3) / N
    E0 = E(np.zeros((N, 3)))
    def G(u):
        v = (u[jj] - u[ii])[nn]; return 0.5 * (v * v).sum() / N
    def cons(u):
        v = (u[jj] - u[ii])[nn]; return 1 / 64 * (XX[nn] ** 2).sum(1) - (v * v).sum(1)
    rng = np.random.default_rng(seed); best = np.inf; worst_harm = np.inf
    for t in range(trials):
        u = rng.normal(size=(N, 3)); u -= u.mean(0)
        v = (u[jj] - u[ii])[nn]; sc = (1 / 8) / np.max(np.linalg.norm(v, axis=1) / np.linalg.norm(XX[nn], axis=1))
        u *= sc * rng.uniform(0.3, 1.0)
        f = lambda z: (E(z.reshape(N, 3)) - E0) / max(G(z.reshape(N, 3)), 1e-30)
        res = minimize(f, u.ravel(), method='SLSQP', constraints=[{'type': 'ineq', 'fun': lambda z: cons(z.reshape(N, 3))}], options={'maxiter': 200, 'ftol': 1e-10})
        z = res.x.reshape(N, 3)
        ok = cons(z).min() >= -1e-9
        val = (E(z) - E0) / G(z)
        if ok and val < best: best = val; bz = z
        # small-amplitude ratio along the same direction (harmonic estimate)
        worst_harm = min(worst_harm, (E(z * 1e-3) - E0) / G(z * 1e-3))
    vmax = np.max(np.linalg.norm((bz[jj] - bz[ii])[nn], axis=1) / np.linalg.norm(XX[nn], axis=1))
    print(f'supercell {n}: atoms {N}, pairs {len(ii)}, trials {trials}: min (E-E0)/G found = {best:.4f} (max |v|/|X| at minimiser {vmax:.4f}); min small-amplitude ratio along minimisers = {worst_harm:.4f}; claim needs >= 0.1')
    # control: drop the constraint -> ratio should go far below 0.1 (e.g. large stretches)
    u = bz * 6
    print(f'   control: same minimiser scaled x6 (max |v|/|X| = {6*vmax:.3f}): ratio = {(E(u)-E0)/G(u):.4f}')
for n, tr in [((1, 1, 1), 20), ((2, 2, 1), 12), ((2, 1, 2), 10), ((3, 1, 1), 10)]:
    run(n, tr, 7); sys.stdout.flush()
