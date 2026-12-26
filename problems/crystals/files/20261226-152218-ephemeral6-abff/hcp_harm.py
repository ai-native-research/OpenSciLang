# Independent (floating point) check of lj-hcp-waves: reference HCP, harmonic ratio gamma = inf Q/G.
# Q = t^2 coefficient of per-atom energy along x + t u ; G = (1/2n) sum over atoms and 12 NN edges |v|^2.
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
RC = 14.0
def lattice(a, h):
    A = np.array([[a, 0, 0], [a / 2, a * np.sqrt(3) / 2, 0], [0, 0, 2 * h]])
    B = np.array([[0, 0, 0], [a / 2, a / (2 * np.sqrt(3)), h]])
    return A, B
def pairs(a, h, rc=RC):
    A, B = lattice(a, h)
    n = int(rc / min(a, 2 * h)) + 2
    I = np.array(np.meshgrid(*[np.arange(-n, n + 1)] * 3, indexing='ij')).reshape(3, -1).T
    T = I @ A
    out = []  # (s, t, X, cell index)
    for s in range(2):
        for t in range(2):
            X = T + B[t] - B[s]
            r = np.linalg.norm(X, axis=1)
            m = (r > 1e-9) & (r < rc)
            out.append((s, t, X[m], I[m]))
    return out, A, B
def energy(par, rc=RC):
    a, h = par
    P, A, B = pairs(a, h, rc)
    vol = abs(np.linalg.det(A)) / 2  # per atom
    e = 0
    for s, t, X, _ in P:
        r = np.linalg.norm(X, axis=1)
        e += 0.5 * np.sum(r ** -12 - 2 * r ** -6) / 2
    # tail: per atom 0.5 * rho * int_rc^inf 4 pi r^2 V
    rho = 1 / vol
    e += 0.5 * rho * 4 * np.pi * (rc ** -9 / 9 - 2 * rc ** -3 / 3)
    return e
res = minimize(energy, [0.9713, 0.7929], method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-15, 'maxiter': 4000})
a, h = res.x
print('reference a=%.9f h=%.9f e*=%.10f  (record: 0.971273859, 0.792930158, -8.611070459)' % (a, h, res.fun))
P, A, B = pairs(a, h)
Rec = 2 * np.pi * np.linalg.inv(A).T  # rows: reciprocal vectors
def hessV(X):
    r = np.linalg.norm(X, axis=1)
    d1 = -12 * r ** -13 + 12 * r ** -7          # V'
    d2 = 156 * r ** -14 - 84 * r ** -8           # V''
    xh = X / r[:, None]
    return (d2 - d1 / r)[:, None, None] * xh[:, :, None] * xh[:, None, :] + (d1 / r)[:, None, None] * np.eye(3)
pre = []
for s, t, X, I in P:
    Hs = hessV(X)
    nn = np.linalg.norm(X, axis=1) < 1.05
    pre.append((s, t, X, Hs, nn))
def forms(p):
    """Hermitian 6x6 forms for u_s(x) = U_s exp(i p.x_ref): returns (Qmat, Gmat) per atom."""
    Q = np.zeros((6, 6), complex); G = np.zeros((6, 6), complex)
    for s, t, X, Hs, nn in pre:
        ph = np.exp(1j * (X @ p))
        # v = U_t e^{ip.X} - U_s  ; quadratic forms summed over directed pairs from atom s
        # sum v^* H v = U_t^* (sum H) U_t + U_s^* (sum H) U_s - 2 Re[U_s^* (sum H ph) U_t]
        Hsum = Hs.sum(0); Hph = (Hs * ph[:, None, None]).sum(0)
        def add(M, Hs_, Hp_):
            M[3*t:3*t+3, 3*t:3*t+3] += Hs_; M[3*s:3*s+3, 3*s:3*s+3] += Hs_
            M[3*s:3*s+3, 3*t:3*t+3] -= Hp_; M[3*t:3*t+3, 3*s:3*s+3] -= Hp_.conj().T
        add(Q, Hsum, Hph)
        k = nn.sum()
        if k:
            add(G, np.eye(3) * k, np.eye(3) * ph[nn].sum())
    # per atom: E t^2 coeff = (1/n)(1/2)(1/2) sum_{x in cell} sum_{x'} v^T H v, n=2 ; G = (1/2n) sum |v|^2
    # each directed pair counted once in loop over (s, partner); the 'add' produced both the U_t and U_s diagonal;
    # sum over directed pairs of v^*Hv equals the assembled form. Normalisations:
    return Q / 4 / 2, G / 2 / 2
def gamma_at(p):
    Q, G = forms(p)
    w, V = eigh(G)
    keep = w > 1e-10 * w.max()
    Vk = V[:, keep] / np.sqrt(w[keep])
    return eigh(Vk.conj().T @ Q @ Vk, eigvals_only=True).min()
# sanity: translation (p=0, U_A=U_B) has Q=G=0 ; check Q PSD
best = (1e9, None)
rng = np.random.default_rng(1)
pts = []
for f in [1e-3, 1e-2, 0.03, 0.1, 0.3]:
    for d in rng.normal(size=(300, 3)):
        pts.append(f * d / np.linalg.norm(d) * np.linalg.norm(Rec[0]))
for c in rng.random((1500, 3)):
    pts.append(c @ Rec)
for p in pts:
    g = gamma_at(p)
    if g < best[0]: best = (g, p)
print('min Q/G over %d sampled Bloch wavevectors: %.5f at p=%s (frac=%s)' % (len(pts), best[0], np.round(best[1], 5), np.round(best[1] @ np.linalg.inv(Rec), 5)))
r = minimize(lambda q: gamma_at(q), best[1], method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-12})
print('local min after refinement: %.6f at p=%s' % (r.fun, np.round(r.x, 6)))
# long-wave limit along in-plane direction e_x with small |p|
for xi in [1e-2, 1e-3, 1e-4]:
    print('p = %g e_x: Q/G min = %.6f' % (xi, gamma_at(np.array([xi, 0, 0]))))
