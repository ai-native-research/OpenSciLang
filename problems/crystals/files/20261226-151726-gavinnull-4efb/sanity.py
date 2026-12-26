"""Sanity checks of the certificate ingredients (float, not part of the proof):
(a) Bloch formula vs a brute-force real-space sum on a periodic supercell;
(b) single-bond lower bound (2) sampled directly with V(r);
(c) exact PD test on known matrices; (d) continuity of the scaled form at xi -> 0."""
import numpy as np
import vhw_core as V

rng = np.random.default_rng(1)
bt = V.bond_table('harmonic', 5.46)
X = bt['X']; M = V.comp6_to_mat(bt['Mmid']); eps = bt['eps']; ijk = bt['ijk']
a, h = float(V.A_FR), float(V.H_FR)
P = np.array([[a, a / 2, 0], [0, a * np.sqrt(3) / 2, 0], [0, 0, 2 * h]])
d1 = np.array([a / 2, a * np.sqrt(3) / 6, h])

# lattice coordinates of each bond end: X = P l + eps d1
lat = np.rint(np.linalg.solve(P, (X - eps[:, None] * d1).T).T).astype(int)

# (a) supercell N, wavevector p = 2 pi P^{-T} m/N
N = np.array([5, 4, 3]); m = np.array([1, 2, 1])
p = 2 * np.pi * np.linalg.solve(P.T, m / N)
U = rng.normal(size=3) + 1j * rng.normal(size=3); o = rng.normal(size=3) + 1j * rng.normal(size=3)
cells = np.array([[i, j, k] for i in range(N[0]) for j in range(N[1]) for k in range(N[2])])


def field(l, s):
    x = l @ P.T + s * d1
    amp = U + (1j * o if s else -1j * o)
    return np.real(np.exp(1j * (x @ p))[:, None] * amp[None, :])


total = 0.0
for s in (0, 1):
    u0 = field(cells, s)
    for t in range(len(X)):
        sgn = 1 if s == 0 else -1          # bonds from B are -X
        e = int(eps[t])
        # end site: start (l,s) + sgn*X = P(l + sgn*lat) + (s + sgn*eps) d1, and s + sgn*eps is 0 or 1
        s_end = s + sgn * e
        l_end = cells + sgn * lat[t]
        v = field(l_end, s_end) - u0
        total += np.einsum('ni,ij,nj->', v, M[t], v)
direct = total / len(cells)
D, rad = V.eval_R2(np.array([p]), bt)
z = np.concatenate([U, o])
mode = np.real(np.conj(z) @ D[0] @ z)
print('(a) brute-force per-cell sum %.10f   2*Phi(p) %.10f   rel.diff %.2e' % (direct, 2 * mode, abs(direct - 2 * mode) / abs(direct)))

# (b) single-bond inequality sampled
def Vr(r):
    return r ** -12 - 2 * r ** -6


for br in ('fixed', 'expanded'):
    worst = np.inf
    bb = V.bond_table(br, 0.0)
    Mb = V.comp6_to_mat(bb['Mmid'])
    sel = list(np.where(bb['nn'])[0]) + list(rng.choice(np.where(~bb['nn'])[0], 400, replace=False))
    for t in sel:
        Xt = bb['X'][t]; r = np.linalg.norm(Xt); q = r * r; nn = bb['nn'][t]
        if br == 'fixed':
            rho = 0.125 if nn else 0.972 * 0.125 * bb['L'][t] / r
        n = 4000
        dirs = rng.normal(size=(n, 3)); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
        if br == 'fixed':
            rad_ = rho * r * rng.random(n) ** (1 / 3)
            rad_[:200] = rho * r
            v = dirs * rad_[:, None]
        else:
            # expanded: nn: t<=0.14, |v|<=0.14 r, and if X.v<0 then |v|<=0.05 r ; non-nn: X.v/q>=-0.08, |v|<=0.17 r
            lim = 0.14 if nn else 0.17
            v = dirs * (lim * r * rng.random(n) ** (1 / 3))[:, None]
            tt = v @ Xt / q
            keep = (tt <= 0.14) & ((tt >= 0) | (np.linalg.norm(v, axis=1) <= 0.05 * r)) if nn else (tt >= -0.08)
            v = v[keep]
        A_ = 2 * v @ Xt; B_ = (v * v).sum(1)
        wpq = -6 * q ** -7 + 6 * q ** -4
        lhs = Vr(np.linalg.norm(Xt + v, axis=1)) - Vr(r) - wpq * A_
        rhs = np.einsum('ni,ij,nj->n', v, Mb[t], v)       # = g B + k A^2  (c0 = 0)
        slack = (lhs - rhs) / np.maximum(B_, 1e-300) / q ** -7
        worst = min(worst, slack.min())
    print('(b) %s: min over samples of (LHS-RHS)/(|v|^2 q^-7) = %.3e  (>=0 expected)' % (br, worst))

# (b') control: an invalid support (g = w'(q), k = K0, i.e. the bare second-order term) must be violated
bb = V.bond_table('harmonic', 0.0)
Mb = V.comp6_to_mat(bb['Mmid'])
worst = np.inf
for t in np.where(bb['nn'])[0]:
    Xt = bb['X'][t]; r = np.linalg.norm(Xt); q = r * r
    dirs = rng.normal(size=(4000, 3)); dirs /= np.linalg.norm(dirs, axis=1)[:, None]
    v = dirs * (0.125 * r * rng.random(4000) ** (1 / 3))[:, None]
    A_ = 2 * v @ Xt; B_ = (v * v).sum(1)
    lhs = Vr(np.linalg.norm(Xt + v, axis=1)) - Vr(r) - (-6 * q ** -7 + 6 * q ** -4) * A_
    rhs = np.einsum('ni,ij,nj->n', v, Mb[t], v)
    worst = min(worst, ((lhs - rhs) / B_ / q ** -7).min())
print("(b') invalid support k=K0, g=w'(q), |v|<=r/8: min sampled slack = %.3e  (negative expected)" % worst)

# (c) exact PD test
print('(c) exact_pd(I)=%s  exact_pd(diag(1,-1e-6,..))=%s  exact_pd(1e-9 I, rad 1e-9)=%s' % (
    V.exact_pd(np.eye(6), np.zeros((6, 6)), 0.0),
    V.exact_pd(np.diag([1, -1e-6, 1, 1, 1, 1.0]), np.zeros((6, 6)), 0.0),
    V.exact_pd(1e-9 * np.eye(6), np.zeros((6, 6)), 1e-9)))

# (d) continuity at xi -> 0
n = np.array([0.75, 0.5, 1.0])
D0, _ = V.eval_R1(np.array([0.0]), n[None], bt)
D1, _ = V.eval_R1(np.array([2.0 ** -20]), n[None], bt)
print('(d) max |D~(2^-20,n) - D~(0,n)| = %.2e' % np.abs(D1 - D0).max())
