"""Independent real-space LSWT check. Does not use the A_k, B_k formulas.
Each spin i has classical direction s_i = +-z (from Q). Local frame R_i = I (up) or
rotation by pi about x (down). Si = R_i S'_i with S'x = sqrt(S/2)(a+a^dag),
S'y = -i sqrt(S/2)(a - a^dag), S'z = S - n.  Si.Sj = S'_i^T (R_i^T R_j) S'_j is expanded to
quadratic order numerically; a field h*n_i (local) gaps the Goldstone modes.
Ground state <n_i> from Colpa's Cholesky method."""
import numpy as np, sys
from lsw import AB

def bonds(L, dup=False):
    out = []
    for x in range(L):
        for y in range(L):
            i = x*L + y
            out += [(i, ((x+1) % L)*L + y, "J1"), (i, x*L + (y+1) % L, "J1"),
                    (i, ((x+1) % L)*L + (y+1) % L, "J2"), (i, ((x+1) % L)*L + (y-1) % L, "J2")]
    if dup: out.append(out[0])
    return out

def spins(L, state):
    s = np.empty(L*L)
    for x in range(L):
        for y in range(L):
            s[x*L+y] = (-1)**(x+y) if state == "neel" else (-1)**x
    return s

def build(L, state, g, h, S=0.5, dup=False):
    N = L*L; s = spins(L, state)
    R = [np.eye(3) if si > 0 else np.diag([1., -1., -1.]) for si in s]
    H = np.zeros((2*N, 2*N), complex); const = 0.0
    c = np.sqrt(S/2)
    # linear ops as {(site, dag): coef}
    lin = lambda i: [{(i, 0): c, (i, 1): c}, {(i, 0): -1j*c, (i, 1): 1j*c}]
    row = lambda op, N=N: op[0] + (N if op[1] == 0 else 0)   # Psi^dag index: a^dag_i -> i, a_i -> i+N
    col = lambda op, N=N: op[0] + (N if op[1] == 1 else 0)   # Psi index:     a_i -> i, a^dag_i -> i+N
    def addn(i, coef):            # coef * n_i = coef/2 (a^dag a + a a^dag) - coef/2
        nonlocal const
        H[i, i] += coef; H[i+N, i+N] += coef; const -= coef/2
    for i, j, t in bonds(L, dup):
        J = 1.0 if t == "J1" else g
        M = J*R[i].T @ R[j]
        const += M[2, 2]*S*S
        addn(i, -S*M[2, 2]); addn(j, -S*M[2, 2])
        li, lj = lin(i), lin(j)
        for a in range(2):
            for b in range(2):
                for X, cx in li[a].items():
                    for Y, cy in lj[b].items():
                        co = M[a, b]*cx*cy
                        H[row(X), col(Y)] += co
                        H[row(Y), col(X)] += co
    for i in range(N): addn(i, h)
    return H, const

def colpa(H):
    N = H.shape[0]//2
    K = np.linalg.cholesky(H).conj().T     # H = K^dag K  (raises if not positive definite)
    s3 = np.diag(np.r_[np.ones(N), -np.ones(N)])
    W = K @ s3 @ K.conj().T
    lam, U = np.linalg.eigh(W)
    idx = np.argsort(-lam); lam, U = lam[idx], U[:, idx]
    T = np.linalg.solve(K, U*np.sqrt(np.abs(lam)))
    G = T @ np.diag(np.r_[np.ones(N), np.zeros(N)]) @ T.conj().T   # <Psi Psi^dag>
    n = np.real(np.diag(G)[N:])
    return n, lam[:N]

def kformula(L, state, g, h, S=0.5):
    k = 2*np.pi*np.arange(L)/L
    kx, ky = np.meshgrid(k, k, indexing="ij")
    A, B = AB(state, g, kx, ky, S); A = A + h
    return np.mean(0.5*(A/np.sqrt(A*A - B*B) - 1))

if __name__ == "__main__":
    worst = 0
    for state, gs in [("neel", [0.0, 0.2, 0.35]), ("col", [0.6, 1.0, 2.0])]:
        for L in (4, 6, 8):
            for g in gs:
                for h in (0.05, 0.3):
                    H, _ = build(L, state, g, h)
                    n, _ = colpa(H)
                    nk = kformula(L, state, g, h)
                    d = abs(n.mean() - nk); worst = max(worst, d)
                    print(f"{state:4s} L={L} g={g:4.2f} h={h:4.2f} <n>real={n.mean():.15f} k-formula={nk:.15f} diff={d:.1e} site-spread={n.max()-n.min():.1e}")
    print("worst diff", worst)
    print("== negative controls ==")
    H, _ = build(6, "col", 1.0, 0.3, dup=True); n, _ = colpa(H)
    print("duplicate J1 bond, col L=6 g=1 h=0.3: real", n.mean(), "formula", kformula(6, "col", 1.0, 0.3), "diff", abs(n.mean()-kformula(6, "col", 1.0, 0.3)))
    # wrong formula: swap cos kx <-> cos ky in B only
    k = 2*np.pi*np.arange(6)/6; kx, ky = np.meshgrid(k, k, indexing="ij")
    A, _ = AB("col", 1.0, kx, ky); A = A + 0.3; Bw = 2*0.5*np.cos(ky)*(1 + 2*1.0*np.cos(kx))
    H, _ = build(6, "col", 1.0, 0.3); n, _ = colpa(H)
    print("wrong B (kx<->ky in B only): formula", np.mean(0.5*(A/np.sqrt(A*A-Bw*Bw)-1)), "real", n.mean())
    for g in (0.3, 0.45):
        try:
            colpa(build(8, "col", g, 0.05)[0]); print("col g=%.2f h=0.05: Cholesky OK (unexpected)" % g)
        except np.linalg.LinAlgError:
            print("col g=%.2f h=0.05: not positive definite (collinear state unstable), as expected" % g)
    try:
        colpa(build(8, "neel", 0.7, 0.05)[0]); print("neel g=0.7: Cholesky OK (unexpected)")
    except np.linalg.LinAlgError:
        print("neel g=0.70 h=0.05: not positive definite, as expected")
