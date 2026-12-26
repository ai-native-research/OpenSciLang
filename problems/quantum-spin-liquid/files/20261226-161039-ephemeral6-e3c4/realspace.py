"""Independent check of A_k,B_k: generic real-space Holstein-Primakoff expansion of every bond
around a given classical configuration, bosonic Bogoliubov (Colpa) diagonalisation on an LxL torus,
staggered field h to gap the Goldstone modes. Compare <a^dag a> with the k-sum formula on the same grid."""
import numpy as np, scipy.linalg as sl
from lswt import f_ratio

def frames(nvec):
    n = nvec/np.linalg.norm(nvec)
    t = np.array([0,1.0,0]) if abs(n[1])<0.9 else np.array([1.0,0,0])
    e1 = np.cross(t, n); e1/=np.linalg.norm(e1); e2 = np.cross(n, e1)
    return e1, e2, n

def build(L, g, h, S=0.5, dup_bond=False, wrong_sign=False):
    N = L*L; idx = lambda x,y: (x%L)*L + (y%L)
    dirs = [np.array([0,0,1.0]) if (x+y)%2==0 else np.array([0,0,-1.0]) for x in range(L) for y in range(L)]
    F = [frames(d) for d in dirs]
    bonds = []
    for x in range(L):
        for y in range(L):
            i = idx(x,y)
            bonds += [(i, idx(x+1,y), 1.0), (i, idx(x,y+1), 1.0),
                      (i, idx(x+1,y+1), g), (i, idx(x+1,y-1), g)]
    if dup_bond: bonds.append(bonds[0])
    # quadratic form: H2 = sum A_ij a_i^dag a_j + (1/2) sum (B_ij a_i a_j + h.c.)
    Am = np.zeros((N,N), complex); Bm = np.zeros((N,N), complex)
    # transverse: S^x'=sqrt(S/2)(a+a^dag), S^y'=-i sqrt(S/2)(a-a^dag) => S_perp = sqrt(S/2)(u a + u* a^dag), u=e1 - i e2
    for i,j,J in bonds:
        e1i,e2i,ni = F[i]; e1j,e2j,nj = F[j]
        if wrong_sign: J = -J
        nn = ni@nj
        Am[i,i] += -J*S*nn; Am[j,j] += -J*S*nn
        ui = e1i - 1j*e2i; uj = e1j - 1j*e2j
        c = J*S/2
        # (u_i a_i + u_i^* a_i^dag).(u_j a_j + u_j^* a_j^dag)
        Bm[i,j] += c*(ui@uj); Bm[j,i] += c*(ui@uj)       # a_i a_j terms (sym, then 1/2 convention)
        Am[i,j] += c*(np.conj(ui)@uj); Am[j,i] += c*(ui@np.conj(uj))
    # staggered field along classical direction: -h S n_i . S_i -> +h a^dag a (pinning)
    Am += h*np.eye(N)
    M = np.block([[Am, Bm], [Bm.conj(), Am.conj()]])
    return M, N

def colpa_density(M, N):
    eta = np.diag(np.r_[np.ones(N), -np.ones(N)])
    K = np.linalg.cholesky(M + 1e-14*np.eye(2*N))   # M = K K^dag, requires positive definite
    Kd = K.conj().T
    w, U = np.linalg.eigh(Kd @ eta @ K)
    order = np.argsort(-w); w = w[order]; U = U[:, order]
    E = eta @ np.diag(w)
    T = np.linalg.solve(Kd, U @ np.sqrt(np.abs(np.diag(w)))[:, :] if False else U @ np.diag(np.sqrt(np.abs(w))))
    # columns of T: first N positive modes. a = U_ a b + V_ ... ; <a_i^dag a_i> = sum_n |T[N+i, n]|^2 for positive modes
    V = T[N:, :N]
    return np.real(np.einsum('in,in->i', V.conj(), V)).mean(), w[:N]

def ksum(L, g, h, S=0.5):
    k = 2*np.pi*np.arange(L)/L
    kx, ky = np.meshgrid(k, k, indexing='ij')
    c1, c2 = np.cos(kx), np.cos(ky)
    A = 4*S*(1 - g*(1-c1*c2)) + h; B = 4*S*0.5*(c1+c2)
    return 0.5*(np.mean(A/np.sqrt(A*A-B*B)) - 1)

if __name__ == '__main__':
    for L in (4, 6, 8):
        for g in (0.0, 0.2, 0.35):
            for h in (0.05, 0.3):
                M, N = build(L, g, h)
                d, w = colpa_density(M, N)
                print(f"L={L} g={g} h={h}: realspace <n>={d:.12f}  ksum={ksum(L,g,h):.12f}  diff={d-ksum(L,g,h):.1e}")
    # negative controls
    M, N = build(6, 0.2, 0.3, dup_bond=True); d,_ = colpa_density(M, N)
    print("dup bond: realspace", d, "ksum", ksum(6,0.2,0.3))
    M, N = build(6, 0.2, 0.3)
    try:
        Mw, N = build(6, 0.0, 0.3, wrong_sign=True); colpa_density(Mw, N); print("wrong sign: no failure?!")
    except np.linalg.LinAlgError as e:
        print("wrong-sign J (ferro around Neel): Cholesky fails -> classical state not a minimum:", e)
