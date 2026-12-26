"""Independent re-check of the lj-hcp-waves positivity certificates (own code, own covering).

Conventions (derived independently, see record):
  A sites P l, B sites P l + d1, P = (a e1, a e2, 2h ez), d1 = (a/2, sqrt3 a/6, h).
  Bond from an A site: X = (a i/2, sqrt3 a j/6, h k), integers (i,j,k); eps = k mod 2 (cross bond).
  Bloch mode with positional phase: u(x_s) = e^{ip.x_s} (U -+ i o)  (A: -, B: +).
  Per-mode quadratic form  Phi = sum_{X from A} blk(phi,eps) (x) M_X,  phi = p.X,
     blk = [[1-cos, eps sin], [eps sin, 1+(2eps-1)cos]]   (real symmetric 6x6)
  i.e. Phi = (1/4) sum over directed bonds from both atoms of |Delta|_M^2.
  Single-bond matrices M_X = (g - c0*nn) I + 4 k X X^T.
All certificate inequalities: mpmath interval arithmetic for scalars, float64 with explicit
a-priori error radii for the big sums, and exact integer (Bareiss) positive-definiteness tests.
"""
import numpy as np
import mpmath as mp
from mpmath import iv
from fractions import Fraction as Fr
from collections import deque

iv.prec = 160
mp.mp.prec = 160

A_S, H_S = '0.971273859360120079', '0.792930158304216437'
DEL = Fr(1, 10 ** 15)            # parameter box half-width used here (wider than the record's 1e-18)
A_FR, H_FR = Fr(A_S), Fr(H_S)
A_IV = iv.mpf(A_S) + iv.mpf(['-1e-15', '1e-15'])
H_IV = iv.mpf(H_S) + iv.mpf(['-1e-15', '1e-15'])
S3_IV = iv.sqrt(iv.mpf(3))
R_CUT = 16
U64 = 2.0 ** -53


def gamma(n):
    """Higham's gamma_n: |fl(sum of N terms) - sum| <= gamma_{N-1} sum|t| for ANY summation order."""
    return n * U64 / (1 - n * U64)

NN_A = [(2, 0, 0), (-2, 0, 0), (1, 3, 0), (-1, -3, 0), (-1, 3, 0), (1, -3, 0),
        (1, 1, 1), (-1, 1, 1), (0, -2, 1), (1, 1, -1), (-1, 1, -1), (0, -2, -1)]
NN_B = NN_A[:6] + [(-1, -1, 1), (1, -1, 1), (0, 2, 1), (-1, -1, -1), (1, -1, -1), (0, 2, -1)]


def is_site(i, j, k):
    c = k % 2
    if (j - c) % 3:
        return False
    l2 = (j - c) // 3
    return (i - l2 - c) % 2 == 0


def enum_bonds():
    """All nonzero bonds from an A site with |X| <= 16, decided with exact rational bounds."""
    alo, ahi, hlo, hhi = A_FR - DEL, A_FR + DEL, H_FR - DEL, H_FR + DEL
    out = []
    for k in range(-21, 22):
        for j in range(-58, 59):
            for i in range(-34, 35):
                if (i, j, k) == (0, 0, 0) or not is_site(i, j, k):
                    continue
                n = 3 * i * i + j * j
                qhi = ahi * ahi * n / 12 + hhi * hhi * k * k
                if qhi <= 256:
                    out.append((i, j, k))
                    continue
                qlo = alo * alo * n / 12 + hlo * hlo * k * k
                if qlo <= 256:
                    raise RuntimeError('ambiguous bond %r' % ((i, j, k),))
    # completeness: |a i/2|<=16 -> |i|<=32.95 ; |sqrt3 a j/6|<=16 -> |j|<=57.1 ; |h k|<=16 -> |k|<=20.2
    return out


def graph_dist(bonds, box=(52, 92, 30)):
    """BFS in the nearest-neighbour graph (restricted to a box: every found path is a real path,
    so the distances are valid upper bounds; they are also checked against a closed form)."""
    start = (0, 0, 0)
    dist = {start: 0}
    dq = deque([start])
    need = set(bonds)
    found = 0
    while dq and found < len(need):
        s = dq.popleft()
        steps = NN_A if s[2] % 2 == 0 else NN_B
        for st in steps:
            t = (s[0] + st[0], s[1] + st[1], s[2] + st[2])
            if abs(t[0]) > box[0] or abs(t[1]) > box[1] or abs(t[2]) > box[2] or t in dist:
                continue
            dist[t] = dist[s] + 1
            if t in need:
                found += 1
            dq.append(t)
    return [dist[b] for b in bonds]


# ---------------------------------------------------------------- scalar single-bond functions
def Dn(n, q, y):
    s = 0
    for j in range(1, n + 1):
        s += (n + 1 - j) * q ** (-(n + 2 - j)) * y ** (-j)
    return s


def Kfun(q, y):
    return Dn(6, q, y) - 2 * Dn(3, q, y)


def wp(q):
    return -6 * q ** -7 + 6 * q ** -4


def K0f(q):
    return 21 * q ** -8 - 12 * q ** -5


def Pn(n, z):
    return sum(j * (n + 1 - j) * z ** (j - 1) for j in range(1, n + 1))


def q_iv(i, j, k):
    return A_IV ** 2 * (3 * i * i + j * j) / 12 + H_IV ** 2 * (k * k)


def coeffs(branch, i, j, k, L):
    """Return (g, kk, info) intervals for the single-bond lower bound V(|X+v|)-V-w'A >= g B + kk A^2.
    Raises if a side condition of the single-bond argument fails."""
    q = q_iv(i, j, k)
    nn = (L == 1)
    K0 = K0f(q)
    one = iv.mpf(1)
    if branch == 'harmonic':
        return wp(q), K0
    if branch == 'fixed':
        d = iv.mpf(1) / 8
        if nn:
            rho = beta = d
        else:
            r = iv.sqrt(q)
            bound = iv.mpf('0.972') * d * L / r
            rho = beta = iv.mpf(bound.b)       # upper endpoint, as a point interval
    elif branch == 'expanded':
        if nn:
            rho, beta = iv.mpf('0.14'), iv.mpf('0.05')
        else:
            rho, beta = iv.mpf('0.08'), iv.mpf('0.17')
    elif branch == 'old':     # lj-four style support without the (1+rho/2)^2 factor, d=0.12
        d = iv.mpf('0.12')
        if nn:
            rho = beta = d
        else:
            r = iv.sqrt(q)
            rho = beta = iv.mpf((iv.mpf('0.972') * d * L / r).b)
    else:
        raise ValueError(branch)
    if nn:
        fac = one if branch == 'old' else (1 + rho / 2) ** 2
        kk = fac * Kfun(q, q * (1 + rho) ** 2)
        # side conditions (section 3, re-derived): q<1, 0<kk<K0, 4[q(1+rho)^2]^3 < 13
        ok = (q.b < 1) and (kk.a > 0) and ((K0 - kk).a > 0) and ((4 * (q * (1 + rho) ** 2) ** 3).b < 13)
    else:
        kk = (1 - rho / 2) ** 2 * Kfun(q, q * (1 - rho) ** 2)
        z = 1 / (1 - rho)
        ok = ((5 * q ** 3).a > 14) and ((4 * (q * (1 - rho) ** 2) ** 3).a > 7) and \
             ((2 * q ** 3 * Pn(6, z) - Pn(12, z)).a > 0) and (K0.b < 0) and ((K0 - kk).a > 0)
    if not ok:
        raise RuntimeError('side condition fails for bond %r branch %s' % ((i, j, k), branch))
    mu = kk * K0 / (K0 - kk)
    g = wp(q) - mu * beta ** 2 * q
    return g, kk


def bond_table(branch, c0):
    """Arrays for all bonds: integer (i,j,k), eps, nn, M mid (6 comps), M radius, |M| upper (6 comps)."""
    bonds = enum_bonds()
    L = graph_dist(bonds)
    groups = {}
    Mmid = np.zeros((len(bonds), 6)); Mrad = np.zeros((len(bonds), 6)); Mabs = np.zeros((len(bonds), 6))
    for t, ((i, j, k), l) in enumerate(zip(bonds, L)):
        key = (3 * i * i + j * j, k * k, l)
        if key not in groups:
            groups[key] = coeffs(branch, i, j, k, l)
        g, kk = groups[key]
        nn = (l == 1)
        gp = g - (c0 if nn else 0)
        X = [A_IV * i / 2, A_IV * S3_IV * j / 6, H_IV * k]
        tq = 4 * kk
        comps = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
        q = q_iv(i, j, k)
        lam_t = abs(gp)                    # transverse eigenvalue magnitude
        lam_r = abs(gp + tq * q)           # radial eigenvalue magnitude
        lt, lr = float(lam_t.b) * (1 + 1e-12), float(lam_r.b) * (1 + 1e-12)
        Xf = np.array([float(x.mid) for x in X]); qf = float(Xf @ Xf)
        for c, (u, v) in enumerate(comps):
            m = tq * X[u] * X[v] + (gp if u == v else 0)
            mid = float(m.mid)
            Mmid[t, c] = mid
            Mrad[t, c] = float(m.delta) / 2 + abs(mid) * 2 * U64 + 1e-300
            Mabs[t, c] = (lt if u == v else 0) + (lr - lt) * Xf[u] * Xf[v] / qf
        # inflate |M| slightly to absorb rounding of the unit vector
        Mabs[t, :3] += 1e-12 * (lt + lr)
    ijk = np.array(bonds, dtype=np.int64)
    eps = (ijk[:, 2] % 2).astype(float)
    nnf = (np.array(L) == 1)
    Xf = np.stack([float(A_FR) * ijk[:, 0] / 2, float(A_FR) * np.sqrt(3) * ijk[:, 1] / 6,
                   float(H_FR) * ijk[:, 2]], axis=1)
    return dict(ijk=ijk, eps=eps, nn=nnf, L=np.array(L), X=Xf, r=np.sqrt((Xf ** 2).sum(1)),
                Mmid=Mmid, Mrad=Mrad, Mabs=Mabs, ngroups=len(groups))


def comp6_to_mat(c):
    """(..., 6) -> (..., 3, 3)"""
    m = np.empty(c.shape[:-1] + (3, 3))
    m[..., 0, 0] = c[..., 0]; m[..., 1, 1] = c[..., 1]; m[..., 2, 2] = c[..., 2]
    m[..., 0, 1] = m[..., 1, 0] = c[..., 3]
    m[..., 0, 2] = m[..., 2, 0] = c[..., 4]
    m[..., 1, 2] = m[..., 2, 1] = c[..., 5]
    return m


# ---------------------------------------------------------------- tail constants (intervals)
def tail_constants(branch, eta=iv.mpf(1) / 20):
    b = iv.mpf('0.48'); R = iv.mpf(R_CUT)
    L = lambda s: 3 / (b ** 3 * (s - 3) * (R - b) ** (s - 3))
    if branch == 'harmonic':
        C = iv.mpf(42)
    else:
        th = iv.mpf('0.18')
        C = 2 * ((1 - th) ** -6 - 1 - 6 * th) / th ** 2
    L6, L8 = L(6), L(8)
    crude = 2 * C * L8                                   # Phi_tail >= -crude (|U|^2+|o|^2)
    b1 = C * (1 + eta) * L6 / 6                          # coefficient of |p|^2 |U|^2 (or ||F||^2)
    b2 = 2 * C * (1 + 1 / eta) * L8                      # coefficient of |o|^2
    up = lambda x: float(x.b) * (1 + 1e-12)
    return dict(C=up(C), L6=up(L6), L8=up(L8), crude=up(crude), b1=up(b1), b2=up(b2))


# ---------------------------------------------------------------- phase tables
IMAX, JMAX, KMAX = 34, 58, 21
_A_MP = mp.mpf(A_S); _H_MP = mp.mpf(H_S); _S3 = mp.sqrt(3)


def half_tables(p):
    """Tables of exp(i m alpha) for the half-phase bases; p: three python floats (exact binary)."""
    px, py, pz = (mp.mpf(x) for x in p)
    out = []
    for base, M in ((px * _A_MP / 4, IMAX), (py * _S3 * _A_MP / 12, JMAX), (pz * _H_MP / 2, KMAX)):
        e = mp.expj(base)
        tab = np.empty(2 * M + 1, dtype=complex)
        z = mp.mpc(1)
        tab[M] = 1.0
        for m in range(1, M + 1):
            z = z * e
            tab[M + m] = complex(z)
            tab[M - m] = complex(z.conjugate())
        out.append(tab)
    return out


def half_phase(ps, bt):
    """e^{i p.X/2} for a batch of vertices ps (nv,3); returns (nv, nb) complex and error bound (nv, nb)."""
    ijk = bt['ijk']
    nv = len(ps)
    E = np.empty((nv, len(ijk)), dtype=complex)
    for v, p in enumerate(ps):
        tx, ty, tz = half_tables(p)
        E[v] = tx[ijk[:, 0] + IMAX] * ty[ijk[:, 1] + JMAX] * tz[ijk[:, 2] + KMAX]
    pn = np.sqrt((np.asarray(ps) ** 2).sum(1))[:, None]
    # table rounding 3*sqrt2*2^-53, two complex products ~ 2*4u, parameter box: |p||dX|/2 with |dX|<=2e-15 r
    err = 1.5e-15 + pn * bt['r'][None, :] * 1.0e-15
    return E, err


# ---------------------------------------------------------------- evaluators
def eval_R2(ps, bt):
    """Unscaled Phi(p) at vertices ps (nv,3). Returns (nv,6,6) float and entry radius (nv,)."""
    E, e = half_phase(ps, bt)
    S, C = E.imag, E.real
    eps = bt['eps'][None, :]
    cUU = 2 * S * S
    cUo = eps * 2 * S * C
    coo = np.where(eps > 0, 2 * C * C, 2 * S * S)
    errc = 5 * e + 6 * U64 * 2           # absolute error of each coefficient (|coef|<=2)
    return _assemble(cUU, cUo, coo, errc, errc * eps, errc, bt, cmax=2.0)


def eval_R1(xi, ns, bt):
    """Scaled Phi~(xi, n) = S Phi(xi n) S, S = diag(I/xi, I).  xi: (nv,), ns: (nv,3)."""
    xi = np.asarray(xi, float); ns = np.asarray(ns, float)
    nv = len(xi)
    X = bt['X']; eps = bt['eps'][None, :]
    nu = ns @ X.T                           # (nv, nb)
    nuerr = np.sqrt((ns ** 2).sum(1))[:, None] * bt['r'][None, :] * 3e-15
    cUU = np.empty_like(nu); cUo = np.empty_like(nu); coo = np.empty_like(nu)
    eUU = np.empty_like(nu); eUo = np.empty_like(nu); eoo = np.empty_like(nu)
    z = xi == 0
    if z.any():
        cUU[z] = nu[z] ** 2 / 2; eUU[z] = np.abs(nu[z]) * nuerr[z] + nuerr[z] ** 2 + 4 * U64 * cUU[z]
        cUo[z] = (eps * nu)[z]; eUo[z] = (eps * nuerr)[z]
        coo[z] = 2 * np.broadcast_to(eps, nu.shape)[z]; eoo[z] = 0
    nz = ~z
    if nz.any():
        ps = xi[nz, None] * ns[nz]
        E, e = half_phase(ps, bt)
        S, Cc = E.imag, E.real
        x = xi[nz, None]
        cUU[nz] = 2 * S * S / x ** 2
        cUo[nz] = (eps * 2 * S * Cc / x)
        coo[nz] = np.where(eps > 0, 2 * Cc * Cc, 2 * S * S)
        # |S| <= xi |nu|/2 (+e) ;  d(2S^2)= 4|S| e + 2e^2
        absS = np.minimum(np.abs(S), 1.0)
        eUU[nz] = (4 * absS * e + 2 * e * e) / x ** 2 + 8 * U64 * cUU[nz]
        eUo[nz] = eps * ((2 * (absS + 1) * e + 2 * e * e) / x + 8 * U64 * np.abs(cUo[nz]))
        eoo[nz] = 5 * e + 12 * U64
    cmax = None
    return _assemble(cUU, cUo, coo, eUU, eUo, eoo, bt, cmax=cmax)


def _assemble(cUU, cUo, coo, eUU, eUo, eoo, bt, cmax):
    Mm, Mr, Ma = bt['Mmid'], bt['Mrad'], bt['Mabs']
    nb = Mm.shape[0]
    gam = (nb + 4) * U64 / (1 - (nb + 4) * U64)
    absMm = np.abs(Mm)
    blocks = []
    rad = np.zeros(cUU.shape[0])
    for c, ec in ((cUU, eUU), (cUo, eUo), (coo, eoo)):
        B = c @ Mm                                            # (nv, 6)
        ac = np.abs(c)
        r = ac @ Mr + ec @ absMm + gam * (ac @ absMm)
        rad = np.maximum(rad, r.max(1))
        blocks.append(comp6_to_mat(B))
    nv = cUU.shape[0]
    D = np.empty((nv, 6, 6))
    D[:, :3, :3] = blocks[0]; D[:, :3, 3:] = blocks[1]; D[:, 3:, :3] = blocks[1]; D[:, 3:, 3:] = blocks[2]
    return D, rad * 1.02 + 1e-300


# ---------------------------------------------------------------- exact PD test
def exact_pd(Dmat, req, rad, s=40):
    """Prove Dtrue - req > 0 where |Dtrue - Dmat|_ij <= rad. Dmat, req: 6x6 float arrays."""
    n = Dmat.shape[0]
    scale = 2 ** s
    sigma = n * (rad + 2.0 ** (-s))          # op-norm bound of all entrywise errors (rounding <= 2^-s-1 twice)
    shift = int(np.ceil(sigma * scale)) + 2
    Z = [[int(round(Dmat[i, j] * scale)) - int(round(req[i, j] * scale)) - (shift if i == j else 0)
          for j in range(n)] for i in range(n)]
    # symmetrize exactly (Dmat symmetric by construction; req symmetric)
    for i in range(n):
        for j in range(i):
            if Z[i][j] != Z[j][i]:
                raise RuntimeError('asymmetric')
    # Bareiss: leading principal minors
    M = [row[:] for row in Z]
    prev = 1
    for kx in range(n):
        piv = M[kx][kx]
        if piv <= 0:
            return False
        for i in range(kx + 1, n):
            for j in range(kx + 1, n):
                num = M[i][j] * piv - M[i][kx] * M[kx][j]
                qq, rr = divmod(num, prev)
                if rr:
                    raise RuntimeError('Bareiss remainder')
                M[i][j] = qq
        prev = piv
    return True


def lam_min(D):
    return np.linalg.eigvalsh(D)[..., 0]
