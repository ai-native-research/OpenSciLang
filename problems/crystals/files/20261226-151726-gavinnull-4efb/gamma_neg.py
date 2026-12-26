"""Upper bound for gamma (harmonic / NN ratio), numerical estimate of gamma, and negative controls."""
import math
import numpy as np
from fractions import Fraction as Fr
from mpmath import iv
import vhw_core as V

bQ = V.bond_table('harmonic', 0.0)
tcH = V.tail_constants('harmonic')
bG = dict(bQ)
nn = bQ['nn']
bG['Mmid'] = np.zeros_like(bQ['Mmid']); bG['Mmid'][nn, :3] = 1.0
bG['Mrad'] = np.zeros_like(bQ['Mmid']); bG['Mabs'] = bG['Mmid'].copy()

# tail of Q from above: v^T (Hess/2) v <= 6 r^-8 |v|^2  -> constants scale by 6/42
up1, up2 = tcH['b1'] * 6 / 42 * (1 + 1e-9), tcH['b2'] * 6 / 42 * (1 + 1e-9)


def gen_min(DQ, DG, T):
    Lc = np.linalg.cholesky(DG)
    Li = np.linalg.inv(Lc)
    w, Z = np.linalg.eigh(Li @ (DQ + T) @ Li.T)
    return w[0], Li.T @ Z[:, 0]


print('--- long-wave limit (xi = 0), min over directions of the generalized eigenvalue')
best = (9, None)
for th in np.linspace(0, np.pi / 2, 31):
    for ph in np.linspace(0, np.pi / 3, 21):
        n = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
        DQ, _ = V.eval_R1(np.array([0.0]), n[None], bQ)
        DG, _ = V.eval_R1(np.array([0.0]), n[None], bG)
        T = np.diag([up1] * 3 + [up2] * 3)
        lw, _ = gen_min(DQ[0], DG[0], 0 * T)
        if lw < best[0]:
            best = (lw, n)
print('finite sum r<=16 only: min ratio %.8f at n=%s' % (best[0], np.round(best[1], 3)))

# witness: small but nonzero wavevector p = xi*n, n = e_x (in-plane), with tail bounded from above
for xi in (2.0 ** -10, 2.0 ** -6):
    n = np.array([1.0, 0.0, 0.0])
    DQ, rQ = V.eval_R1(np.array([xi]), n[None], bQ)
    DG, rG = V.eval_R1(np.array([xi]), n[None], bG)
    T = np.diag([up1] * 3 + [up2] * 3)
    lw, z = gen_min(DQ[0], DG[0], T)
    z = z / np.abs(z).max()
    # rigorous evaluation with exact rationals: ratio <= (z^T DQ z + 6 rQ |z|_1^2 + z^T T z)/(z^T DG z - 6 rG |z|_1^2)
    zf = [Fr(float(x)) for x in z]
    q = lambda D: sum(zf[i] * Fr(float(D[i, j])) * zf[j] for i in range(6) for j in range(6))
    l1 = sum(abs(x) for x in zf)
    num = q(DQ[0]) + q(T) + Fr(float(rQ[0])) * l1 * l1
    den = q(DG[0]) - Fr(float(rG[0])) * l1 * l1
    ub = num / den
    print('witness xi=%g n=e_x: generalized eig (float) %.8f ; rigorous Q/G upper bound %.10f ; < 5.47: %s'
          % (xi, lw, math.ceil(ub * 10 ** 10) / 10 ** 10, ub < Fr(547, 100)))
    print('   amplitude (U~, o):', np.round(z, 5))
    # same vector with c0 = 5.47: Phi_Q + tail_up - 5.47 Phi_G must be negative
    val = q(DQ[0]) + q(T) - Fr(547, 100) * q(DG[0]) + Fr(float(rQ[0] + 5.47 * rG[0])) * l1 * l1
    print('   Q + tail_up - 5.47 G <= %.7f  (rounded up; negative => harmonic certificate with c0=5.47 impossible)'
          % (math.ceil(val * 10 ** 7) / 10 ** 7))

# numerical estimate of gamma including the tail, r <= 32 in float
print('--- numerical estimate including bonds 16<r<=32 (float, not rigorous)')
a, h = float(V.A_FR), float(V.H_FR)
ext = []
for k in range(-42, 43):
    for j in range(-115, 116):
        for i in range(-67, 68):
            if not V.is_site(i, j, k):
                continue
            x = np.array([a * i / 2, a * np.sqrt(3) * j / 6, h * k]); r2 = x @ x
            if 256 < r2 <= 1024:
                ext.append(x)
ext = np.array(ext); r = np.sqrt((ext ** 2).sum(1)); q_ = r * r
wp = -6 * q_ ** -7 + 6 * q_ ** -4; K0 = 21 * q_ ** -8 - 12 * q_ ** -5
Mext = np.zeros((len(ext), 6))
for c, (u, v) in enumerate([(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]):
    Mext[:, c] = 4 * K0 * ext[:, u] * ext[:, v] + (wp if u == v else 0)


def tail_extra(n, xi):
    nu = ext @ n
    eps = np.round(ext[:, 2] / h).astype(int) % 2
    if xi == 0:
        cUU, cUo, coo = nu ** 2 / 2, eps * nu, 2.0 * eps
    else:
        ph = xi * nu
        cUU = (1 - np.cos(ph)) / xi ** 2; cUo = eps * np.sin(ph) / xi; coo = 1 + (2 * eps - 1) * np.cos(ph)
    D = np.zeros((6, 6))
    D[:3, :3] = V.comp6_to_mat(cUU @ Mext); D[:3, 3:] = D[3:, :3] = V.comp6_to_mat(cUo @ Mext)
    D[3:, 3:] = V.comp6_to_mat(coo @ Mext)
    return D


for n in (np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([1.0, 0, 0.1]) / np.linalg.norm([1, 0, 0.1])):
    vals = []
    for xi in (0.0, 0.05, 0.1, 0.2):
        DQ, _ = V.eval_R1(np.array([xi]), n[None], bQ)
        DG, _ = V.eval_R1(np.array([xi]), n[None], bG)
        lw, _ = gen_min(DQ[0] + tail_extra(n, xi), DG[0], 0 * DQ[0])
        vals.append(round(lw, 6))
    print('n=%s  ratio at xi=0,0.05,0.1,0.2:' % np.round(n, 3), vals)

# coarse global scan (R2 region) with r<=16 only
pts = np.array([[x, y, z] for x in np.arange(-3.0, 3.01, 0.5) for y in np.arange(-3.5, 3.51, 0.5)
                for z in np.arange(0, 2.01, 0.5) if max(abs(x), abs(y), abs(z)) > 0.4])
DQ, _ = V.eval_R2(pts, bQ); DG, _ = V.eval_R2(pts, bG)
mins = [gen_min(DQ[t], DG[t], 0 * DQ[t])[0] for t in range(len(pts))]
print('coarse scan |p|_inf>=0.5 (r<=16): min ratio %.5f at p=%s' % (min(mins), pts[int(np.argmin(mins))]))

# ---------------- negative controls
print('--- negative controls')
bO = V.bond_table('old', 0.0)
n = np.array([1.0, 0, 0])
DO, rO = V.eval_R1(np.array([0.0]), n[None], bO)
z = np.array([0, 1.0, 0, -0.5, 0, 0])
print('old support (d=0.12, no (1+rho/2)^2), finite form at F=e_y e_x^T, o=-e_x/2: %.12f (rad %.1e)'
      % (z @ DO[0] @ z, rO[0]))
# d = 0.13: side condition of the far-bond monotonicity for bond (i,j,k)=(-2,-2,1), L=2
q = V.q_iv(-2, -2, 1); rho = iv.mpf('0.972') * iv.mpf('0.13') * 2 / iv.sqrt(q)
zz = 1 / (1 - rho)
print('d=0.13, bond (-2,-2,1): 2q^3 P6(z)/P12(z) =', (2 * q ** 3 * V.Pn(6, zz) / V.Pn(12, zz)))
q = V.q_iv(-2, -2, 1); rho = iv.mpf('0.972') * iv.mpf(1) / 8 * 2 / iv.sqrt(q)
zz = 1 / (1 - rho)
print('d=1/8 , same bond:               2q^3 P6(z)/P12(z) =', (2 * q ** 3 * V.Pn(6, zz) / V.Pn(12, zz)))
