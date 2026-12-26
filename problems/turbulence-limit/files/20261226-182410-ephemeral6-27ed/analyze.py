#!/usr/bin/env python3
"""Independent analysis of single-snapshot shell variance vs long-time profile.

Usage: python -I analyze.py RED_DIR PROFILE_DIR [cases...]
Inputs: RED_DIR/{B..G}.npz from reduce_shell.py; PROFILE_DIR/Pipe_profiles_Retau*.dat.
Case parameters (Re_tau, T u_tau/R, shell r/R) are copied from the database
README (pipe/README.txt, read 2026-12-27).
"""
import sys, os
import numpy as np
from scipy import stats
from scipy.interpolate import CubicSpline

CASES = {  # name: (file tag, Re_tau, T u_tau/R, r/R)
    'B': ('500', 495.6, 192.9, 0.98228586),
    'C': ('1140', 1132.2, 50.4, 0.9921616),
    'D': ('2000', 1972.0, 45.1, 0.9955005),
    'E': ('3000', 3026.8, 26.9, 0.99700695),
    'F': ('6000', 6006.4, 18.2, 0.9985032),
    'G': ('12000', 12054.5, 6.99, 0.9993553),
}
LZ = 15.0
red, prof = sys.argv[1], sys.argv[2]
names = sys.argv[3:] or [c for c in CASES if os.path.exists(os.path.join(red, c + '.npz'))]


def profile(tag):
    a = np.loadtxt(os.path.join(prof, 'Pipe_profiles_Retau%s.dat' % tag), comments='%')
    return a[:, 0], a[:, 1], a[:, 3]


def peak3(y, v):
    m = (y >= 5) & (y <= 40)
    i = np.flatnonzero(m)[np.argmax(v[m])]
    x, f = y[i - 1:i + 2], v[i - 1:i + 2]
    c = np.polyfit(x, f, 2)
    yp = -c[1] / (2 * c[0])
    return yp, np.polyval(c, yp)


def periodogram_var(Q, M):
    """sigma^2 of the box mean of Q(z) on [0,L): S(0)/L, with S(0) estimated as the
    mean of the periodogram I_m = |dz sum (Q-Qbar) e^{-i k_m z}|^2 / L, m=1..M."""
    n = Q.size
    dz = LZ / n
    F = np.fft.rfft(Q - Q.mean()) * dz
    I = np.abs(F[1:M + 1]) ** 2 / LZ
    return I.mean() / LZ


rows = []
print('case  Re_tau  y+shell  v_prof    v1       d      d_rel%  Ubar-Uprof  P(3pt)  y_peak')
for c in names:
    tag, Re, T, r = CASES[c]
    R = np.load(os.path.join(red, c + '.npz'))
    nt, nz = int(R['nt']), int(R['nz'])
    N = nt * nz
    a1, a2 = R['a1'], R['a2']
    Ub = a1.sum() / N
    v1 = a2.sum() / N - Ub ** 2
    Q = a2 / nt - 2 * Ub * a1 / nt + Ub ** 2           # azimuthal mean of (U-Ubar)^2 per z
    c1, c2 = R['c1'], R['c2']
    Qt = c2 / nz - 2 * Ub * c1 / nz + Ub ** 2          # axial mean per theta
    b1, b2 = R['b1'], R['b2']
    nbk = N / b1.size
    Qb = b2 / nbk - 2 * Ub * b1 / nbk + Ub ** 2         # 32x32 block means of q
    y, U, uu = profile(tag)
    yp = (1 - r) * Re
    vprof = np.interp(yp, y, uu)
    vprof_cs = CubicSpline(y, uu)(yp)
    Uprof = np.interp(yp, y, U)
    d = v1 - vprof
    ypk, P = peak3(y, uu)
    # estimators of sigma1 (std of the box-mean of centred q, one snapshot)
    s_per = {M: np.sqrt(periodogram_var(Q, M)) for M in (1, 2, 4, 8, 16)}
    # theta direction: Qt(theta) periodic on 2*pi; box mean variance S_theta(0)/L_theta
    Lth = 2 * np.pi
    Ft = np.fft.rfft(Qt - Qt.mean()) * (Lth / nt)
    Ith = np.abs(Ft[1:9]) ** 2 / Lth / Lth
    s_th4 = np.sqrt(Ith[:4].mean())
    Fz = np.fft.rfft(Q - Q.mean()) * (LZ / nz)
    Iz = np.abs(Fz[1:9]) ** 2 / LZ / LZ
    s_pool = np.sqrt((Ith[:4].sum() + Iz[:4].sum()) / 8)
    # 2-D block (batch-means) estimators at several block sizes
    s_blk = {}
    for g in (32, 16, 8, 4):
        f = 32 // g
        Bm = Qb.reshape(g, f, g, f).mean((1, 3))
        s_blk[g] = np.sqrt(Bm.var(ddof=1) / Bm.size)
    rows.append(dict(c=c, Re=Re, T=T, yp=yp, vprof=vprof, vprof_cs=vprof_cs, v1=v1, d=d,
                     dU=Ub - Uprof, P=P, ypk=ypk, s=s_per, s_th4=s_th4, s_pool=s_pool, Ith=Ith, Iz=Iz, s_blk=s_blk,
                     sha=str(R['sha'])))
    print('%s  %7.1f  %6.3f  %.5f  %.5f  %+.5f  %+.3f  %+.4f  %.5f  %.3f' % (
        c, Re, yp, vprof, v1, d, 100 * d / vprof, Ub - Uprof, P, ypk))
    print('    cubic-spline v_prof %.5f (diff vs linear %+.1e); sha256 %s' % (vprof_cs, vprof_cs - vprof, R['sha']))
    print('    sigma1 periodogram M=1,2,4,8,16: ' + ' '.join('%.4f' % s_per[M] for M in (1, 2, 4, 8, 16)))
    print('    per-mode I/L^2 (sigma^2 if flat): z m=1..8: ' + ' '.join('%.2e' % x for x in Iz))
    print('                                      theta n=1..8: ' + ' '.join('%.2e' % x for x in Ith))
    print('    pooled z(m<=4)+theta(n<=4) sigma1 = %.4f' % s_pool)
    print('    sigma1 theta-periodogram n=1..4: %.4f ; 2-D batch means g=32,16,8,4: %s' % (
        s_th4, ' '.join('%.4f' % s_blk[g] for g in (32, 16, 8, 4))))

ds = np.array([r_['d'] for r_ in rows])
rel = np.array([r_['d'] / r_['vprof'] for r_ in rows])
k = len(ds)
print('\nempirical rms of d over %d cases: %.4f  (relative %.3f %%)' % (k, np.sqrt((ds ** 2).mean()), 100 * np.sqrt((rel ** 2).mean())))
lo, hi = np.sqrt(k * (ds ** 2).mean() / stats.chi2.ppf([0.975, 0.025], k))
print('  chi2_%d 95%% interval (normal, iid, zero-mean assumption): [%.4f, %.4f]' % (k, lo, hi))
lo, hi = np.sqrt(k * (rel ** 2).mean() / stats.chi2.ppf([0.975, 0.025], k))
print('  relative: [%.3f %%, %.3f %%]' % (100 * lo, 100 * hi))

rng = np.random.default_rng(12345)
print('\nz = d / sigma1_hat (periodogram M), sum z^2, MC tail vs sum of F(1,2M):')
for M in (1, 2, 4, 8, 16):
    z = np.array([r_['d'] / r_['s'][M] for r_ in rows])
    S = (z ** 2).sum()
    sim = stats.f.rvs(1, 2 * M, size=(400000, k), random_state=rng).sum(1)
    p = (sim >= S).mean()
    pchi = stats.chi2.sf(S, k)
    zmax = np.abs(z).max()
    p1 = 2 * stats.t.sf(zmax, 2 * M)
    print('  M=%2d  z=%s  sum z^2=%.2f  p(F)=%.3f  p(chi2_k)=%.3f  max|z|=%.2f two-sided t p=%.4f  any-of-%d p=%.3f' % (
        M, ' '.join('%+.2f' % x for x in z), S, p, pchi, zmax, p1, k, 1 - (1 - p1) ** k))

for lab, key, dof in (('theta n<=4', 's_th4', 8), ('pooled z+theta', 's_pool', 16)):
    z = np.array([r_['d'] / r_[key] for r_ in rows])
    S = (z ** 2).sum()
    sim = stats.f.rvs(1, dof, size=(400000, k), random_state=rng).sum(1)
    p1 = 2 * stats.t.sf(np.abs(z).max(), dof)
    print('  %-15s z=%s  sum z^2=%.2f  p(F(1,%d))=%.3f  max|z| t p=%.4f any-of-%d p=%.3f' % (
        lab, ' '.join('%+.2f' % x for x in z), S, dof, (sim >= S).mean(), p1, k, 1 - (1 - p1) ** k))

print('\ncomparison with 793e time terms s/sqrt(T): S2 s=0.125, S1 s=0.0625; 0.6%*P')
print('case sigma1(M=4)  S2     S1     0.6%P   sigma1>S2  Neff(S2) Neff(S1) Neff(0.6%P)')
for r_ in rows:
    s4 = r_['s'][4]
    S2 = 0.125 / np.sqrt(r_['T']); S1 = 0.0625 / np.sqrt(r_['T']); p6 = 0.006 * r_['P']
    print('%s    %.4f      %.4f %.4f %.4f  %s  %7.1f %7.1f %6.1f' % (
        r_['c'], s4, S2, S1, p6, s4 > S2, (s4 / S2) ** 2, (s4 / S1) ** 2, (s4 / p6) ** 2))

print('\nanisotropy of the lowest modes: ratio mean I_theta(n=1..4) / mean I_z(m=1..4)')
print('(under a common flat S near 0 and Gaussian modes, ratio ~ F(8,8))')
num = den = 0.0
for r_ in rows:
    a, b = r_['Ith'][:4].mean(), r_['Iz'][:4].mean()
    num += r_['Ith'][:4].sum(); den += r_['Iz'][:4].sum()
    rr = a / b
    p = 2 * min(stats.f.sf(rr, 8, 8), stats.f.cdf(rr, 8, 8))
    print('  %s ratio %.2f  two-sided p %.4f' % (r_['c'], rr, p))
kk = len(rows)
rr = num / den
p = 2 * min(stats.f.sf(rr, 8 * kk, 8 * kk), stats.f.cdf(rr, 8 * kk, 8 * kk))
print('  pooled over %d cases: ratio %.2f  F(%d,%d) two-sided p %.2e' % (kk, rr, 8 * kk, 8 * kk, p))

print('\nmatched wavelengths: theta n=2..4 (lambda 3.14-1.57 R) vs z m=4..8 (lambda 3.75-1.88 R); ratio ~ F(6,10)')
for r_ in rows:
    a, b = r_['Ith'][1:4].mean(), r_['Iz'][3:8].mean()
    rr = a / b
    p = 2 * min(stats.f.sf(rr, 6, 10), stats.f.cdf(rr, 6, 10))
    print('  %s ratio %.2f  two-sided p %.4f' % (r_['c'], rr, p))
