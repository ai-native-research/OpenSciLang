#!/usr/bin/env python3
"""Single-snapshot spread of the shell-averaged axial variance, cases B-G.

Usage: python shell_analysis.py NPZ_DIR PROFILE_DIR [Gx.npz radial_grid.dat]
NPZ_DIR holds B.npz ... G.npz from shell_stream.py; PROFILE_DIR holds
stat_new/Pipe_profiles_Retau{500,...,12000}.dat (file names only).
"""
import os, sys
import numpy as np
from scipy import stats

npzdir, profdir = sys.argv[1], sys.argv[2]
LZ = 15.0  # pipe length / R
# case, file tag, Re_tau (README table), T u_tau/R, shell r/R and y+ (README)
CASES = [('B', 500, 495.6, 192.9, 0.98228586, 8.78),
         ('C', 1140, 1132.2, 50.4, 0.9921616, 8.87),
         ('D', 2000, 1972.0, 45.1, 0.9955005, 8.87),
         ('E', 3000, 3026.8, 26.9, 0.99700695, 9.06),
         ('F', 6000, 6006.4, 18.2, 0.9985032, 9.00),
         ('G', 12000, 12054.5, 6.99, 0.9993553, 7.77)]
MS = (1, 2, 4, 8, 16)


def profile(tag):
    rows = []
    for line in open(os.path.join(profdir, 'Pipe_profiles_Retau%d.dat' % tag)):
        p = line.split()
        try:
            rows.append([float(x) for x in p])
        except ValueError:
            continue
    a = np.array([r for r in rows if len(r) == 8])
    return a


def peak(a):
    y, v = a[:, 0], a[:, 3]
    w = np.where((y >= 5) & (y <= 40))[0]
    i = w[np.argmax(v[w])]
    x, f = y[i - 1:i + 2], v[i - 1:i + 2]
    c = np.polyfit(x, f, 2)
    yv = -c[1] / (2 * c[0])
    return yv, np.polyval(c, yv)


print('Single-snapshot analysis of near-wall shells (U_z/u_tau, one snapshot per case)')
print('Spectral estimator: S(0) ~ mean of periodogram of Q(z) over axial modes m=1..M;'
      ' sigma1^2 = S(0)/L_z.  Q(z) = azimuthal mean of (U - shell mean)^2.')
res = {}
CASES = [c for c in CASES if os.path.exists(os.path.join(npzdir, c[0] + '.npz'))]
for name, tag, ret, T, r, ypr in CASES:
    d = np.load(os.path.join(npzdir, name + '.npz'))
    s, nth, nz = d['s'], int(d['nth']), int(d['nz'])
    N = nth * nz
    U = s[0].sum() / N
    m2 = s[1].sum() / N - U ** 2
    m4 =s[3].sum() / N - 4 * U * s[2].sum() / N + 6 * U ** 2 * s[1].sum() / N - 3 * U ** 4
    Q = s[1] / nth - 2 * U * s[0] / nth + U ** 2
    assert abs(Q.mean() - m2) < 1e-9 * m2
    dz = LZ / nz
    X = np.fft.rfft(Q - Q.mean())
    Sh = dz * np.abs(X) ** 2 / nz  # S_hat(m), m = 0..nz/2 ; Var(mean over L) ~ S(0)/L
    # profile comparison at the shell height
    a = profile(tag)
    yp_shell = (1 - r) * ret
    j = np.argmin(np.abs(a[:, 0] - yp_shell))
    yprow = a[j, 0]
    vprof = np.interp(yp_shell, a[:, 0], a[:, 3])  # linear interpolation to the shell height
    Uprof = np.interp(yp_shell, a[:, 0], a[:, 1])
    ypk, Pk = peak(a)
    print('\n== case %s (Re_tau %.1f, T u_tau/R %.2f, grid %d x %d, sha256 %s...)' % (name, ret, T, nth, nz, str(d['sha'])[:16]))
    print('  shell y+ = (1-r)Re_tau = %.4f (README %.2f); nearest profile row y+ = %.4f (rel diff %.1e)'
          % (yp_shell, ypr, yprow, abs(yprow - yp_shell) / yprow))
    print('  snapshot shell mean U+ = %.5f   profile U+ = %.5f   diff %.5f' % (U, Uprof, U - Uprof))
    print('  snapshot variance v1 = %.5f   profile <uz uz>+ = %.5f   diff d = %.5f (%.3f %%)'
          % (m2, vprof, m2 - vprof, 100 * (m2 - vprof) / vprof))
    mono = a[:, 0] < 12  # U+ and variance increase monotonically here
    yU = np.interp(U, a[mono, 1], a[mono, 0])
    yv = np.interp(m2, a[mono, 3], a[mono, 0])
    print('  profile height matching snapshot U: y+ = %.4f ; matching snapshot variance: y+ = %.4f (shell %.4f)'
          % (yU, yv, yp_shell))
    print('  flatness of u_z\' = %.3f ; theta-duplicate max diff %.1e' % (m4 / m2 ** 2, float(d['dupmax'])))
    print('  near-wall peak (3-pt quad, profile) y+ = %.3f, P = %.5f' % (ypk, Pk))
    row = {'v1': m2, 'vprof': vprof, 'd': m2 - vprof, 'T': T, 'ret': ret, 'P': Pk, 'U': U, 'Uprof': Uprof}
    print('  low axial modes: lambda_z/R, S_hat(m)/L_z (= single-snapshot sigma^2 if S flat):')
    print('   ' + '  '.join('m%d: %.2f %.3e' % (m, LZ / m, Sh[m] / LZ) for m in range(1, 9)))
    for M in MS:
        S0 = Sh[1:M + 1].mean()
        sig = np.sqrt(S0 / LZ)
        lo = np.sqrt(S0 * 2 * M / stats.chi2.ppf(0.975, 2 * M) / LZ)
        hi = np.sqrt(S0 * 2 * M / stats.chi2.ppf(0.025, 2 * M) / LZ)
        row['sig_M%d' % M] = (sig, lo, hi)
        print('  M=%2d: sigma1 = %.4f  (chi2 95%% [%.4f, %.4f])  rel %.3f %%  -> time-avg bound sigma_P <= sigma1'
              % (M, sig, lo, hi, 100 * sig / m2))
    # block estimator
    out = []
    for nb in (3, 5, 6, 10, 15, 30):
        L = nz // nb
        bm = Q[:L * nb].reshape(nb, L).mean(1)
        out.append('nb=%d(l=%.1fR): %.4f' % (nb, LZ / nb, np.sqrt(bm.var(ddof=1) / nb)))
    print('  block estimator sqrt(var(block means)/nb): ' + '  '.join(out))
    # 2-D low-mode check: azimuthal modes n>=1 of q at lowest axial modes
    mq = (d['mu2'] - 2 * U * d['mu'])[:, 1:5]  # n = 1..4, per z row
    Xq = np.fft.fft(mq, axis=0)
    Lth = 2 * np.pi * r
    # S2D(n,m) = dth*dz |X|^2/(Nth Nz); Var(area mean) ~ S2D(0,0)/(Lth Lz);  S2D(0,m)=Lth*Sh(m)
    S2 = (Lth / nth) * dz * np.abs(Xq) ** 2 / (nth * nz)
    ring = [Lth * Sh[1], S2[0, 0], S2[1, 0], S2[nz - 1, 0]]  # (0,1),(1,0),(1,1),(1,-1)
    sig2d = np.sqrt(np.mean(ring) / (Lth * LZ))
    print('  2-D check: S2D at (n,m)=(0,1),(1,0),(1,1),(1,-1) / (L_th L_z) = ' +
          ', '.join('%.3e' % (x / (Lth * LZ)) for x in ring) + ' -> sigma1(first ring) = %.4f' % sig2d)
    row['sig2d'] = sig2d
    res[name] = row

print('\n== Summary (M = 4 spectral estimate; z = d / sigma1)')
print('case  Re_tau   v1-vprof   sigma1(M=4) [95%]          z     sigma1/v1   S2(793e)  S1(793e)  0.6%*P')
zs = []
for name, *_ in CASES:
    r = res[name]
    sig, lo, hi = r['sig_M4']
    z = r['d'] / sig
    zs.append(z)
    s1 = np.sqrt(0.0625 ** 2 / r['T'] + 0.004 ** 2)
    s2 = np.sqrt(0.125 ** 2 / r['T'] + 0.004 ** 2)
    print('%s  %8.1f  %+.5f   %.4f [%.4f, %.4f]   %+.2f   %.3f %%    %.4f    %.4f    %.4f'
          % (name, r['ret'], r['d'], sig, lo, hi, z, 100 * sig / r['v1'], s2, s1, 0.006 * r['P']))
# NOTE: s1/s2 below include the 0.004 peak-interpolation term; recalc.py redoes N_eff with s/sqrt(T) only.
print('implied number of effectively independent snapshots N_eff = (sigma1/sigma_P)^2 if sigma_P were S2 / S1 / 0.6%*P:')
for name, *_ in CASES:
    r = res[name]
    sig = r['sig_M4'][0]
    s1 = np.sqrt(0.0625 ** 2 / r['T'] + 0.004 ** 2)
    s2 = np.sqrt(0.125 ** 2 / r['T'] + 0.004 ** 2)
    print('  %s: %.1f / %.1f / %.1f   (per unit T u_tau/R: %.2f / %.2f)' % (
        name, (sig / s2) ** 2, (sig / s1) ** 2, (sig / (0.006 * r['P'])) ** 2, (sig / s2) ** 2 / r['T'], (sig / s1) ** 2 / r['T']))
rel = np.array([res[n]['d'] / res[n]['vprof'] for n, *_ in CASES])
absd = np.array([res[n]['d'] for n, *_ in CASES])
k = len(rel)
for lab, x in (('relative d/vprof', rel), ('absolute d', absd)):
    rms = np.sqrt(np.mean(x ** 2))
    print('direct (model-free) single-snapshot spread, %s: rms over %d cases = %.5f, chi2_%d 95%% [%.5f, %.5f]'
          % (lab, k, rms, k, rms * np.sqrt(k / stats.chi2.ppf(.975, k)), rms * np.sqrt(k / stats.chi2.ppf(.025, k))))
zs = np.array(zs)
# NOTE: chi2_6 treats sigma1_hat as known; recalc.py uses z^2 ~ F(1, 2M) instead.
print('sum z^2 = %.2f over %d cases (chi2_%d central 95%%: %.2f-%.2f; upper-tail p = %.4f)' % (
    (zs ** 2).sum(), k, k, stats.chi2.ppf(.025, k), stats.chi2.ppf(.975, k), stats.chi2.sf((zs ** 2).sum(), k)))
for M in MS:
    z = np.array([res[n]['d'] / res[n]['sig_M%d' % M][0] for n, *_ in CASES])
    print('  M=%2d: z = %s, sum z^2 = %.2f' % (M, ' '.join('%+.2f' % x for x in z), (z ** 2).sum()))

print('\n== Controls for the spectral estimator (synthetic periodic AR(1)-type series, N=4096 on L=15, 2000 realisations, seed 1)')
rng = np.random.default_rng(1)
Nn, R_ = 4096, 2000
dzz = LZ / Nn
kk = 2 * np.pi * np.fft.rfftfreq(Nn, d=dzz)
for ell, off in ((0.2, 0.0), (1.0, 0.0), (3.0, 0.0), (1.0, 1.0)):
    amp = np.sqrt(2 * ell / (1 + (kk * ell) ** 2))  # Lorentzian spectrum: S(0) = 2*ell (unit variance)
    w = (rng.standard_normal((R_, kk.size)) + 1j * rng.standard_normal((R_, kk.size))) / np.sqrt(2)
    w[:, 0] = rng.standard_normal(R_)
    Xs = amp * w * np.sqrt(Nn / dzz)
    Xs[:, 0] = 0.0
    q = np.fft.irfft(Xs, n=Nn, axis=1)
    true0 = 2 * ell / LZ  # Var(box mean) if the k=0 mode follows the same spectrum
    # the k=0 mode does not enter the estimator; 'off' adds variance carried by k=0 only,
    # analytically in the denominator (the generated series have zero mean)
    Xh = np.fft.rfft(q, axis=1)
    Sh_ = dzz * np.abs(Xh) ** 2 / Nn
    est = Sh_[:, 1:5].mean(1) / LZ
    print('  ell=%.1fR, extra k=0 variance = %.1f x S(0)/L: mean est sigma1^2 / true Var(mean) = %.3f'
          % (ell, off, est.mean() / (true0 + off * true0)))

if len(sys.argv) > 4:
    gx = np.load(sys.argv[3])
    rg = np.loadtxt(sys.argv[4], comments='#')
    rc = rg[:, 2]
    ret = 12054.5
    yp = (1 - rc) * ret
    var, modes, nth = gx['var'], gx['modes'], int(gx['nth'])
    # azimuthal periodogram of q per ring: Sq(n) = |modes|^2/nth^2 = squared Fourier coefficient
    c2 = np.abs(modes) ** 2 / nth ** 2
    print('\n== Case G cross-section (one snapshot, sha256 %s...): height transfer of large-scale q fluctuations' % str(gx['sha'])[:16])
    a = profile(12000)
    for target in (7.77, 9.0, 12.0, 15.13, 20.0):
        j = np.argmin(np.abs(yp - target))
        vp = np.interp(yp[j], a[:, 0], a[:, 3])
        e = c2[j, 1:9].sum()
        print('  y+=%.3f: ring var %.4f (profile %.4f), flatness %.3f, sum_{n=1..8}|q_n|^2 = %.4e, rel = %.4e'
              % (yp[j], var[j], vp, gx['flat'][j], e, e / var[j] ** 2))
    j9 = np.argmin(np.abs(yp - 7.77)); j15 = np.argmin(np.abs(yp - 15.13))
    print('  shell-radius ring: j = %d, r/R = %.7f (shell file r = 0.9993553)' % (j9 + 1, rc[j9]))
    gp = os.path.join(npzdir, 'G.npz')
    if os.path.exists(gp):  # same snapshot 00137: the ring should equal one axial row of the shell
        g = np.load(gp)
        nthg = int(g['nth'])
        rm = g['s'][0] / nthg
        rv = g['s'][1] / nthg - rm ** 2
        k = int(np.argmin(np.abs(rm - gx['mean'][j9]) + np.abs(rv - gx['var'][j9])))
        print('  best-matching shell row k=%d: row mean %.10f vs ring %.10f; row var %.10f vs ring %.10f'
              % (k + 1, rm[k], gx['mean'][j9], rv[k], gx['var'][j9]))
        print('  |q-mode| ring vs row (n=1..4): ' + ', '.join('%.6g/%.6g' % (
            abs(gx['modes'][j9, n]), abs(g['mu2'][k, n] - 2 * rm[k] * g['mu'][k, n])) for n in range(1, 5)))
    for nmax in (4, 8, 16, 32):
        rel = (c2[j15, 1:nmax + 1].sum() / var[j15] ** 2) / (c2[j9, 1:nmax + 1].sum() / var[j9] ** 2)
        ab = c2[j15, 1:nmax + 1].sum() / c2[j9, 1:nmax + 1].sum()
        print('  n=1..%2d: ratio of absolute q-mode energy (y+15/y+7.8) = %.3f (sqrt %.3f); relative (/var^2) = %.3f (sqrt %.3f)'
              % (nmax, ab, np.sqrt(ab), rel, np.sqrt(rel)))
