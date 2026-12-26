#!/usr/bin/env python3
"""Corrected calibration and N_eff from the numbers printed in shell_analysis.log.

Supersedes three summary lines of shell_analysis.py:
 - z = d / sigma1_hat uses an estimated sigma1 (2M degrees of freedom), so under the
   Gaussian flat-spectrum model z ~ t_{2M} and z^2 ~ F(1, 2M), not N(0,1) / chi2_1;
 - N_eff and tau_0 use the temporal term s/sqrt(T) of 793e only, without the 0.004
   peak-interpolation term;
 - height-transfer factor 0.8-1.1 applied as a sensitivity scenario;
 - profile-reference scenario: the F(1, 2M) calibration assumes d = v1 - v_prof has
   variance sigma1^2; if the profile averages n independent snapshots the variance is
   (1 -+ 1/n) sigma1^2 (snapshot inside / independent of the averaging window).
Usage: python recalc.py   (no input files; values copied from shell_analysis.log)
"""
import numpy as np
from scipy import stats

CASES = 'BCDEFG'
T = np.array([192.9, 50.4, 45.1, 26.9, 18.2, 6.99])
d = np.array([0.09157, 0.02857, 0.12300, -0.18337, 0.00357, -0.06097])
P = np.array([7.42343, 7.97278, 8.38672, 8.69968, 9.09203, 9.40401])
SIG = {1: [0.1289, 0.0983, 0.0963, 0.0670, 0.0829, 0.0460],
       2: [0.1023, 0.0702, 0.0732, 0.0519, 0.0893, 0.0807],
       4: [0.1037, 0.0893, 0.0822, 0.0556, 0.0766, 0.0773],
       8: [0.1124, 0.0866, 0.0739, 0.0532, 0.0724, 0.0702],
       16: [0.0935, 0.0723, 0.0613, 0.0486, 0.0575, 0.0540]}

rng = np.random.default_rng(1)
NMC, CH = 1_000_000, 4
print('Calibration with estimated sigma1: z^2 ~ F(1, 2M); sum of 6 independent F(1, 2M)')
print('(Monte Carlo, %d x %d draws, seed 1; chi2_6 value assumes sigma1 known)' % (CH, NMC))
for M in (1, 2, 4, 8, 16):
    z = d / np.array(SIG[M])
    s = (z ** 2).sum()
    hits = 0
    for _ in range(CH):
        hits += (stats.f.rvs(1, 2 * M, size=(NMC, 6), random_state=rng).sum(1) >= s).sum()
    p = hits / (CH * NMC)
    se = np.sqrt(p * (1 - p) / (CH * NMC))
    zmax = np.abs(z).max()
    p1 = 2 * stats.t.sf(zmax, 2 * M)
    print('  M=%2d: sum z^2 = %.2f  p(F-sum) = %.4f +- %.4f  (chi2_6: %.4f);  max|z| = %.2f: '
          'two-sided t_%d p = %.4f, >=1 of 6: %.4f'
          % (M, s, p, se, stats.chi2.sf(s, 6), zmax, 2 * M, p1, 1 - (1 - p1) ** 6))

print('\nTemporal-only comparison (sigma_P,time = s/sqrt(T), s = 0.125 for S2, 0.0625 for S1; no 0.004 term)')
print('case  sigma1  s2/sqrtT  s1/sqrtT  0.6%P   N_eff S2 / S1 / 0.6%P     per unit T S2 / S1   tau0 = s^2/(2 sigma1^2) S2 / S1')
sig = np.array(SIG[4])
for i, c in enumerate(CASES):
    t2, t1 = 0.125 / np.sqrt(T[i]), 0.0625 / np.sqrt(T[i])
    pp = 0.006 * P[i]
    n2, n1, n6 = (sig[i] / t2) ** 2, (sig[i] / t1) ** 2, (sig[i] / pp) ** 2
    print('%s     %.4f  %.4f    %.4f    %.4f  %6.1f / %6.1f / %4.1f   %.2f / %.2f          %.2f / %.2f'
          % (c, sig[i], t2, t1, pp, n2, n1, n6, n2 / T[i], n1 / T[i],
             0.125 ** 2 / (2 * sig[i] ** 2), 0.0625 ** 2 / (2 * sig[i] ** 2)))

print('\nSensitivity scenario: peak sigma1 = f * shell sigma1 (M=4), f = 0.8 and 1.1')
for f in (0.8, 1.1):
    x = f * sig
    print('  f=%.1f: ' % f + '  '.join('%s %.4f%s' % (c, x[i], '' if x[i] >= 0.006 * P[i] else '(<0.6%P)')
                                     for i, c in enumerate(CASES))
          + ';  min over cases of f*sigma1 / (0.125/sqrt(T)) = %.2f' % (x / (0.125 / np.sqrt(T))).min())

print('\nProfile-reference scenario: profile = mean of n independent snapshots, n = N_eff under S2 / S1')
print('snapshot inside the average: Var d = (1 - 1/n) sigma1^2; independent of it: (1 + 1/n) sigma1^2')
print('z_i^2 / (1 -+ 1/n_i) compared with the sum of 6 independent F(1, 2M) (1e6 draws, seed 2)')
rng2 = np.random.default_rng(2)
for M in (4, 8):
    sig = np.array(SIG[M])
    z2 = (d / sig) ** 2
    ref = stats.f.rvs(1, 2 * M, size=(1_000_000, 6), random_state=rng2).sum(1)
    for lab, s_ in (('S2', 0.125), ('S1', 0.0625)):
        n = (np.array(SIG[4]) / (s_ / np.sqrt(T))) ** 2
        p_in = (ref >= (z2 / (1 - 1 / n)).sum()).mean()
        p_out = (ref >= (z2 / (1 + 1 / n)).sum()).mean()
        print('  M=%2d, n from %s: p(inside) = %.4f  p(independent) = %.4f' % (M, lab, p_in, p_out))
