#!/usr/bin/env python3
"""Synthetic controls for the low-mode periodogram estimator of Var(box mean).

Periodic Gaussian series on [0, L) with n points and two-sided spectral density
S(k) (convention: E|dz*sum x e^{-ikz}|^2 / L = S(k) for k != 0, and the box mean
has variance S(0)/L).  Mode amplitudes are drawn directly, *including* k = 0,
so the truth is S(0)/L analytically.  Estimator: mean of periodogram over
m = 1..M, divided by L.
Positive control: Lorentzian S(k) = 2 l / (1 + (k l)^2) with small l (flat near 0).
Negative controls: (a) large l (spectrum not flat over the first M modes);
(b) small l plus an extra variance only at k = 0 (global offset per realisation).
"""
import numpy as np

L, n, M, R = 15.0, 512, 4, 4000
rng = np.random.default_rng(2027)
k = 2 * np.pi * np.fft.rfftfreq(n, d=L / n)


def run(l, extra0=0.0):
    S = 2 * l / (1 + (k * l) ** 2)
    S0 = S[0] + extra0
    est = np.empty(R)
    means = np.empty(R)
    for r in range(R):
        # complex Gaussian modes with E|c_m|^2 = S_m * L (in dz-weighted DFT units)
        c = (rng.standard_normal(k.size) + 1j * rng.standard_normal(k.size)) * np.sqrt(S * L / 2)
        c[0] = rng.standard_normal() * np.sqrt(S0 * L)
        if n % 2 == 0:
            c[-1] = rng.standard_normal() * np.sqrt(S[-1] * L)
        x = np.fft.irfft(c / (L / n), n)
        means[r] = x.mean()
        F = np.fft.rfft(x - x.mean()) * (L / n)
        est[r] = (np.abs(F[1:M + 1]) ** 2 / L).mean() / L
    return S0 / L, means.var(), est.mean()


print('L=%g n=%d M=%d realisations=%d' % (L, n, M, R))
print('case                          truth S0/L   MC var(mean)   mean estimate   est/truth')
for lab, l, e in [('positive: l=0.2R', 0.2, 0.0), ('positive: l=0.05R', 0.05, 0.0),
                  ('negative a: l=1R', 1.0, 0.0), ('negative a: l=3R', 3.0, 0.0),
                  ('negative b: l=0.2R + k=0 spike', 0.2, 0.4)]:
    t, mc, es = run(l, e)
    print('%-30s %.5e  %.5e    %.5e     %.3f' % (lab, t, mc, es, es / t))
