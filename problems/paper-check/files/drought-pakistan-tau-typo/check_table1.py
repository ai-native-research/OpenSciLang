"""Consistency checks for Table 1 and Table 2 of Jamro et al. 2019, Appl. Sci. 9(21) 4588.
Inputs are transcribed by hand from the publisher HTML (CC BY 4.0). Requires numpy, scipy.
Run: python check_table1.py   (deterministic, seed fixed)"""
import numpy as np
from math import sqrt, pi
from scipy.stats import norm, rankdata

N = 114 * 12  # 1902-2015 monthly, paper states 3-month SPEI 1902-2015 (n not printed)

# Table 1 SPEI rows: zone: (p, tau, sen)
SPEI = {1: (5.05e-2, -2.84e-3, -9.91e-5), 2: (2.08e-12, 1.12e-1, 3.87e-4),
        3: (1.15e-18, 1.54e-1, 4.72e-4), 4: (7.32e-18, -1.49e-1, -4.96e-4),
        5: (8.72e-5, -3.83e-2, -1.34e-4)}
# Table 1 event rows (p, tau, sen) for severity, intensity, peak
EV = {'sev': {1: (5.86e-4, -7.63e-2, -2.47e-3), 2: (1.24e-3, 1.57e-1, 5.15e-3), 3: (1.70e-1, 5.04e-2, 1.90e-3),
              4: (1.34e-3, -1.64e-1, -7.73e-3), 5: (3.91e-1, -2.25e-2, -5.12e0)},
      'int': {1: (9.41e-1, -1.27e-3, -1.23e-5), 2: (8.18e-23, 1.63e-1, 1.30e-3), 3: (5.71e-1, -1.09e-2, -8.95e-5),
              4: (8.20e-14, -2.63e-1, -2.26e-3), 5: (2.11e-1, -3.32e-2, -2.25e-4)},
      'peak': {1: (1.92e-1, -2.15e-2, -2.73e-4), 2: (1.15e-30, 1.81e-1, 2.23e-3), 3: (9.24e-1, 2.10e-3, 2.49e-5),
               4: (9.08e-16, -2.68e-1, -3.26e-3), 5: (9.63e-4, -7.86e-2, -7.26e-4)}}

def mk_z(tau, n):
    S = tau * n * (n - 1) / 2
    var = n * (n - 1) * (2 * n + 5) / 18
    return (S - np.sign(S)) / sqrt(var)

def implied_factor(p, tau, n):
    """Hamed-Rao variance factor n/n* that would turn plain-MK Z into the reported two-sided p."""
    z_rep = norm.isf(p / 2)
    return (mk_z(tau, n) / z_rep) ** 2

print("== Check 1: SPEI rows, Sen/tau ratio vs weak-trend theory 3*sigma*sqrt(pi)/n ==")
print("theory (sigma=1, n=%d): %.3e" % (N, 3 * sqrt(pi) / N))
for z, (p, t, s) in SPEI.items():
    print("zone %d  sen/tau=%.3e  Z_MK=%.2f  p_MK=%.3g  reported p=%.3g  implied n/n*=%.3g"
          % (z, s / t, mk_z(t, N), 2 * norm.sf(abs(mk_z(t, N))), p, implied_factor(p, t, N)))
t_fix = -2.84e-2
print("zone 1 if tau=-2.84e-2: sen/tau=%.3e Z_MK=%.2f implied n/n*=%.3g"
      % (-9.91e-5 / t_fix, mk_z(t_fix, N), implied_factor(5.05e-2, t_fix, N)))

print("\n== Check 2: event rows, Sen/tau ratio within each variable ==")
for v, d in EV.items():
    print(v, "  ".join("z%d:%.3g" % (z, s / t) for z, (p, t, s) in d.items()))

# ---------- simulation controls ----------
def sen(x):
    n = len(x); i, j = np.triu_indices(n, 1)
    return np.median((x[j] - x[i]) / (j - i))

def mk_tau_S(x):
    n = len(x); S = 0
    for k in range(n - 1):
        S += np.sign(x[k + 1:] - x[k]).sum()
    return S / (n * (n - 1) / 2), S

def hamed_rao_factor(x, alpha=0.05):
    n = len(x); b = sen(x)
    r = rankdata(x - b * np.arange(n))
    r = r - r.mean()
    acf = np.array([np.sum(r[:n - k] * r[k:]) / np.sum(r * r) for k in range(1, n)])
    bound = norm.isf(alpha / 2) / sqrt(n)
    k = np.arange(1, n)
    sig = np.abs(acf) > bound
    return 1 + 2 / (n * (n - 1) * (n - 2)) * np.sum(((n - k) * (n - k - 1) * (n - k - 2) * acf)[sig])

rng = np.random.default_rng(20261227)
print("\n== Control: synthetic SPEI-3-like series (3-month moving mean of white noise, rescaled to sd 1), n=%d ==" % N)
for b in (4.7e-4, -1.0e-4, 0.0):
    e = rng.standard_normal(N + 2)
    m = np.convolve(e, np.ones(3) / 3, 'valid'); m = m / m.std()
    x = m + b * np.arange(N)
    tau, S = mk_tau_S(x); s = sen(x); f = hamed_rao_factor(x)
    z = mk_z(tau, N); zs = z / sqrt(f)
    print("true b=%+.1e  tau=%+.3e sen=%+.3e sen/tau=%s  Hamed-Rao n/n*=%.2f  p_MK=%.3g p_MMK=%.3g"
          % (b, tau, s, ("%.3e" % (s / tau)) if tau else "nan", f, 2 * norm.sf(abs(z)), 2 * norm.sf(abs(zs))))

print("\n== Error injection: multiply one tau by 0.1 or 10, does Check 1 flag it? ==")
for z, (p, t, s) in SPEI.items():
    if z == 1: continue
    others = [SPEI[k][2] / SPEI[k][1] for k in SPEI if k not in (1, z)]
    lo, hi = min(others), max(others)
    for f in (0.1, 10):
        r = s / (t * f)
        print("zone %d tau*%-4s ratio=%.3e  outside [%.2e, %.2e] x2 band: %s"
              % (z, f, r, lo, hi, not (lo / 2 <= r <= hi * 2)))
