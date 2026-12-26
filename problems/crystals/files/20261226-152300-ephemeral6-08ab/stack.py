"""Independent check of the ABC/ABAB threshold for ideal-hollow triangular stacks.

Own derivation (not using the author's programs):
 2D Poisson summation over the triangular lattice P (side a, cell area A = sqrt3 a^2/2):
   sum_{x in P} (|x+u|^2+z^2)^-p = (1/A)[ pi/((p-1) z^(2p-2))
        + sum_{g != 0} cos(g.u) 2pi/Gamma(p) (|g|/(2z))^(p-1) K_{p-1}(|g| z) ].
 So F_p(z) = sum_x[(|x|^2+z^2)^-p - (|x+w|^2+z^2)^-p]
           = (1/A) sum_{g!=0} (1-cos g.w) 2pi/Gamma(p) (|g|/2z)^(p-1) K_{p-1}(|g|z).
 With V = s^-6 - 2 s^-3 (s = r^2): E_same - E_diff = F_6 - 2F_3, so G := 2F_3 - F_6
 is (different-site) - (same-site) energy for one atom and one whole layer at height z.
 Per atom, original minus alternating reference, summing each upward layer once:
   Delta = mean_i sum_{k>=2} c_{i,k} G(z_{i,k}),  c = 1[k even] - 1[sum of k signs = 0 mod 3].
"""
import sys, random, itertools
import mpmath as mp
import numpy as np
from scipy.special import kv, gamma

# reciprocal lattice of P: b1, b2 with |b| = 4pi/(sqrt3 a); g = n1 b1 + n2 b2,
# |g|^2 = (4pi/(sqrt3 a))^2 (n1^2 - n1 n2 + n2^2) for basis at 120 deg ... use explicit vectors.
def recip(a, nmax):
    v1 = np.array([a, 0.0]); v2 = np.array([a / 2, a * np.sqrt(3) / 2])
    M = np.array([v1, v2])
    B = 2 * np.pi * np.linalg.inv(M).T  # rows b1,b2 with v_i.b_j = 2pi delta
    w = (v1 + v2) / 3
    out = []
    for n1 in range(-nmax, nmax + 1):
        for n2 in range(-nmax, nmax + 1):
            if n1 == 0 and n2 == 0:
                continue
            g = n1 * B[0] + n2 * B[1]
            phase = (n1 + n2) % 3  # g.w = 2pi (n1+n2)/3
            if phase == 0:
                continue
            out.append(np.linalg.norm(g))
    return np.array(out)

_cache = {}
def Fp_float(p, z, a, nmax=12):
    key = (a, nmax)
    if key not in _cache:
        _cache[key] = recip(a, nmax)
    g = _cache[key]
    A = np.sqrt(3) / 2 * a * a
    return (1.5 / A) * np.sum(2 * np.pi / gamma(p) * (g / (2 * z)) ** (p - 1) * kv(p - 1, g * z))

def G_float(z, a):
    return 2 * Fp_float(3, z, a) - Fp_float(6, z, a)

def Fp_mp(p, z, a, nmax):
    a = mp.mpf(a); z = mp.mpf(z)
    A = mp.sqrt(3) / 2 * a * a
    s = mp.mpf(0)
    # |g|^2 for triangular reciprocal lattice: (4pi/(sqrt3 a))^2 (n1^2 + n1 n2 + n2^2) in a suitable basis;
    # we use the explicit dual basis from recip() in exact form: v1=(a,0), v2=(a/2, a sqrt3/2)
    # b1 = 2pi/a (1, -1/sqrt3), b2 = 2pi/a (0, 2/sqrt3): |n1 b1 + n2 b2|^2 = (2pi/a)^2 (n1^2 + (2n2-n1)^2/3)
    c = (2 * mp.pi / a) ** 2
    for n1 in range(-nmax, nmax + 1):
        for n2 in range(-nmax, nmax + 1):
            if (n1, n2) == (0, 0) or (n1 + n2) % 3 == 0:
                continue
            g = mp.sqrt(c * (n1 * n1 + mp.mpf((2 * n2 - n1) ** 2) / 3))
            s += 2 * mp.pi / mp.gamma(p) * (g / (2 * z)) ** (p - 1) * mp.besselk(p - 1, g * z)
    return mp.mpf(1.5) / A * s

def B_mp(a, l, nmax=10, K=30):
    tot = mp.mpf(0)
    for k in range(2, K + 1):
        c = (1 if k % 2 == 0 else 0) - (1 if k % 3 == 0 else 0)
        if c:
            z = k * mp.mpf(l)
            tot += c * (2 * Fp_mp(3, z, a, nmax) - Fp_mp(6, z, a, nmax))
    return tot

def delta(signs, hs, a, K=60):
    """per-atom energy of the periodic sequence minus its alternating reference."""
    N = len(signs)
    tot = 0.0
    for i in range(N):
        s = 0; z = 0.0
        for k in range(1, K + 1):
            s += signs[(i + k - 1) % N]; z += hs[(i + k - 1) % N]
            c = (1 if k % 2 == 0 else 0) - (1 if s % 3 == 0 else 0)
            if c:
                tot += c * G_float(z, a)
    return tot / N
