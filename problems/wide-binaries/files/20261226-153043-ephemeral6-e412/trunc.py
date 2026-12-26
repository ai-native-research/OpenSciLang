"""Truncated thermal (e<=0.999) rise = full thermal (quadrature, tcut.py) minus the
e in (0.999,1] slice (Monte Carlo with explicit Kepler orbits, mc.sample machinery).
Checks the record's floating values 0.30435% (gamma=-0.5, x=0.05, u>1) and
0.02303% (gamma=-0.5, x=0.0075, u>1.2).
Usage: python trunc.py SEED
"""
import sys
import numpy as np
import mpmath as mp
import tcut
import mc

mp.mp.dps = 30
gam = -0.5
EMAX = 0.999
PHI = 1 - EMAX ** 2  # probability mass of e>0.999 under f(e)=2e

m0 = mp.quad(lambda R: R ** 1.5 * mp.sqrt(2 - R), [0, 2])


def full(x, d):
    return (float(tcut.num(mp.mpf(x), mp.mpf(d), mp.mpf(gam)) / m0),
            float(tcut.den(mp.mpf(x), mp.mpf(gam)) / m0))


def sample_hi(n):
    # e^2 uniform on (EMAX^2, 1)
    U = mc.rng.random(n)
    e = np.sqrt(EMAX ** 2 + PHI * U)
    M = mc.rng.random(n) * 2 * np.pi
    E = mc.kepler(M, e)
    assert np.max(np.abs(E - e * np.sin(E) - M)) < 1e-11
    q = np.sqrt(np.maximum(1 - e * e, 0))
    R = 1 - e * np.cos(E)
    pos = np.stack([np.cos(E) - e, q * np.sin(E), np.zeros(n)])
    vel = np.stack([-np.sin(E) / R, q * np.cos(E) / R, np.zeros(n)])
    w, x, y, z = mc.rng.normal(size=(4, n))
    s = np.sqrt(w * w + x * x + y * y + z * z); w, x, y, z = w / s, x / s, y / s, z / s
    Rm = np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                   [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                   [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
    P = np.einsum('ijn,jn->in', Rm, pos); V = np.einsum('ijn,jn->in', Rm, vel)
    g = np.hypot(P[0], P[1])
    return g, (V[0] ** 2 + V[1] ** 2) * g


if __name__ == '__main__':
    mc.rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
    # normalisation control: full-thermal MC E[g^{-1-gam}] vs quadrature den/m0
    g, u2 = mc.sample(1 << 22, 'thermal')
    print('control E[w] MC %.6f  quad %.6f' % (np.mean(g ** (-1 - gam)), full(0, 0)[1]))
    G, U2 = [], []
    for _ in range(8):
        a, b = sample_hi(1 << 22); G.append(a); U2.append(b)
    g = np.concatenate(G); u2 = np.concatenate(U2)
    for x, d, rec in [(0.05, 1.0, '0.30435%'), (0.0075, 1.44, '0.02303%')]:
        out = {}
        for xx in (0.0, x):
            w = np.where(g >= xx, g ** (-1 - gam), 0.0)
            hn, hd = PHI * np.mean(w * (u2 > d)), PHI * np.mean(w)
            # standard error of hn via batches
            bs = np.array_split(w * (u2 > d), 32); se = PHI * np.std([b.mean() for b in bs]) / np.sqrt(32)
            fn, fd = full(xx, d)
            out[xx] = ((fn - hn) / (fd - hd), fn / fd, hn, se, fn)
        rt = out[x][0] / out[0.0][0] - 1
        rf = out[x][1] / out[0.0][1] - 1
        # crude error: propagate hn SE at both points (treated as independent, conservative)
        err = np.hypot(out[x][3] / out[x][4], out[0.0][3] / out[0.0][4])
        print('x=%g thr=%.1f  full-thermal rise %.5f%%  truncated rise %.5f%% (+-%.5f%%)  record %s'
              % (x, np.sqrt(d), 100 * rf, 100 * rt, 100 * err, rec))
