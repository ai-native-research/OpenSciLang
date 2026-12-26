"""Monte Carlo from explicit 3-D Kepler orbits (independent of the isotropy argument).
Units a = GM = 1.  Weight g^{-1-gamma} with cut g >= x, as at fixed s.
Modes: thermal (e = sqrt(U)), thermal_trunc (e<=0.999), uniform_e, thermal_noR (uniform E, wrong).
Usage: python mc.py SEED [mode1,mode2,...]
"""
import sys
import numpy as np

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)


def kepler(M, e):
    E = M + 0.85 * e * np.sign(np.sin(M))  # Danby start
    for _ in range(100):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def sample(n, mode):
    U = rng.random(n)
    if mode == 'uniform_e':
        e = U
    elif mode == 'thermal_trunc':
        e = np.sqrt(U * 0.999 ** 2)
    else:
        e = np.sqrt(U)
    if mode == 'thermal_noR':
        E = rng.random(n) * 2 * np.pi  # wrong phase law (uniform eccentric anomaly)
    else:
        M = rng.random(n) * 2 * np.pi
        E = kepler(M, e)
        assert np.max(np.abs(E - e * np.sin(E) - M)) < 1e-11
    q = np.sqrt(1 - e * e)
    R = 1 - e * np.cos(E)
    pos = np.stack([np.cos(E) - e, q * np.sin(E), np.zeros(n)])
    vel = np.stack([-np.sin(E) / R, q * np.cos(E) / R, np.zeros(n)])
    # isotropic random rotation via unit quaternion
    w, x, y, z = rng.normal(size=(4, n))
    s = np.sqrt(w * w + x * x + y * y + z * z); w, x, y, z = w / s, x / s, y / s, z / s
    Rm = np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                   [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                   [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])
    P = np.einsum('ijn,jn->in', Rm, pos)
    V = np.einsum('ijn,jn->in', Rm, vel)
    # energy check: v^2 = 2/r - 1
    r = np.sqrt((P ** 2).sum(0))
    assert np.max(np.abs((V ** 2).sum(0) / (2 / r - 1) - 1)) < 1e-9
    g = np.hypot(P[0], P[1])
    u2 = (V[0] ** 2 + V[1] ** 2) * g
    return g, u2


def est(g, u2, gam, x, d):
    w = np.where(g >= x, g ** (-1 - gam), 0.0)
    y = w * (u2 > d)
    T = y.sum() / w.sum()
    n = len(w)
    se = np.sqrt(np.sum((y - T * w) ** 2)) / w.sum()
    return T, se


if __name__ == '__main__':
    n = 1 << 22
    cases = [(-0.5, 0.0), (-0.5, 0.049039), (-1.0, 0.0), (-1.0, 0.1), (-1.0, 0.5), (-2.0, 0.0)]
    modes = sys.argv[2].split(',') if len(sys.argv) > 2 else ['thermal', 'thermal_trunc', 'uniform_e', 'thermal_noR']
    for mode in modes:
        G, U2 = [], []
        for _ in range(4):
            g, u2 = sample(n, mode); G.append(g); U2.append(u2)
        g = np.concatenate(G); u2 = np.concatenate(U2)
        print('mode', mode, 'N', len(g), 'max u', np.sqrt(u2.max()))
        for gam, x in cases:
            for d in (1.0, 1.44):
                T, se = est(g, u2, gam, x, d)
                print('  gamma %5.2f x %.6f thr %.1f  T=%.6f +- %.6f' % (gam, x, np.sqrt(d), T, se))
