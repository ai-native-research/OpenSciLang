"""Own Ewald-type evaluation of the Lennard-Jones energy per atom of a periodic arrangement.
V(r) = r^-12 - 2 r^-6, each pair once.  r^-6 part: Ewald splitting with the incomplete gamma function.
r^-12 part: direct sum to RC12 plus continuum tail (tail ~1e-7, its error far smaller)."""
import math, itertools
import numpy as np
from scipy.special import erfc

RC12 = 9.0


def gamma_neg32(y):
    """Upper incomplete gamma Gamma(-3/2, y), y > 0, by downward recurrence from Gamma(1/2, y)."""
    g = math.sqrt(math.pi) * erfc(np.sqrt(y))
    a = 0.5
    for _ in range(2):
        a -= 1
        g = (g - y ** a * np.exp(-y)) / a
    return g


def lattice_shifts(L, radius):
    binv = np.linalg.inv(L)
    reach = np.ceil(radius * np.linalg.norm(binv, axis=0)).astype(int) + 1
    rng = [np.arange(-k, k + 1) for k in reach]
    return np.array(np.meshgrid(*rng, indexing="ij")).reshape(3, -1).T.astype(float)


def sums(L, f):
    """Return (A12, A6): energy per atom at scale s is A12 s^-12 - 2 A6 s^-6, where A_k = (1/2N) sum' r^-k."""
    n = len(f)
    f = f - np.floor(f)
    vol = abs(np.linalg.det(L))
    pos = f @ L
    # r^-12 direct
    sh = lattice_shifts(L, RC12)
    d = (f[None, :, None, :] - f[:, None, None, :] + sh[None, None, :, :]) @ L
    r2 = np.einsum("ijsk,ijsk->ijs", d, d).ravel()
    r2 = r2[r2 > 1e-20]
    a12 = np.sum(np.where(r2 <= RC12 ** 2, r2 ** -6.0, 0.0)) + n * 4 * math.pi * (n / vol) * RC12 ** -9 / 9
    # r^-6 Ewald
    alpha = 2.25
    rc = math.sqrt(50 / alpha)
    sh = lattice_shifts(L, rc)
    d = (f[None, :, None, :] - f[:, None, None, :] + sh[None, None, :, :]) @ L
    r2 = np.einsum("ijsk,ijsk->ijs", d, d).ravel()
    r2 = r2[(r2 > 1e-20) & (alpha * r2 < 50)]
    x = alpha * r2
    real = np.sum(np.exp(-x) * (1 + x + x * x / 2) / r2 ** 3)
    G = 2 * math.pi * np.linalg.inv(L).T      # rows: reciprocal vectors
    gmax = math.sqrt(4 * alpha * 50)
    m = lattice_shifts(G, gmax)
    g = m @ G
    g2 = np.einsum("sk,sk->s", g, g)
    keep = (g2 > 1e-20) & (g2 / (4 * alpha) <= 50)
    g, g2 = g[keep], g2[keep]
    phase = g @ pos.T
    s2 = np.cos(phase).sum(1) ** 2 + np.sin(phase).sum(1) ** 2
    y = g2 / (4 * alpha)
    recip = math.pi ** 1.5 / vol * np.sum((g2 / 4) ** 1.5 * gamma_neg32(y) * s2) / 2.0
    recip += math.pi ** 1.5 / vol * n * n * alpha ** 1.5 / (1.5 * 2.0)
    a6 = real + recip - n * alpha ** 3 / 6
    return a12 / (2 * n), a6 / (2 * n)


def best(L, f):
    """Lowest energy per atom over all scales. The cell is first scaled to volume 0.65 per atom."""
    t = (0.65 * len(f) / abs(np.linalg.det(L))) ** (1 / 3)
    a12, a6 = sums(L * t, f)
    a12, a6 = a12 * t ** 12, a6 * t ** 6
    return -a6 * a6 / a12, (a12 / a6) ** (1 / 6)
