"""Lattice sums for the standard two-parameter HCP family (in-plane edge 1).

Squared distance from a centre: s = p/3 + q*x, with q = k^2 (layer k),
p = (u^2+u*v+v^2)/3, u = 3i+e, v = 3j+e, e = k mod 2.
S_m(x) = sum over all other points of s^-m;  A = S_3, B = S_6, P = -A^2/(2B).

Ewald split (written independently for this record):
  Gamma(m) s^-m = int_0^inf z^(m-1) e^(-z s) dz, cut at z = alpha.
  real part:  sum e^(-alpha s) T_{m-1}(alpha s) s^-m,  T_n(y) = sum_{i<=n} y^i/i!
  reciprocal: [2 pi^1.5 alpha^(m-1.5) / (V (m-1.5)) - alpha^m/m + NZ] / (m-1)!,
              V = sqrt(3)*sqrt(x) (cell of the Bravais lattice, 2 points per cell).
This file is the float (numpy) version used for exploration only.
"""
import math
import numpy as np


def groups(R2, xmin):
    """All (p, k>=0, multiplicity) with p/3 + k^2*xmin <= R2, origin excluded.
    Multiplicity counts +k and -k together."""
    kmax = int(math.isqrt(int(R2 / xmin))) + 1
    out = {}
    imax = int(2 * math.sqrt(R2) + 3)
    rng = np.arange(-imax, imax + 1)
    I, J = np.meshgrid(rng, rng, indexing="ij")
    for k in range(0, kmax + 1):
        if k * k * xmin > R2:
            break
        e = k % 2
        u = 3 * I + e
        v = 3 * J + e
        p = (u * u + u * v + v * v) // 3
        sel = p <= 3 * (R2 - k * k * xmin)
        pv = p[sel]
        if k == 0:
            pv = pv[pv > 0]
        vals, cnt = np.unique(pv, return_counts=True)
        mult = 1 if k == 0 else 2
        for a, c in zip(vals.tolist(), cnt.tolist()):
            out[(a, k)] = out.get((a, k), 0) + mult * c
    keys = sorted(out)
    P = np.array([a for a, _ in keys], dtype=np.int64)
    K = np.array([b for _, b in keys], dtype=np.int64)
    M = np.array([out[t] for t in keys], dtype=np.int64)
    return P, K, M


def T(n, y):
    s = np.zeros_like(y)
    term = np.ones_like(y)
    for i in range(n + 1):
        if i > 0:
            term = term * y / i
        s = s + term
    return s


def sums(x, G, alpha=0.125, R2=400.0):
    """Return dict with S3,S6 and their first two x-derivatives (float)."""
    P, K, M = G
    q = (K * K).astype(float)
    s = P / 3.0 + q * x
    sel = s <= R2
    s, q, M = s[sel], q[sel], M[sel].astype(float)
    ex = np.exp(-alpha * s)
    out = {}
    V = math.sqrt(3.0) * math.sqrt(x)
    for m in (3, 6):
        f = math.factorial(m - 1)
        r0 = np.sum(M * ex * T(m - 1, alpha * s) * s ** (-m))
        r1 = -np.sum(M * q * m * ex * T(m, alpha * s) * s ** (-m - 1))
        r2 = np.sum(M * q * q * m * (m + 1) * ex * T(m + 1, alpha * s) * s ** (-m - 2))
        Kc = 2 * math.pi ** 1.5 * alpha ** (m - 1.5) / (math.sqrt(3.0) * (m - 1.5))
        g0 = (Kc / math.sqrt(x) - alpha ** m / m) / f
        g1 = (-0.5 * Kc * x ** -1.5) / f
        g2 = (0.75 * Kc * x ** -2.5) / f
        out[m] = (r0 + g0, r1 + g1, r2 + g2)
    return out


def Pfun(x, G, **kw):
    o = sums(x, G, **kw)
    A, A1, A2 = o[3]
    B, B1, B2 = o[6]
    P = -A * A / (2 * B)
    P1 = -A * A1 / B + A * A * B1 / (2 * B * B)
    P2 = A * A * B2 / (2 * B * B) - A * A2 / B - (A1 * B - A * B1) ** 2 / B ** 3
    return P, P1, P2


if __name__ == "__main__":
    G = groups(400.0, 0.5)
    print("groups", len(G[0]))
    for x in (0.60, 2 / 3, 0.73):
        print(x, Pfun(x, G))
    # cross-check: the result must not depend on the Ewald split alpha
    for alpha in (0.1, 0.125, 0.15):
        print("alpha", alpha, Pfun(2 / 3, G, alpha=alpha))
