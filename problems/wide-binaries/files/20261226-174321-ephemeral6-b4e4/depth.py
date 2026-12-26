"""Line-of-sight depth term of the perspective velocity difference in wide binaries.

Conventions: velocities km/s, separations au, distances pc (converted to au internally).
Exact vector geometry, no small-angle approximation. Both stars share one 3D velocity V
(the spurious term only); orbital motion is added separately in kepler_u().
Proper motion of star i: mu_i = (V - (V.n_i) n_i) / d_i  (a 3D tangent vector / distance).
Estimated sky velocity difference with a common distance d_c:
    dv = d_c (mu_2 - mu_1), projected onto the tangent plane at the midpoint direction n_m.
E = same calculation with z = 0 (equal-distance term, ce24's D2).
Z = |dv(z) - dv(z=0)|  (depth part, what remains after an exact V_r based correction of E).
"""
import numpy as np

AU_PER_PC = 206264.806247
GM_SUN = 1.32712440018e20  # m^3 s^-2
AU_M = 1.495978707e11


def vcirc(M, s_au):
    return np.sqrt(GM_SUN * M / (s_au * AU_M)) / 1e3  # km/s


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def iso(rng, n):
    return unit(rng.normal(size=(n, 3)))


def tangent_basis(n, rng):
    """random unit tangent vector e at each n."""
    a = rng.normal(size=n.shape)
    e = a - np.sum(a * n, axis=1, keepdims=True) * n
    return unit(e)


def spurious(n1, e, s_au, z_au, d_pc, V, dc="d1", own=False):
    """Return sky-plane spurious velocity difference vectors (n,3) and the angle."""
    d1 = d_pc * AU_PER_PC
    P1 = d1[:, None] * n1 if np.ndim(d1) else d1 * n1
    s_au = np.broadcast_to(s_au, (n1.shape[0],))[:, None]
    z_au = np.broadcast_to(z_au, (n1.shape[0],))[:, None]
    P2 = P1 + s_au * e + z_au * n1
    dd1 = np.linalg.norm(P1, axis=1, keepdims=True)
    dd2 = np.linalg.norm(P2, axis=1, keepdims=True)
    m1, m2 = P1 / dd1, P2 / dd2
    mu1 = (V - np.sum(V * m1, axis=1, keepdims=True) * m1) / dd1
    mu2 = (V - np.sum(V * m2, axis=1, keepdims=True) * m2) / dd2
    if own:
        dv = mu2 * dd2 - mu1 * dd1
    else:
        dcv = dd1 if dc == "d1" else 0.5 * (dd1 + dd2)
        dv = dcv * (mu2 - mu1)
    nm = unit(m1 + m2)
    dv = dv - np.sum(dv * nm, axis=1, keepdims=True) * nm
    ang = np.arccos(np.clip(np.sum(m1 * m2, axis=1), -1, 1))
    return dv, ang, nm


def x_samples(rng, n, beta, xmax=1e6):
    """x = z/s at fixed s for f(r) ~ r^-beta, isotropic: p(x) ~ (1+x^2)^-((beta+2)/2),
    truncated at |x| <= xmax (i.e. 3D separation r <= s*sqrt(1+xmax^2))."""
    X = np.concatenate([[0], np.logspace(-6, np.log10(xmax), 200001)])
    pdf = (1 + X ** 2) ** (-(beta + 2) / 2)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(X))])
    cdf /= cdf[-1]
    ax = np.interp(rng.random(n), cdf, X)
    return ax * rng.choice([-1.0, 1.0], n)


def x_direct(rng, beta, s0=1.0, eps=0.01, n=4_000_000, rmin=0.99, rmax=1e3):
    """Independent check: draw r from r^-beta on [rmin,rmax], isotropic direction,
    keep projected s in [s0(1-eps), s0(1+eps)], return |z|/s."""
    u = rng.random(n)
    if abs(beta - 1) < 1e-12:
        r = rmin * (rmax / rmin) ** u
    else:
        p = 1 - beta
        r = (rmin ** p + u * (rmax ** p - rmin ** p)) ** (1 / p)
    mu = rng.uniform(-1, 1, n)
    s = r * np.sqrt(1 - mu ** 2)
    z = r * mu
    k = np.abs(s - s0) < eps * s0
    return np.abs(z[k] / s[k])


def velocities(rng, n, model):
    if model == "iso40":
        return 40.0 * iso(rng, n)
    if model == "gauss25":
        return 25.0 * rng.normal(size=(n, 3))
    raise ValueError(model)


# ---------------- Kepler orbits for the u test ----------------
def kepler_E(Mn, e):
    E = Mn + e * np.sin(Mn)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    return E


def orbits(rng, n, M, a_lo, a_hi, gamma):
    """relative position (au) and velocity (km/s) in a random orientation.
    dN/da ~ a^-gamma on [a_lo, a_hi], thermal e (p(e)=2e), uniform mean anomaly."""
    u = rng.random(n)
    p = 1 - gamma
    a = (a_lo ** p + u * (a_hi ** p - a_lo ** p)) ** (1 / p)
    e = np.sqrt(rng.random(n))
    Mn = rng.uniform(0, 2 * np.pi, n)
    E = kepler_E(Mn, e)
    x = a * (np.cos(E) - e)
    y = a * np.sqrt(1 - e ** 2) * np.sin(E)
    r = a * (1 - e * np.cos(E))
    nmean = np.sqrt(GM_SUN * M / (a * AU_M) ** 3)  # 1/s
    vx = -a * AU_M * nmean * np.sin(E) / (1 - e * np.cos(E)) / 1e3
    vy = a * AU_M * nmean * np.sqrt(1 - e ** 2) * np.cos(E) / (1 - e * np.cos(E)) / 1e3
    pos = np.stack([x, y, np.zeros(n)], 1)
    vel = np.stack([vx, vy, np.zeros(n)], 1)
    # random rotation (uniform via QR of a gaussian matrix)
    A = rng.normal(size=(n, 3, 3))
    Q, R = np.linalg.qr(A)
    Q = Q * np.sign(np.diagonal(R, axis1=1, axis2=2))[:, None, :]
    pos = np.einsum("nij,nj->ni", Q, pos)
    vel = np.einsum("nij,nj->ni", Q, vel)
    return pos, vel, r
