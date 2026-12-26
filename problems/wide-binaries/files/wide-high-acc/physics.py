"""Units, empirical relations, transport and astrometric noise.

dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
"""

import numpy as np
from catalog import require, parallax, absolute, bin_id

GM = 1.32712440018e20
AU = 149597870700.0
YEAR = 365.25 * 86400
A0 = 1.2e-10
K = AU / YEAR / 1000
ARCSEC = np.pi / 648000
LIMIT = np.sqrt(2.0)
# Chevalier et al. 2023, arXiv:2307.16719 Table 4, ascending powers of M_G
MLR = {
    "best": [3.129, -1.5406, 0.27513, -0.021661, 0.0005991],
    "upper": [3.798, -1.8377, 0.32373, -0.025067, 0.0006855],
    "lower": [2.534, -1.2672, 0.22954, -0.018413, 0.0005148],
}


def mass(mg, curve="best"):
    """Mass in solar units, NaN outside the open calibration interval."""
    if curve == "Banik":
        g = np.where((mg > 0.6) & (mg < 11.1), mg, np.nan)
        # ln m on the decreasing branch of Banik et al. 2024 equation 6.
        lo, hi = np.full_like(g, -1.54), np.ones_like(g)
        for _ in range(54):
            x = (lo + hi) / 2
            est = 4.887 + x * (-5.693 + x * (0.4164 + x * 0.9611))
            lo, hi = np.where(est >= g, x, lo), np.where(est < g, x, hi)
        require(np.all(~np.isfinite(g) | (abs(est - g) < 1e-11)), "Banik inversion")
        return np.where(np.isfinite(g), np.exp(x), np.nan)
    g = np.where((mg > 6) & (mg < 13.5), mg, np.nan)
    return 10 ** np.polynomial.polynomial.polyval(g, MLR[curve])


def speed(m, s):
    return np.sqrt(GM / AU * m / s) / 1000


def acceleration(m, s):
    return GM / A0 * m / (s * AU) ** 2


def frame(x):
    """Basis along the short arc from 1 to 2, and normal to its plane.

    ca,sa are direction cosines of the along-arc direction in local east,
    north. Transport keeps components in these bases unchanged.
    """
    a, b = np.deg2rad(x["ra"]), np.deg2rad(x["dec"])
    ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    n = np.stack([cb * ca, cb * sa, sb], -1)
    pole = np.cross(n[:, 0], n[:, 1])
    sin_angle = np.linalg.norm(pole, axis=1)
    require(np.all(sin_angle > 0), "coincident or antipodal points")
    pole /= sin_angle[:, None]
    angle = np.arctan2(sin_angle, (n[:, 0] * n[:, 1]).sum(axis=1))
    require(np.all(abs(angle / ARCSEC - x["theta"]) < 0.001), "angle in main catalogue")
    along = np.cross(pole[:, None], n)
    east = np.stack([-sa, ca, np.zeros_like(a)], -1)
    north = np.cross(n, east)
    return (along * east).sum(axis=-1), (along * north).sum(axis=-1)


def rotate(rot, a, b):
    c, s = rot
    return c * a + s * b, c * b - s * a


def unrotate(rot, along, normal):
    c, s = rot
    return c * along - s * normal, s * along + c * normal


def delta(x):
    """Star 2 minus star 1."""
    return x[..., 1] - x[..., 0]


def diff(rot, a, b):
    along, normal = rotate(rot, a, b)
    return delta(along), delta(normal)


def observed(x):
    along, normal = diff(frame(x), x["a"], x["b"])
    m = mass(x["mg"])
    mt = m.sum(axis=1)
    vc = speed(mt, x["s"])
    dv = np.hypot(along, normal) * K / x["plx"]
    return dict(
        m=m, mt=mt, vc=vc, dv=dv, u=dv / vc, ax=along, ay=normal, accel=acceleration(mt, x["s"])
    )


def hard_cut(x, plx, a, b, G):
    """Rebuild the original *local* component PM test (no transport).

    Strict inequalities, original reported uncertainties even in stress runs.
    Input arrays (..., pair, component), theta in arcsec.
    """
    theta = x["theta"]
    ae2, be2 = (x["ea"] ** 2).sum(axis=1), (x["eb"] ** 2).sum(axis=1)
    da, db = delta(a), delta(b)
    diff2 = da * da + db * db
    sig2 = np.where(
        diff2 > 0, (ae2 * da * da + be2 * db * db) / np.where(diff2 > 0, diff2, 1), ae2 + be2
    )
    bright = np.where(G[..., 0] <= G[..., 1], plx[..., 0], plx[..., 1])
    orbit = 0.44428 * bright**1.5 / np.sqrt(theta)
    pm = np.sqrt(diff2)
    sig = np.sqrt(sig2)
    z = abs(delta(plx)) / np.linalg.norm(x["ep"], axis=1)
    return z < np.where(theta < 4, 6, 3), pm < orbit + 2 * sig, (pm - orbit) / sig, orbit


def draw_errors(x, rand, reps):
    """Cholesky factor of the reported per-star 3x3 correlation matrix.

    Order parallax, pmra, pmdec. The 4th draw is fractional G flux.
    """
    a, b, c = x["pa"], x["pb"], x["ab"]
    d = np.sqrt(1 - a * a)
    e = (c - a * b) / d
    f = np.sqrt(1 - b * b - e * e)
    z0, z1, z2, z3 = rand.standard_normal((4, reps) + a.shape)
    return (
        x["ep"] * z0,
        x["ea"] * (a * z0 + d * z1),
        x["eb"] * (b * z0 + e * z1 + f * z2),
        z3 / x["fg"],
    )


def remeasure(x, plx, rel_flux):
    """Perturbed scale, distance, projected separation, flux and masses."""
    require((plx > 0).all() and (rel_flux > -1).all(), "nonpositive parallax or flux")
    common = parallax(plx, x["ep"])
    d = 1000 / common
    s = d * x["theta"]
    G = x["G"] - 2.5 * np.log10(1 + rel_flux)
    mg = absolute(G, common)
    mt = mass(mg).sum(axis=-1)
    vc = speed(mt, s)
    return dict(
        plx=common, d=d, s=s, bin=bin_id(s), G=G, mg=mg, mt=mt, vc=vc, factor=K / common / vc
    )
