"""Perspective (projection) velocity difference for a wide binary whose two
stars share one 3D velocity V but sit along two lines of sight separated by
angle theta.

Conventions
-----------
* Units: velocities in km/s, separation s in au, distance d in pc.
* Both stars are at the same distance d; theta = s / (d * 206264.806247) rad,
  i.e. s is the projected separation d*theta (exact definition, no small-angle
  approximation is used anywhere in the exact quantities).
* n1, n2: unit vectors from the Sun to star 1 and star 2.
  Tangential (sky-plane) velocity of star i:  vt_i = V - (V.n_i) n_i.
* Three measures of the spurious difference are computed exactly:
    D1 = |vt_1 - vt_2|                   (3D vector difference, as in the question)
    D2 = |P_m (vt_1 - vt_2)|             (projected on the sky plane at the midpoint
                                          direction n_m = (n1+n2)/|n1+n2|)
    D3 = |(vt_1.E_1, vt_1.N_1) - (vt_2.E_2, vt_2.N_2)|
                                         (naive difference of local east/north
                                          components, as in El-Badry 2019 Eq. 1)
  E_i, N_i are the local east/north unit vectors of the equatorial (ICRS-like)
  frame at star i.
* First-order formulae (derived in the record):  with e the unit tangent at n_m
  pointing from star 1 to star 2, V_r = V.n_m, V_e = V.e:
    D1 ~ theta * sqrt(V_r^2 + V_e^2),   D2 ~ theta * |V_r|
* Circular speed v_c = sqrt(G M / s), GM_sun = 1.32712440018e20 m^3 s^-2,
  1 au = 1.495978707e11 m.
"""
import numpy as np

GM_SUN = 1.32712440018e20
AU = 1.495978707e11
AU_PER_PC = 206264.806247


def vcirc_kms(M, s_au):
    return np.sqrt(GM_SUN * M / (s_au * AU)) / 1e3


def theta_rad(s_au, d_pc):
    return s_au / (d_pc * AU_PER_PC)


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def east_north(n):
    """Local east and north unit vectors of the equatorial frame at n (z = pole)."""
    z = np.zeros_like(n)
    z[..., 2] = 1.0
    E = unit(np.cross(z, n))
    N = np.cross(n, E)
    return E, N


def pair(n1, psi, theta):
    """Second direction at exact angular distance theta from n1, position angle psi
    (measured from local north through east)."""
    E, N = east_north(n1)
    t = np.cos(psi)[..., None] * N + np.sin(psi)[..., None] * E
    return np.cos(theta)[..., None] * n1 + np.sin(theta)[..., None] * t


def measures(n1, n2, V):
    def vt(n):
        return V - np.sum(V * n, -1, keepdims=True) * n
    vt1, vt2 = vt(n1), vt(n2)
    dv = vt1 - vt2
    D1 = np.linalg.norm(dv, axis=-1)
    nm = unit(n1 + n2)
    dv_m = dv - np.sum(dv * nm, -1, keepdims=True) * nm
    D2 = np.linalg.norm(dv_m, axis=-1)
    E1, N1 = east_north(n1)
    E2, N2 = east_north(n2)
    c1 = np.stack([np.sum(vt1 * E1, -1), np.sum(vt1 * N1, -1)], -1)
    c2 = np.stack([np.sum(vt2 * E2, -1), np.sum(vt2 * N2, -1)], -1)
    D3 = np.linalg.norm(c1 - c2, axis=-1)
    # first-order approximations
    th = np.arccos(np.clip(np.sum(n1 * n2, -1), -1, 1))
    e = unit(n2 - n1 - np.sum((n2 - n1) * nm, -1, keepdims=True) * nm)
    Vr = np.sum(V * nm, -1)
    Ve = np.sum(V * e, -1)
    A1 = th * np.sqrt(Vr ** 2 + Ve ** 2)
    A2 = th * np.abs(Vr)
    return D1, D2, D3, A1, A2


def iso_unit(rng, n):
    v = rng.normal(size=(n, 3))
    return unit(v)


# Galactic -> equatorial rotation (transpose of the Hipparcos ICRS->Galactic matrix A_G')
A_G = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
                [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])

# Bensby, Feltzing & Oey 2014 (arXiv:1309.2631v2) Appendix A Table 4, km/s, relative to LSR
POPS = {  # sigma_U, sigma_V, sigma_W, V_asym, fraction X
    "thin": (35.0, 20.0, 16.0, -15.0, 0.85),
    "thick": (67.0, 38.0, 35.0, -46.0, 0.09),
    "halo": (160.0, 90.0, 90.0, -220.0, 0.0015),
}
V_SUN = np.array([11.10, 12.24, 7.25])  # Schoenrich et al. 2010, as adopted by Bensby 2014 Sec. 3


def bensby_velocities(rng, n, pops):
    """Heliocentric Galactic (U,V,W) velocities drawn from a Gaussian mixture,
    then rotated to the equatorial frame."""
    names = list(pops)
    w = np.array([POPS[k][4] for k in names])
    w = w / w.sum()
    which = rng.choice(len(names), size=n, p=w)
    out = np.empty((n, 3))
    for i, k in enumerate(names):
        sU, sV, sW, Va, _ = POPS[k]
        m = which == i
        k_n = int(m.sum())
        out[m] = rng.normal([0.0, Va, 0.0], [sU, sV, sW], size=(k_n, 3)) - V_SUN
    return out @ A_G  # row vector: v_eq = A_G^T v_gal  ->  v_gal @ A_G
