"""Real self-coupling density kernels. Equations refer to Woodhouse (1980).
All vectors use unscaled horizontal amplitude V. No implicit area factor in dr.
CC BY 4.0.
"""

import numpy as np
from scipy.special import eval_legendre
from waves import P4, RADIUS, voigt


def elastic(m, s, c):
    """TI contraction for uniform local scaling of all Love moduli, also for d/dlog(w)."""
    A, C, F, L, N = c
    r, j = m.grid.z, m.j
    f = (2 * m.U - j * m.V) / r
    X = m.Vx + (m.U - m.V) / r
    b = j - s * (s + 1) / 2
    d2 = 2 * b * (b - 1) - j * j
    return C * m.Ux**2 + 2 * F * m.Ux * f + (A - N) * f * f + L * b * X * X + N * d2 * (m.V / r) ** 2


def factors(m):
    """Multiplicative factors converting the matrix element to cyclic microHz."""
    derivative = np.sum(m.grid.dm * elastic(m, 0, m.earth.slope))
    base = 2 * m.w2 * m.inertia
    return m.nu / (base - derivative), m.nu / base


def kernels(m, s):
    """A17 (volume), A35-A40, A43, A45 and A48-A50 divided by the zero-spin B."""
    grid = m.grid
    x, j, H = grid.z, m.j, s * (s + 1)
    rho, g = m.earth.rho, m.earth.g
    U, V, P, w2 = m.U, m.V, m.P, m.w2
    b = j - H / 2
    spin2 = ((2 * j - H - 2) * (2 * j - H) - 2 * j * j) / 2
    f = (2 * U - j * V) / x
    X = m.Vx + (U - V) / x
    bulk, shear = voigt(m.c)
    K = (m.Ux + f) ** 2
    M = (2 * m.Ux - f) ** 2 / 3 + b * X**2 + spin2 * (V / x) ** 2
    E = bulk * K + shear * M
    # The shell of interest is isotropic for the main setting. Keep a
    # separate TI extension and a check of the two forms on that shell.
    E_ti = elastic(m, s, m.c)
    if grid.setup.dispersion != "card":
        pick = (grid.hkm >= -300) & (grid.hkm <= 600)
        np.testing.assert_allclose(E[pick], E_ti[pick], atol=1e-10, rtol=5e-12)
        E = np.where(pick, E, E_ti)
    else:
        E = E_ti  # card-left Q can make F differ slightly from A-2L
    inertia = -w2 * (U * U + b * V * V)
    dynamic = 2 * (U * m.Px + b * V * P / x)
    local = 2 * P4 * rho * U**2
    hydro = g * (b * U * V / x - U * (2 * U / x + f))
    # In A39,A40 B1(l,l,s) gives H/2, NOT b. Vx is taken even in liquids.
    g1 = rho * H * ((U / x) ** 2 + (U * m.Vx + (U / x - m.Ux - 2 * f) * V) / (2 * x))
    g2 = rho * ((H / 2) * U * V / x - 2 * U * f)
    outer = P4 * x**s * grid.prefix(x ** (-s) * ((s + 1) * g2 - x * g1), reverse=True) / (2 * s + 1)
    inner = -P4 * x ** (-s - 1) * grid.prefix(x ** (s + 1) * (s * g2 + x * g1)) / (2 * s + 1)
    # 'inner' and 'outer' denote integration points below/above the source.
    parts = {
        "elastic": E,
        "inertia": rho * inertia,
        "dynamic": rho * dynamic,
        "contact": rho * local,
        "hydro": rho * hydro,
        "inner": rho * inner,
        "outer": rho * outer,
    }
    fac, fixed = factors(m)
    out = {name: v * x * x * fac / RADIUS for name, v in parts.items()}
    out["full"] = sum(out.values())
    out["frozen"] = out["full"] * fixed / fac
    return out, (g1, g2)


def responses(m, k, source):
    return {key: np.sum(m.grid.dw * RADIUS * source * val) for key, val in k.items()}


def potential(m, s, drho):
    """Solve the static Poisson problem directly, without transposing it as in A48."""
    grid, x = m.grid, m.grid.z
    a = grid.prefix(x ** (s + 2) * drho) / x ** (s + 1)
    b = grid.prefix(x ** (1 - s) * drho, reverse=True) * x**s
    phi = -P4 * (a + b) / (2 * s + 1)
    g = P4 * ((s + 1) * a - s * b) / (x * (2 * s + 1))
    return phi, g


def zonal(ell, t):
    """Y_l^0 and the first two theta derivatives at t = cos(theta)."""
    y = np.sqrt((2 * ell + 1) / (4 * np.pi)) * eval_legendre(ell, t)
    sn = np.sqrt(1 - t**2)
    dy = np.zeros_like(t)
    if ell:
        prev = np.sqrt((2 * ell + 1) / (4 * np.pi)) * eval_legendre(ell - 1, t)
        dy = ell * (t * y - prev) / sn
    return y, dy, -ell * (ell + 1) * y - t * dy / sn


def angular(m, s, source, phi, grad, n=48):
    """Direct angular integration of A1,A2 at m=t=0 in an orthonormal polar frame.
    No spin-coefficient formula appears here. 'source' is fractional and radial.
    """
    grid = m.grid
    x, rho, g = grid.z, m.earth.rho, m.earth.g
    drho = rho * source
    phixx = P4 * drho + s * (s + 1) * phi / x**2 - 2 * grad / x
    k, mu = voigt(m.c)
    t, weights = np.polynomial.legendre.leggauss(n)
    result = np.zeros(3)
    norm = 0.0
    for cosine, weight, y, yt, ytt, z, zt, ztt in zip(
        t, 2 * np.pi * weights, *zonal(m.ell, t), *zonal(s, t)
    ):
        cot = cosine / np.sqrt(1 - cosine**2)
        norm += weight * y * y * z
        u, v = m.U * y, m.V * yt
        ux, vx, ut, vt = m.Ux * y, m.Vx * yt, m.U * yt, m.V * ytt
        err, ett, epp = ux, (u + vt) / x, (u + cot * v) / x
        ert = (vx + (ut - v) / x) / 2
        div = err + ett + epp
        dev = err**2 + ett**2 + epp**2 + 2 * ert**2 - div**2 / 3
        elastic_part = source * z * (k * div**2 + 2 * mu * dev)
        lam = u * ux + v * ut / x - u * div - 2 * u**2 / x
        # p=4*pi*G, not 2p here. The other p comes from the Hessian in A1.
        density_part = (
            drho
            * z
            * (
                2 * (u * m.Px * y + v * m.P * yt / x)
                + P4 * rho * u * u
                + g * lam
                - m.w2 * (u * u + v * v)
            )
        )
        B = u * grad * z + v * phi * zt / x
        Bx = (ux * grad + u * phixx) * z + (vx * phi + v * (grad - phi / x)) * zt / x
        Bt = (ut * z + u * zt) * grad + (vt * zt + v * ztt) * phi / x
        gravity_part = rho * (u * Bx + (v / x) * Bt - B * div)
        for i, part in enumerate([elastic_part, density_part, gravity_part]):
            result[i] += weight * np.sum(part * grid.dm)
    return result * factors(m)[0] / norm, norm


def cross(m, s, source, k, g12):
    """Compare A48, A17 and angular A1 with the physical source potential."""
    drho = m.earth.rho * source
    phi, grad = potential(m, s, drho)
    g1, g2 = g12
    gr = factors(m)[0] * np.sum(m.grid.dm * (g1 * phi + g2 * grad))
    a1, norm = angular(m, s, source, phi, grad)
    vals = responses(m, k, source)
    a17 = vals["full"] - vals["inner"] - vals["outer"] + gr
    return {
        "Gaunt": norm,
        "A48": vals["full"],
        "A17": a17,
        "A1": a1.sum(),
        "A1elastic": a1[0],
        "A1rho": a1[1],
        "A1phi": a1[2],
        "A17phi": gr,
    }


def dynamic_check(m):
    """Reconstruct P,q from -div(rho*u) after integration by parts (all jumps kept)."""
    g, ell, j = m.grid, m.ell, m.j
    x, rho = g.z, m.earth.rho
    below = g.prefix(rho * x ** (ell + 1) * (ell * m.U + j * m.V)) / x ** (ell + 1)
    above = g.prefix(rho * x ** (-ell) * (-(ell + 1) * m.U + j * m.V), reverse=True) * x**ell
    phi = -P4 * (below + above) / (2 * ell + 1)
    q = P4 * ((ell + 1) * below - ell * above) / ((2 * ell + 1) * x)
    return {
        "P_rel": np.max(abs(phi - m.P)) / np.max(abs(m.P)),
        "q_rel": np.max(abs(q - m.q)) / np.max(abs(m.q)),
    }


def surface_matrix(m, s, g12):
    """WD78 (97) / W80 (A17) at a free liquid surface of radius 1.

    Returns responses per dimensionless upward boundary displacement. The
    first two are local and nonlocal, the third is dnu/dh at the surface.
    """
    assert m.grid.setup.ocean and m.grid.setup.surface == 0
    U, R, P, q = m.traces[-1][1]
    grid, rho = m.grid, m.earth.rho[-1, -1]
    g = grid.inner_mass + P4 * np.sum(m.earth.rho * grid.dm)
    V = (g * U + P - R / rho) / m.w2
    b = m.j - s * (s + 1) / 2
    f = 2 * U - m.j * V
    # R=0 makes the fluid elastic boundary term vanish. Use q=P'+4rho U.
    r1 = 2 * (U * q + b * V * P) + g * (b * U * V - U * (2 * U + f)) - m.w2 * (U * U + b * V * V)
    g1, g2 = g12
    sheet = -P4 / (2 * s + 1) * np.sum(grid.dw * grid.z ** (s + 1) * (s * g2 + grid.z * g1))
    scale = rho * factors(m)[0]
    return scale * r1, scale * sheet, scale * (r1 + sheet)


def equilibrium(earth, source, s=2):
    """Illustrative fluid closure, WD78 (63-66), Al-Attar & Woodhouse (2010) (37,39).

    Fixed solid surfaces (including ICB, CMB and ocean floor), uniform ocean.
    No elastic or stress equilibrium solve in solids. Return dimensionless data.
    """
    grid = earth.grid
    assert grid.setup.ocean and grid.setup.surface == 0 and s >= 2
    rho, x = earth.rho, grid.z
    gsurf = grid.inner_mass + P4 * np.sum(rho * grid.dm)
    rho_w = rho[-1, -1]
    core = grid.liquid[:, None] & (grid.hkm < 0.0)
    assert np.all(earth.rhox[grid.regions[-1]] == 0.0)
    assert not np.any(source[grid.liquid])
    unit = -P4 / (2 * s + 1)
    phi_w = unit * rho_w * x**s
    diff = np.zeros_like(rho)
    sea = 0.0
    for iteration in range(80):
        drho = source * rho + diff
        a = grid.prefix(x ** (s + 2) * drho) / x ** (s + 1)
        b = grid.prefix(x ** (1 - s) * drho, reverse=True) * x**s
        phi = unit * (a + b) + phi_w * sea
        phi_surface = unit * (np.sum(grid.dm * drho * x**s) + rho_w * sea)
        next_diff = np.where(core, earth.rhox * phi / earth.g, 0.0)
        next_sea = -phi_surface / gsurf
        error = max(abs(next_sea - sea), np.max(abs(next_diff - diff)))
        if error < 1.0e-15:
            grad = -unit * ((s + 1) * a - s * b) / x + s * phi_w * sea / x
            return diff / rho, sea, phi, grad, error
        diff, sea = next_diff, next_sea
    raise ArithmeticError("fluid fixed point did not converge")


def hydro_test(m, source, k2, g12):
    """Additional model, distinct from the partial kernel requested in the question."""
    induced, sea, phi, grad, error = equilibrium(m.earth, source)
    free = responses(m, k2, source)["full"]
    fluid = responses(m, k2, induced)["full"]
    local, nonlocal_, height = surface_matrix(m, 2, g12)
    direct, _ = angular(m, 2, source + induced, phi, grad)
    return {
        "free": free,
        "fluid": fluid,
        "ocean": height * sea,
        "sum": free + fluid + height * sea,
        "direct": direct.sum() + local * sea,
        "sea_km_1pct": sea * RADIUS / 100.0,
        "max_core_pct_1pct": np.max(abs(induced)),
        "fixed_point": error,
        "sheet": nonlocal_ * sea,
    }


def balanced(grid):
    """Three opposite-sign layers with zero internal and external l=2 moments."""
    inner, middle, top = [grid.mask(d).astype(float) for d in (100, 200, 391)]
    bands = np.array([inner, middle - inner, top - middle])
    rho, x = grid.data[0], grid.z
    moments = np.array([np.sum(grid.dw * rho * bands * x**power, axis=(1, 2)) for power in [-1, 4]])
    coeff = np.r_[1.0, np.linalg.solve(moments[:, 1:], -moments[:, 0])]
    return np.einsum("i,ijk->jk", coeff, bands), coeff
