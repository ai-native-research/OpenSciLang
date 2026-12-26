"""Elastic tide and adjoint on an isotropic sphere. See README for the weak form.

dainuofei, with OpenAI Codex (GPT-6). CC BY 4.0. Distances in the input
table are in km, density in g/cm^3 and wave speeds in km/s. Dimensionless
units in the solver are R, D0 and g0 (with R converted to m).
"""

import itertools

import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

G = 6.67430e-11
R = 6371.0
C = 3480.0
D0 = 5515.0
g0 = 4 * np.pi * G * D0 * R * 1000 / 3
T2 = R * 1000 / g0
M2 = 1.93227362  # cycles per day
O2 = T2 * (2 * np.pi * M2 / 86400) ** 2
# PREM (Dziewonski & Anderson, 1981), table I, 1 s, isotropic equivalent.
# Last 3 km replaced by upper crust.
LM = (7.9565, -6.4761, 5.5283, -3.0807)
PREM = [
    (1221.5, (13.0885, 0, -8.8381), (11.2622, 0, -6.364), (3.6678, 0, -4.4475)),
    (
        3480,
        (12.5815, -1.2638, -3.6426, -5.5281),
        (11.0487, -4.0362, 4.8023, -13.5732),
        (0,),
    ),
    (3630, LM, (15.3891, -5.3181, 5.5242, -2.5514), (6.9254, 1.4672, -2.0834, 0.9783)),
    (
        5600,
        LM,
        (24.952, -40.4673, 51.4832, -26.6419),
        (11.1671, -13.7818, 17.4575, -9.2777),
    ),
    (
        5701,
        LM,
        (29.2766, -23.6027, 5.5242, -2.5514),
        (22.3459, -17.2473, -2.0834, 0.9783),
    ),
    (5771, (5.3197, -1.4836), (19.0957, -9.8672), (9.9839, -4.9324)),
    (5971, (11.2494, -8.0298), (39.7027, -32.6166), (22.3512, -18.5856)),
    (6151, (7.1089, -3.8045), (20.3926, -12.2569), (8.9496, -4.4597)),
    (6346.6, (2.691, 0.6924), (4.1875, 3.9382), (2.1519, 2.3481)),
    (6356, (2.9,), (6.8,), (3.9,)),
    (6371, (2.6,), (5.8,), (3.2,)),
]
H = (0, 50, 100, 150, 191, 200, 250, 300, 350, 391, 500, 600, 667, 680, 700, 891)


def mesh(step, extra=()):
    limits = np.unique([0] + [p[0] for p in PREM] + [C + h for h in H] + list(extra))
    return (
        np.r_[
            0.0,
            np.concatenate(
                [
                    np.linspace(a, b, int(np.ceil((b - a) / step)) + 1)[1:]
                    for a, b in itertools.pairwise(limits)
                ]
            ),
        ]
        / R
    )


def prem(r):
    rho = np.zeros_like(r)
    vp = rho.copy()
    vs = rho.copy()
    g = rho.copy()
    mass = 0.0
    a = 0
    for top, den, p, s in PREM:
        b = top / R
        mask = (r > a) & (r <= b)
        z = r[mask]
        rho[mask] = polyval(z, den) * 1000 / D0
        vp[mask] = polyval(z, p) * 1000
        vs[mask] = polyval(z, s) * 1000

        def integral(x, den=den):
            return (
                sum(c * x ** (3 + i) / (3 + i) for i, c in enumerate(den)) * 3000 / D0
            )

        g[mask] = (mass + integral(z) - integral(a)) / z**2
        mass += integral(b) - integral(a)
        a = b
    mu = rho * vs**2 / (g0 * R * 1000)
    k = rho * vp**2 / (g0 * R * 1000) - 4 * mu / 3
    return rho, mu, k, g, mass


def dissipative(r, base=prem):
    """Fixed-Q extrapolation stress test. PREM Table I and Kjartansson (1979).
    Use with extra=(6291,) to resolve the Q jump. Positive imaginary
    moduli correspond to exp(+i omega t). The reciprocal solve uses a
    transpose, not a conjugate transpose, for complex phasor derivatives.
    """
    rho, mu, k, g, mass = base(r)
    qmu = np.select(
        [r * R <= 1221.5, r * R <= C, r * R <= 5701, r * R <= 6151, r * R <= 6291],
        [84.6, np.inf, 312.0, 143.0, 80.0],
        default=600.0,
    )
    qk = np.where(r * R <= 1221.5, 1327.7, 57823.0)

    def factor(q):
        gamma = np.arctan(1 / q) / np.pi
        return (M2 / 86400) ** (2 * gamma) * (1 + 1j / q)

    return rho, mu * factor(qmu), k * factor(qk), g, mass


class Earth:
    """Quadratic radial finite elements for the M2 forward and adjoint problems."""

    def __init__(self, step=10.0, omega2=O2, model=prem, channel="radial", extra=()):
        if channel not in ("radial", "potential"):
            raise ValueError(channel)
        self.channel = channel
        X = mesh(step, extra)
        self.X = X
        self.omega2 = omega2
        q, w = np.polynomial.legendre.leggauss(5)
        elem = np.repeat(np.arange(len(X) - 1), len(q))
        mid = (X[:-1] + X[1:]) / 2
        dx = np.diff(X) / 2
        q = np.tile(q, len(dx))
        self.r = mid[elem] + dx[elem] * q
        self.w = np.tile(w, len(dx)) * dx[elem]
        self.H = self.r * R - C
        self.e = elem
        self.N = np.column_stack((0.5 * q * (q - 1), 1 - q * q, 0.5 * q * (q + 1)))
        self.B = np.column_stack((q - 0.5, -2 * q, q + 0.5)) / dx[elem, None]
        self.rho, self.mu, self.k, self.g, self.mass = model(self.r)
        self.fluid = self.mu == 0
        self.fw = self.solve(2, True)
        self.adj = {}

    def solve(self, l, tide=False):
        """Return U, V, total potential, derivatives, divergence and shear.
        Translation (degree 1) is outside the observable defined here.
        """
        if l == 1:
            raise ValueError("degree one excluded")
        n = len(self.X) - 1
        r = self.r
        L = l * (l + 1)
        g = self.g
        rho = self.rho
        # Quadratic elements, duplicate V nodes at the two slip surfaces
        n1 = 2 * n + 1
        elm = 2 * np.arange(n)[:, None] + np.arange(3)
        u = elm.copy()
        p = elm + n1
        v = elm + 2 * n1
        if self.fluid.any():
            for j, Rb in enumerate([1221.5, C]):
                v[np.argmin(abs(self.X - Rb / R)), 0] = 3 * n1 + j
        idx = np.column_stack((u, v, p))
        x = np.zeros((len(r), 9))
        U = x.copy()
        V = x.copy()
        P = x.copy()
        dU = x.copy()
        dV = x.copy()
        dP = x.copy()
        U[:, :3] = V[:, 3:6] = P[:, 6:] = self.N
        dU[:, :3] = dV[:, 3:6] = dP[:, 6:] = self.B
        h = 1 / r[:, None]
        S = dV + (U - V) * h
        div = dU + (2 * U - L * V) * h
        # Symmetrize after assembling one half of each pair of mixed terms.
        mat = np.zeros((len(r), 9, 9), dtype=np.result_type(self.mu, self.k))

        def add(f, x, y):
            mat[:] += f[:, None, None] * x[:, :, None] * y[:, None, :]

        mu = self.mu
        add(self.k - 2 * mu / 3, div, div)
        add(2 * mu, dU, dU)
        add(L * mu, S, S)
        add(4 * mu / r**2, U, U)
        add(-4 * L * mu / r**2, U, V)
        add(2 * mu * L * (L - 1) / r**2, V, V)
        add(rho * (3 * rho - 4 * g / r - self.omega2), U, U)
        add(2 * L * rho * g / r, U, V)
        add(-L * rho * self.omega2, V, V)
        add(2 * rho, U, dP)
        add(2 * rho * L / r, V, P)
        add(np.ones_like(r) / 3, dP, dP)
        add(L / (3 * r**2), P, P)
        mat *= (self.w * r**2)[:, None, None]
        mat = mat.reshape(n, -1, 9, 9).sum(axis=1)
        mat = (mat + mat.transpose(0, 2, 1)) * 0.5
        mat[-1, -1, -1] += (l + 1) / 3
        I, J = np.broadcast_arrays(idx[:, :, None], idx[:, None, :])
        A = coo_matrix((mat.ravel(), (I.ravel(), J.ravel()))).tocsc()
        b = np.zeros(A.shape[0], dtype=mat.dtype)
        if tide:
            # Incident potential -r^2 Y22. P includes the imposed potential.
            b[p[-1, -1]] = -(2 * l + 1) / 3
        elif self.channel == "potential":
            # Test -P at the surface, i.e. height equivalent of the potential.
            b[p[-1, -1]] = -1.0
        else:
            b[u[-1, -1]] = 1.0
        # U(0)=0; V(0)=P(0)=0 except that degree zero has no V and
        # its P may be constant. Exterior potential decay is already in A.
        free = np.arange(len(b))
        fixed = [0]
        if l:
            fixed.extend([n1, 2 * n1])
        else:
            fixed.extend(range(2 * n1, len(b)))
        free = np.delete(free, fixed)
        sol = np.zeros_like(b)
        sol[free] = splu(A[free][:, free].tocsc()).solve(b[free])
        x = sol[idx][self.e]

        def dot(N):
            return (x * N).sum(axis=1)

        if tide:
            self.love = np.array([sol[u[-1, -1]], sol[v[-1, -1]], -sol[p[-1, -1]] - 1])
        return tuple(dot(k) for k in [U, V, P, dU, dV, dP, div, S])

    def kernels(self, l, s):
        """Contributions per quadrature node; no Gaunt integral or % scaling yet.
        The density term here holds the background potential and moduli fixed.
        """

        if l not in self.adj:
            self.adj[l] = self.solve(l)
        a = 6
        b = l * (l + 1)
        c = s * (s + 1)
        h = (a + b - c) / 2
        r = self.r
        g = self.g
        rho = self.rho
        u, v, p, du, _dv, dp, D, S = self.fw
        U, V, P, dU, _dV, dP, E, T = self.adj[l]
        mul = -self.w * r**2
        shear = (
            mul
            * 2
            * self.mu
            * (
                du * dU
                + h / 2 * S * T
                + (2 * u * U - a * v * U - b * V * u + h * (h - 1) * v * V) / r**2
                - D * E / 3
            )
        )
        bulk = mul * self.k * D * E
        drho = (
            mul
            * rho
            * (
                (3 * rho - 4 * g / r) * u * U
                + g / (2 * r) * ((h + a) * v * U + (h + b) * V * u)
                + dp * U
                + dP * u
                + h / r * (p * V + P * v)
                - self.omega2 * (u * U + h * v * V)
            )
        )
        return np.array([drho, shear, bulk])


def potential(e, s, frac):
    """Equilibrium potential due to an imposed fractional density harmonic.
    Assumes support away from the centre and discontinuities on mesh nodes.
    """
    r = e.r
    dr = e.rho * frac
    # Integrate over whole elements and exactly integrate the interpolating
    # polynomial inside the evaluation element.
    q, w = np.polynomial.legendre.leggauss(5)
    a = np.arange(1, 6)
    rule = ((q[:, None] ** a - (-1.0) ** a) / a) @ np.linalg.inv(
        np.vander(q, 5, increasing=True)
    )

    def anti(x):
        vals = (e.w * x).reshape(-1, 5)
        begin = vals.sum(1).cumsum() - vals.sum(1)
        return (begin[:, None] + (vals / w) @ rule.T).ravel()

    A = anti(dr * r ** (s + 2))
    x = dr * r ** (1 - s)
    B = np.sum(x * e.w) - anti(x)
    fac = -3 / (2 * s + 1)
    Q = fac * (A / r ** (s + 1) + r**s * B)
    dQ = fac * (-(s + 1) * A / r ** (s + 2) + s * r ** (s - 1) * B)
    ddQ = 3 * dr - 2 * dQ / r + s * (s + 1) * Q / r**2
    return Q, dQ, ddQ


def gravity_term(e, l, s, frac):
    """Volume-only comparison, including both liquid tangential traces.

    This particular derivative is unbounded for slip. See slip-interface.md
    and interface.py for the alternative assembly with bounded traces.
    """

    r = e.r
    a = 6
    b = l * (l + 1)
    c = s * (s + 1)
    Q, dQ, ddQ = potential(e, s, frac)

    def term(i, j, f, f2):
        u, v, _p, du, dv, _dp, _D, _S = f
        U, V, _P, _dU, _dV, _dP, E, _T = f2
        h = (i + c - j) / 2
        Z = u * dQ + h * v * Q / r
        dZ = du * dQ + u * ddQ + h * ((dv - v / r) * Q + v * dQ) / r
        return U * dZ + (j * V / r - E) * Z

    return (
        -0.5
        * e.w
        * r**2
        * e.rho
        * (term(a, b, e.fw, e.adj[l]) + term(b, a, e.adj[l], e.fw))
    )


def outputs(s):
    """Retained radial degrees for a structural degree s and degree-2 tide."""
    return tuple(l for l in (s - 2, s, s + 2) if l != 1)


def radial(e, heights, smax):
    """Dimensionless cumulative radial coefficients over 0 < h < height.
    Column order: explicit density, shear modulus, bulk modulus, gravity.
    Each entry is the derivative for a fractional change of 1, before
    angular coupling. The last column is sourced by the selected density.
    """
    if not set(heights) <= set(H):
        raise ValueError("add the heights to the mesh first")
    result = {}
    for s in range(2, smax + 1):
        for l in outputs(s):
            k = e.kernels(l, s)
            for h in heights:
                mask = (e.H > 0) & (e.H < h)
                result[s, l, h] = np.r_[
                    k[:, mask].sum(axis=1), gravity_term(e, l, s, mask).sum()
                ]
    return result
