"""An optional fluid-equilibrium derivative, separate from the fixed-geometry partial.
All radii x dimensionless. Normalized 4 pi G = 4. CC BY 4.0.
"""

import itertools

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from waves import P4, RADIUS, RHO
from woodhouse import surface_matrix


class Closure:
    """Two independent exterior moments drive the core and a homogeneous ocean.

    Use the regular solution y in the core and match its exterior harmonic
    coefficients. This IVP is independent of the iterative Green-function check.
    """

    def __init__(self, earth, s=2):
        grid = earth.grid
        assert grid.setup.ocean and grid.setup.surface == 0.0 and s >= 2
        assert np.array_equal(grid.data[0], earth.rho)
        r = grid.regions[1]
        x = grid.z[r]
        knots = grid.pieces[1][0] / (RADIUS * 1000)
        rho = grid.pieces[1][1] / RHO
        ends = np.gradient(rho, knots, edge_order=2)
        model = CubicSpline(knots, rho, bc_type=((1, ends[0]), (1, ends[-1])))
        a, b = knots[0], knots[-1]
        gi = (grid.inner_mass + P4 * np.sum((earth.rho * grid.dm)[grid.regions[0]])) / a**2
        c = P4 / (2 * s + 1)

        def rhs(z, v):
            g, y, dy, _, _ = v
            change = model(z, 1) * y / g
            return (
                P4 * model(z) - 2 * g / z,
                dy,
                s * (s + 1) * y / z**2 - 2 * dy / z + P4 * change,
                change * z ** (1 - s),
                change * z ** (s + 2),
            )

        state = np.array([gi, a**s, s * a ** (s - 1), 0.0, 0.0])
        profile = np.zeros_like(x)
        for left, right in itertools.pairwise(knots):
            mask = (x > left) & (x < right)
            steps = solve_ivp(
                rhs,
                (left, right),
                state,
                method="DOP853",
                t_eval=np.r_[x[mask], right],
                rtol=1.0e-12,
                atol=1.0e-15,
            )
            assert steps.success
            state = steps.y[:, -1]
            profile[mask] = steps.y[1, :-1]
        assert np.min(profile) > 0.0
        _, y, dy, minus, plus = state
        # Outside the core, y = reg*x^s + irr*x^(-s-1).
        reg = (b * dy + (s + 1) * y) / ((2 * s + 1) * b**s)
        irr = (s * y - b * dy) * b ** (s + 1) / (2 * s + 1)
        np.testing.assert_allclose([reg, irr], [1 + c * minus, -c * plus], atol=2e-13, rtol=1e-12)
        gw = grid.inner_mass + P4 * np.sum(grid.dm * earth.rho)
        water = earth.rho[-1, -1]
        mat = np.array([[reg, c * water], [irr, gw - c * water]])
        self.gain = np.linalg.solve(mat, np.diag([-c, c]))
        self.condition = np.linalg.cond(mat)
        self.unit_fraction = profile * model(x, 1) / (model(x) * earth.g[r])
        self.mom = np.array([grid.z ** (1 - s), grid.z ** (s + 2)]) * earth.rho / RADIUS
        self.mantle = (grid.hkm >= 0.0) & (grid.z * RADIUS < 6368.0)
        self.mom[:, ~self.mantle] = 0.0
        self.s = s

    def correction(self, m, k, g12):
        grid, r = m.grid, m.grid.regions[1]
        core = np.sum(grid.dw[r] * RADIUS * k["full"][r] * self.unit_fraction)
        surface = surface_matrix(m, self.s, g12)[-1]
        per_moment = np.array([core, surface]) @ self.gain
        correction = np.einsum("i,ijk->jk", per_moment, self.mom)
        return correction, per_moment

    def project(self, grid, source):
        assert not np.any(source[~self.mantle])
        moments = np.sum(self.mom * source * grid.dw * RADIUS, axis=(1, 2))
        amp, sea = self.gain @ moments
        return amp * self.unit_fraction, sea, moments
