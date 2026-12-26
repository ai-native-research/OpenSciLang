"""Spheroidal modes by Gauss ODE propagation and banded matching.

Original implementation for the degree-two Stoneley density test. CC BY 4.0.
Read the PREM card as data only; no external solver or internet access.
"""

import hashlib
import itertools
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.polynomial import legendre as lg
from scipy.interpolate import CubicSpline
from scipy.linalg.lapack import dgbtrf, dgbtrs
from scipy.optimize import brentq

DECK = "1717c9145d9f03d3d1e796808e2947feca5fe3bc9b434517ad665dc529ace3bb"
RADIUS = 6371.0  # km
CMB = 3480.0
RHO = 5515.0  # kg/m^3
WUNIT = np.sqrt(np.pi * 6.6723e-11 * RHO)
VUNIT = WUNIT * RADIUS * 1000  # m/s
P4 = 4.0  # dimensionless 4 pi G
SCALE = 2 * np.pi * 1.0e-6 / WUNIT  # microHz -> dimensionless angular freq


@dataclass(frozen=True)
class Setup:
    step: float = 34.0  # maximum panel width in km
    stages: int = 5  # Gauss-Legendre stages
    inner: float = 100.0  # km, regular asymptote imposed here
    isotropic: bool = False  # project to Voigt before dispersion
    ocean: bool = True  # if False, extend upper crust to the surface
    surface: float = 0.0  # km of uniform ocean-height change for a radial FD
    dispersion: str = "local"  # local, card (left-end factors), off


EARTHSCOPE = "71e5d8883e5ee0529c7d8f02c8e68d12c350e993bdbd106a3697c64fa3bf9faa"


def earthscope(path):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != EARTHSCOPE:
        raise ValueError("Expected the EarthScope PREM_1s.csv, see README.")
    rows = np.loadtxt(path, delimiter=",")[::-1]
    data = rows[:, [0, 2, 3, 5, 9, 8, 4, 6, 7]].T.copy()
    data[[0, 1, 2, 3, 6, 7]] *= 1000
    return data


def card(path):
    if hashlib.sha256(Path(path).read_bytes()).hexdigest() != DECK:
        raise ValueError("Expected the unmodified CIG prem_ocean.txt, see README.")
    return np.loadtxt(path, skiprows=3).T


def voigt(m):
    a, c, f, shear_v, n = m
    return (4 * (a + f - n) + c) / 9, (a + c - 2 * f + 6 * shear_v + 5 * n) / 15


def isotropic(kappa, mu):
    a = kappa + 4 * mu / 3
    return np.array([a, a, a - 2 * mu, mu, mu])


def attenuation(m, qk, qm):
    """Log-frequency slope ratios of A,C,F,L,N from Voigt moduli and inverse Qs."""
    k, mu = voigt(m)
    qa = (k * qk + 4 * mu * qm / 3) / (k + 4 * mu / 3)
    qf = (k * qk - 2 * mu * qm / 3) / (k - 2 * mu / 3)
    return (2 / np.pi) * np.stack(np.broadcast_arrays(qa, qa, qf, qm, qm))


def gauss(k):
    """Nodes, weights and integrals of cardinal polynomials from 0 to the nodes."""
    x, w = lg.leggauss(k)
    basis = lg.legvander(x, k - 1)
    coeff = lg.legint(np.linalg.inv(basis), lbnd=-1, axis=0)
    return (x + 1) / 2, w / 2, lg.legvander(x, k) @ coeff / 2


def material(a, setup, z):
    """Evaluate density and moduli on one smooth piece of the reference card."""
    r, rho, pv, sv, qk, qm, ph, sh, eta = a
    r = r / (1000 * RADIUS)
    rho = rho / RHO
    A, C, L, N = rho * (np.array([ph, pv, sv, sh]) / VUNIT) ** 2
    m = np.array([A, C, eta * (A - 2 * L), L, N])
    if setup.isotropic:
        m = isotropic(*voigt(m))
    assert np.all(qk == qk[0]) and np.all(qm == qm[0])
    qk = 1 / qk[0]
    qm = 1 / qm[0] if qm[0] else 0.0
    y = np.vstack((rho, m)).T
    bc = "not-a-knot"  # two knots -> linear
    if len(r) >= 3:
        grad = np.gradient(y, r, axis=0, edge_order=2)
        bc = ((1, grad[0]), (1, grad[-1]))
    curve = CubicSpline(r, y, bc_type=bc)
    val = curve(z).transpose(2, 0, 1)
    drho = curve(z, 1)[..., 0]
    if setup.dispersion == "local":
        q = attenuation(val[1:], qk, qm)
    elif setup.dispersion == "card":
        ix = np.searchsorted(r, z, side="right") - 1
        q = attenuation(m, qk, qm)[:, np.clip(ix, 0, len(r) - 2)]
    elif setup.dispersion == "off":
        q = np.zeros_like(val[1:])
    else:
        raise ValueError("unknown dispersion prescription")
    return np.concatenate([val, drho[None], val[1:] * q])


class Grid:
    """One mesh for the ODE, integration, finite differences and profile output."""

    def __init__(self, deck, setup=Setup()):
        self.setup = setup
        t, self.w, self.ic = gauss(setup.stages)
        self.t = t
        pieces = np.split(deck, np.where(np.diff(deck[0]) == 0)[0] + 1, axis=1)
        if setup.surface:
            assert setup.ocean and abs(setup.surface) < 1.0
            pieces[-1] = pieces[-1].copy()
            pieces[-1][0, -1] += 1000 * setup.surface
        if not setup.ocean:
            pieces[-1] = pieces[-1].copy()
            pieces[-1][1:] = pieces[-2][1:, -1:]
        cuts = np.r_[setup.inner, CMB + np.array([-300, 100, 200, 391, 600])]
        spans, values, liquid, owners = [], [], [], []
        for number, piece in enumerate(pieces):
            x = piece[0] / 1000
            knots = np.unique(np.r_[x, cuts[(cuts > x[0]) & (cuts < x[-1])]])
            left, right = [], []
            for r, stop in itertools.pairwise(knots):
                n = int(np.ceil((stop - r) / min(setup.step, max(r, setup.inner) * 0.055)))
                edges = np.linspace(r, stop, n + 1) / RADIUS
                left.extend(edges[:-1])
                right.extend(edges[1:])
            span = np.array([left, right]).T
            z = span[:, :1] + (span[:, 1:] - span[:, :1]) * t
            values.append(material(piece, setup, z))
            spans.append(span)
            liquid.extend([piece[3, 0] == 0] * len(span))
            owners.extend([number] * len(span))
        self.pieces = pieces
        edge = np.vstack(spans)
        pick = edge[:, 0] >= setup.inner / RADIUS
        data = np.concatenate(values, axis=1)
        x0, x1 = edge.T
        h = (x1 - x0)[:, None]
        z = x0[:, None] + h * t
        mass = P4 * z * z * data[0]
        self.inner_mass = np.sum((mass * h * self.w)[~pick])
        self.a, self.b = x0[pick], x1[pick]
        self.z, self.h = z[pick], h[pick]
        self.hkm = self.z * RADIUS - CMB
        self.data = data[:, pick]
        self.liquid = np.array(liquid)[pick]
        self.owner = np.array(owners)[pick]
        self.dw = self.h * self.w
        self.dm = self.dw * self.z**2
        ix = np.where(self.liquid[:-1] != self.liquid[1:])[0] + 1
        self.regions = [slice(i, j) for i, j in zip(np.r_[0, ix], np.r_[ix, len(self.a)])]
        assert np.all(self.b[:-1] == self.a[1:])
        assert np.isclose(self.b[-1], 1.0 + setup.surface / RADIUS)
        assert len(self.regions) == (4 if setup.ocean else 3)

    def mask(self, d):
        return (self.hkm >= 0) & (self.hkm <= d)

    def prefix(self, f, reverse=False):
        """Integral from the inner boundary to each Gauss point or from it outward."""
        a = self.h * f
        cell = a @ self.w
        if reverse:
            totals = np.r_[np.cumsum(cell[:0:-1])[::-1], 0.0]
            return totals[:, None] + a @ (self.w - self.ic).T
        totals = np.r_[0.0, np.cumsum(cell[:-1])]
        return totals[:, None] + a @ self.ic.T

    def earth(self, d=0, dr=0.0):
        if d == "global":
            return Earth(self, 1.0 + dr, center=1.0 + dr)
        return Earth(self, 1 + dr * self.mask(d))


class Earth:
    def __init__(self, grid, factor, center=1.0):
        self.grid = grid
        self.rho = grid.data[0] * factor
        self.rhox = grid.data[6] * factor
        self.c0 = grid.data[1:6] * factor
        self.slope = grid.data[7:] * factor
        self.center = center
        self.g = (grid.inner_mass * center + grid.prefix(P4 * self.rho * grid.z**2)) / grid.z**2

    def moduli(self, nu):
        return self.c0 + self.slope * np.log(nu * 1.0e-6)


def operator(j, w2, x, rho, g, moduli, liquid):
    """Strong form on the physical variables U,R,P,q[,V,T]."""
    A, C, F, L, N = moduli[..., None]
    n = 4 if liquid else 6
    U, R, P, q, *tangent = np.eye(n)
    x, rho, g = x[..., None], rho[..., None], g[..., None]
    if liquid:
        V, T = (g * U + P - R / rho) / (x * w2), 0.0
    else:
        V, T = tangent
    f = (2 * U - j * V) / x
    Ux = (R - F * f) / C
    D = F * Ux + (A - N) * f
    Rx = rho * (q - w2 * U) + (2 * (D - R) + j * T + rho * g * (j * V - 4 * U)) / x
    Px = q - P4 * rho * U
    qx = (j * (P / x + P4 * rho * V) - 2 * q) / x
    out = [Ux, Rx, Px, qx]
    if not liquid:
        Vx = T / L + (V - U) / x
        Tx = -rho * w2 * V + (N * (j - 2) * V / x - 3 * T - D + rho * (g * U + P)) / x
        out.extend([Vx, Tx])
    return np.stack(out, axis=-2)


def regular(ell, moduli, x):
    """Regular subspace of the leading central system r dy/dr, y=(U,rR,P,rq,V,rT)."""
    j = ell * (ell + 1)
    A, C, F, L, N = moduli
    U, R, P, q, V, T = np.eye(6)
    f = 2 * U - j * V
    dU = (R - F * f) / C
    d = F * dU + (A - N) * f
    leading = np.array(
        [dU, 2 * d - R + j * T, q, j * P - q, T / L + V - U, N * (j - 2) * V - 2 * T - d]
    )
    # Left singular-power eigenvectors annihilate all regular solutions.
    val, vec = np.linalg.eig(leading.T)
    assert np.allclose(np.sort(val), [-ell - 2, -ell - 1, -ell, ell - 1, ell, ell + 1])
    assert np.max(np.abs(vec.imag)) < 1e-10
    bc = vec.real[:, val.real < 0].T * [1, x, 1, x, 1, x]
    # A sign-stable basis as frequency varies (identity on traction columns).
    return np.linalg.solve(bc[:, [1, 3, 5]], bc)


def transfer(op, h, grid):
    """Solve all implicit stage equations locally, before matching panels globally."""
    count, k, n, _ = op.shape
    blocks = grid.ic[None, :, :, None, None] * (h[..., None, None] * op)[:, None]
    full = blocks.transpose(0, 1, 3, 2, 4).reshape(count, k * n, k * n)
    y = np.linalg.solve(np.eye(k * n) - full, np.tile(np.eye(n), (k, 1)))
    stage = y.reshape(count, k, n, n)
    trans = np.eye(n) + np.einsum("ij,ijkl->ikl", h * grid.w, op @ stage)
    return trans, stage


class Boundary:
    """Assemble small propagators in a banded system with a copy on each side of slip."""

    band = 8

    def __init__(self, earth, ell):
        self.earth, self.ell = earth, ell
        g = earth.grid
        self.j = ell * (ell + 1)
        self.phases, self.length = [], 0
        for reg in g.regions:
            n = 4 if g.liquid[reg.start] else 6
            self.phases.append((reg, n, self.length))
            self.length += n * (reg.stop - reg.start + 1)
        self.center = earth.center * material(g.pieces[0], g.setup, np.zeros((1, 1)))[:, 0, 0]

    def matrix(self, nu, mode=False):
        e, m, k = self.earth, self.earth.grid, self.band
        w2 = (SCALE * nu) ** 2
        moduli = e.moduli(nu)
        mat = np.zeros((3 * k + 1, self.length), order="F")
        bp = np.zeros((self.length, 1), order="F")
        data = []

        def insert(i, j, block):
            mat[2 * k + i - j, j] = block

        bc = regular(self.ell, self.center[1:6] + np.log(nu * 1e-6) * self.center[7:], m.a[0])
        insert(np.arange(3)[:, None], np.arange(6), bc)
        for p, (reg, n, start) in enumerate(self.phases):
            op = operator(self.j, w2, m.z[reg], e.rho[reg], e.g[reg], moduli[:, reg], n == 4)
            tr, stage = transfer(op, m.h[reg], m)
            cells = len(tr)
            index = np.arange(n)[None, :]
            col = start + n * np.arange(cells)[:, None] + index
            row = col + n // 2
            insert(row[..., None], col[:, None, :], -tr)
            insert(row, col + n, 1.0)
            if mode:
                data.append((op, stage))
            end = start + cells * n
            i = end + n // 2
            if p + 1 < len(self.phases):
                # Four continuous traces and vanishing solid-side shear.
                ids = np.arange(4)
                insert(i + ids, end + ids, 1.0)
                insert(i + ids, end + n + ids, -1.0)
                insert(i + 4, end + 5 if n == 6 else end + n + 5, 1.0)
                if p == 1 and mode:
                    # At the CMB, omit R matching and impose U_solid=1.
                    # The dropped equation is an independent residual.
                    insert(i + 1, end + 1, 0.0)
                    insert(i + 1, end + n + 1, 0.0)
                    insert(i + 1, end + n, 1.0)
                    bp[i + 1, 0] = 1.0
            else:
                insert(i, end + 1, 1.0)
                insert(i + 1, end + 3, 1.0)
                insert(i + 1, end + 2, (self.ell + 1.0) / m.b[-1])
                if n == 6:
                    insert(i + 2, end + 5, 1.0)
        return mat, bp, data

    def factor(self, nu, mode=False):
        mat, bp, data = self.matrix(nu, mode)
        lu, piv, info = dgbtrf(mat, self.band, self.band, overwrite_ab=1)
        if info < 0 or (info and mode):
            raise ValueError(f"factorization failed, LAPACK {info}")
        return lu, piv, bp, data

    def determinant(self, nu):
        lu, piv, _, _ = self.factor(nu)
        diag = lu[2 * self.band]
        if np.any(diag == 0):
            return 0, -np.inf
        flips = np.count_nonzero(piv != np.arange(len(piv))) + np.count_nonzero(diag < 0)
        return (-1 if flips % 2 else 1), np.sum(np.log(abs(diag)))

    def root(self, lo, hi):
        cache = {v: self.determinant(v) for v in [lo, hi]}
        shift = max(c[1] for c in cache.values())

        def residual(v):
            if v not in cache:
                cache[v] = self.determinant(v)
            sign, size = cache[v]
            return sign * np.exp(np.clip(size - shift, -300.0, 300.0))

        return brentq(residual, lo, hi, xtol=2.0e-11)

    def survey(self, lo, hi, step):
        # Sign changes, not an assertion of spectral completeness.
        x = np.linspace(lo, hi, 1 + int(np.ceil((hi - lo) / step)))
        signs = np.array([self.determinant(v)[0] for v in x])
        return [self.root(x[i], x[i + 1]) for i in np.where(signs[:-1] * signs[1:] < 0)[0]]

    def solution(self, nu):
        e, m, k = self.earth, self.earth.grid, self.band
        w2 = (SCALE * nu) ** 2
        lu, piv, bp, data = self.factor(nu, True)
        state, info = dgbtrs(lu, k, k, bp, piv)
        assert info == 0
        y = np.zeros((6, *m.z.shape))
        dy = np.zeros_like(y)
        traces = []
        for (reg, n, start), (op, stage) in zip(self.phases, data):
            count = reg.stop - reg.start + 1
            ys = state[start : start + n * count].reshape(count, n)
            traces.append((ys[0], ys[-1]))
            values = stage @ ys[:-1, None, :, None]
            y[:n, reg] = values[..., 0].transpose(2, 0, 1)
            dy[:n, reg] = (op @ values)[..., 0].transpose(2, 0, 1)
            if n == 4:
                x, g, rho, rhox = m.z[reg], e.g[reg], e.rho[reg], e.rhox[reg]
                U, R, P, _ = y[:n, reg]
                Ux, Rx, Px, _ = dy[:n, reg]
                gx = P4 * rho - 2 * g / x
                V = (g * U + P - R / rho) / (x * w2)
                y[4, reg] = V
                dy[4, reg] = ((gx * U + g * Ux + Px - Rx / rho + R * rhox / rho**2) / w2 - V) / x
        return Mode(self, nu, y, dy, traces)


class Mode:
    def __init__(self, bvp, nu, y, dy, traces):
        self.earth, self.grid = bvp.earth, bvp.earth.grid
        self.ell, self.j, self.nu = bvp.ell, bvp.j, nu
        self.w2 = (SCALE * nu) ** 2
        self.c = self.earth.moduli(nu)
        self.U, self.R, self.P, self.q, self.V, self.T = y
        self.Ux, self.Rx, self.Px, self.qx, self.Vx, self.Tx = dy
        self.traces = traces
        self.inertia = self.dot(self)

    def dot(self, other):
        assert self.ell == other.ell and np.array_equal(self.grid.z, other.grid.z)
        return np.sum(self.grid.dm * self.earth.rho * (self.U * other.U + self.j * self.V * other.V))

    def overlap(self, other):
        # Both norms use the same (reference) mass metric, also under perturbation.
        other_norm = np.sum(self.grid.dm * self.earth.rho * (other.U**2 + self.j * other.V**2))
        return abs(self.dot(other)) / np.sqrt(self.inertia * other_norm)

    def checks(self):
        jumps, shear = [], []
        for (_, a), (b, _) in zip(self.traces[:-1], self.traces[1:]):
            jumps.extend(a[:4] - b[:4])
            shear.append(a[5] if len(a) == 6 else b[5])
        last = self.traces[-1][1]
        outside = [last[1], last[3] + (self.ell + 1) * last[2] / self.grid.b[-1], *last[5:]]
        below, above = self.traces[1][1], self.traces[2][0]
        g = self.grid
        i = g.regions[2].start
        rho = self.earth.center * g.pieces[1][1, -1] / RHO
        gc = (g.inner_mass * self.earth.center + P4 * np.sum(self.earth.rho[:i] * g.dm[:i])) / g.a[
            i
        ] ** 2
        vf = (gc * below[0] + below[2] - below[1] / rho) / (g.a[i] * self.w2)
        return {
            "jumpmax": max(map(abs, jumps + shear + outside)),
            "Vfluid": vf,
            "Vsolid": above[4],
            "Vjump": above[4] - vf,
            "I": self.inertia,
        }
