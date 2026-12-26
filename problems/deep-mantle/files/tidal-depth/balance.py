"""Cross-check the fixed-sphere examples using pressure and full gradient tensors.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See balance.md.
No data files, downloads or output files. Run with the other modules present.
"""

from functools import lru_cache

import earth
import interface as it
import numpy as np
import slip_test
from harmonics import gaunt
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.special import roots_legendre, sph_harm_y


def angular(l, m, x):
    """Orthonormal components in the unit sphere frame, at longitude 0."""
    f, d, h = sph_harm_y(l, m, np.arccos(x), 0, diff_n=2)
    y = np.sqrt(1 - x * x)
    grad = np.stack((d[:, 0], d[:, 1] / y), axis=-1)
    a = (h[:, 0, 1] - x / y * d[:, 1]) / y
    b = h[:, 1, 1] / y**2 + x / y * d[:, 0]
    hess = np.stack((h[:, 0, 0], a, a, b), axis=1).reshape(-1, 2, 2)
    return f, grad, hess


def bases(l, m, x):
    """Columns are the six radial variables U', V', P', U/r, V/r, P/r."""
    y, g, h = angular(l, m, x)
    u = np.zeros((len(x), 6, 3), complex)
    a = np.zeros((len(x), 6, 3, 3), complex)
    u[:, 3, 0] = y
    u[:, 4, 1:] = g
    a[:, 0, 0, 0] = y
    a[:, 1, 1:, 0] = g
    a[:, 3, 0, 1:] = g
    a[:, 4, 0, 1:] = -g
    a[:, 3, 1:, 1:] = y[:, None, None] * np.eye(2)
    a[:, 4, 1:, 1:] = h
    p = np.zeros_like(u)
    p[:, 2, 0] = y
    p[:, 5, 1:] = g
    d = a.trace(axis1=2, axis2=3)
    dev = (a + a.swapaxes(2, 3)) / 2 - d[:, :, None, None] * np.eye(3) / 3
    return u, a, p, d, dev


@lru_cache(None)
def angular_work(s, l, t):
    """11 angular contractions; test rows, incident columns. No Gaunt reduction."""
    x, w = roots_legendre(36)
    f, g, h = angular(s, t, x)
    h0 = h + s * (s + 1) / 2 * f[:, None, None] * np.eye(2)
    u, A, p, d, E = bases(2, 2, x)
    v, B, z, e, F = [y.conj() for y in bases(l, t + 2, x)]
    dot = np.einsum
    uv = dot("xai,xbi->xab", v, u)
    rr = dot("xa,xb->xab", v[:, :, 0], u[:, :, 0])
    mix = dot("xai,xi,xb->xab", v[:, :, 1:], g, u[:, :, 0]) + dot(
        "xa,xi,xbi->xab", v[:, :, 0], g, u[:, :, 1:]
    )
    dd = dot("xa,xb->xab", e, d)
    scalars = [
        dd,
        2 * dot("xaij,xbij->xab", F, E),
        dot("xai,xbi->xab", v, p) + dot("xai,xbi->xab", z, u),
        uv,
        rr,
        uv - rr,
        dot("xaij,xbji->xab", B, A) - dd,
        dot("xaij,xbij->xab", B[:, :, :, 1:], A[:, :, :, 1:]),
    ]
    others = [
        mix,
        dot("xai,xij,xbj->xab", v[:, :, 1:], h, u[:, :, 1:]),
        dot("xaij,xjk,xbik->xab", B[:, :, :, 1:], h0, A[:, :, :, 1:]),
    ]
    table = np.array([f[:, None, None] * v for v in scalars] + others)
    integral = 2 * np.pi * dot("x,kxab->kab", w, table)
    assert abs(integral.imag).max() < 2e-11
    # Longitudes cancel for m_out=t+2. Boundary slip gradient contraction.
    inter = 2 * np.pi * (w @ (f * (v[:, 4, 1:] * u[:, 4, 1:]).sum(1)))
    return integral.real, inter.real


def radial_work(e, s, l, t, variant, state, source):
    (q, qp, qpp), qb, _, frac, _ = state
    r, rho, g = e.r, e.rho, e.g
    dr = rho * (source + frac)
    R = rho * q
    mean = np.zeros_like(r)
    dev = np.zeros_like(r)
    S = ~e.fluid
    R[S], _, ar, at = it.prestress(
        r[S], rho[S], g[S], source[S], q[S], qp[S], qb, s, variant
    )
    mean[S] = -r[S] * ar / 2
    dev[S] = (mean[S] - at) / (s * (s + 1) / 2 - 1)
    # Raw first variation using Hess(Phi), pressure * (tr(A B)-tr(A)tr(B)),
    # and the tangential residual stress. Hold liquid K fixed.
    weights = np.array(
        [
            e.k * source,
            e.mu * source,
            dr * r,
            -e.omega2 * dr * r**2,
            (dr * (3 * rho - 2 * g / r) + rho * qpp) * r**2,
            (dr * g + rho * qp) * r,
            -R,
            mean,
            rho * (r * qp - q),
            rho * q,
            dev,
        ]
    )
    theta, edge = angular_work(s, l, t)
    return weights.T @ theta.reshape(len(weights), 36), edge


def boundary(qb, gradient):
    """Matrices on (U, V_solid, V_fluid). The normal is outward from the fluid."""
    d, a = np.array([0.0, -1.0, 1.0]), np.array([1.0, -1.0, 0.0])
    pair = np.outer(d, a) + np.outer(a, d) - np.outer(d, d)
    for i, (r, sign, rho) in enumerate([(it.A, -1, it.RHO_A), (it.B, 1, it.RHO_B)]):
        yield i, sign * r * rho * qb[i] * gradient * pair


def off_diagonal():
    e = earth.Earth(10)
    k = it.comparison(e, (191, 200), 8)
    source = (e.H > 191) & (e.H < 200)

    def radial(f):
        return np.stack([*f[3:6], *(v / e.r for v in f[:3])], axis=1)

    def at(f, i):
        return np.r_[it.edge(e, f, i), it.edge(e, f, i, True)[1]]

    worst = 0.0
    count = 0
    for s in range(2, 9):
        state = it.static(e, s, source, True)
        for l in earth.outputs(s):
            # t=-2 permits even l=0. Also check a different order when possible.
            for t in sorted({-2, min(s, l - 2)}):
                for variant in (1, 2):
                    v, itg = radial_work(e, s, l, t, variant, state, source)
                    y = e.adj[l]
                    ans = -(e.w * e.r**2) @ np.einsum(
                        "xi,xij,xj->x", radial(y), v.reshape(-1, 6, 6), radial(e.fw)
                    )
                    for i, mat in boundary(state[1], itg):
                        ans -= at(y, i) @ mat @ at(e.fw, i)
                    m = k[f"stress-{variant}"]
                    target = gaunt(s, t, l) * (m[s, l, 200] - m[s, l, 191]).sum()
                    worst = max(worst, abs(ans - target))
                    count += 1
    print(
        "stress: 3-D pressure form vs integrated pairing, rows and maximum",
        count,
        worst,
    )
    assert worst < 3e-10


def matrix(e, ids, a, b, n, state, src, variant, batches):
    terms, gradient = radial_work(e, 2, 2, 0, variant, state, src)
    blocks = np.empty((len(ids), 9, 9))
    for span, r, vol, fun, _ in batches():
        sl = slice(5 * span.start, 5 * span.stop)
        np.testing.assert_allclose(r[:, 0], e.r[sl], atol=5e-16, rtol=0)
        z = np.stack([*fun[3:6], *(v / r for v in fun[:3])], axis=1)
        work = terms[sl].reshape(-1, 6, 6)
        blk = ((z.transpose(0, 2, 1) @ work) @ z) * vol[:, :, None]
        blocks[span] = blk.reshape(-1, 5, 9, 9).sum(axis=1)
    i, j = np.broadcast_arrays(ids[:, :, None], ids[:, None, :])
    rows, cols, vals = [z.ravel() for z in (i, j, blocks)]
    for k, m in boundary(state[1], gradient):
        u = 2 * (a, b)[k]
        at = np.array([u, u + n, 3 * n + k])
        rows = np.r_[rows, at.repeat(3)]
        cols = np.r_[cols, np.tile(at, 3)]
        vals = np.r_[vals, m.ravel()]
    mat = coo_matrix((vals, (rows, cols)), shape=(3 * n + 2, 3 * n + 2)).tocsc()
    assert abs(mat - mat.T).max() < 1e-10
    return (mat + mat.T) * 0.5


def direct(step, nodes, ids, a, b, n, A, free, rhs, invert, incident, adj, batches):
    # Use the original P2 stiffness with an independently assembled variation.
    e = earth.Earth(step)
    np.testing.assert_allclose(e.X, nodes, rtol=0, atol=3e-16)
    k = it.comparison(e, (191, 200), 2)
    src = (e.H > 191) & (e.H < 200)
    state = it.static(e, 2, src, True)
    for variant in (1, 2):
        tag = f"stress-{variant}"
        model = matrix(e, ids, a, b, n, state, src, variant, batches)
        load = -model @ incident
        sol = invert(load)
        fluid = 0.0
        for span, r, vol, fun, fields in batches():
            coeff = np.repeat(sol[ids[span]], 5, axis=0)
            u, v, d = [(fun[j] * coeff).sum(axis=1) for j in (0, 1, 6)]
            fluid += (vol[:, 0] * (fields[1][:, 0] == 0)) @ (u * u + 6 * v * v + d * d)
        exact = sol[n - 1]
        error = abs(exact - it.movement(k[tag]))
        reciprocity = abs(exact - adj @ load)
        print(
            f"{tag} U(1) {exact:.12g} V(b-) {sol[-1]:.10g} fluid_Hdiv {np.sqrt(fluid):.10g} "
            f"adjoint_error {error:.3g} reciprocity {reciprocity:.3g}"
        )
        assert max(error, reciprocity) < 2e-10 and np.sqrt(fluid) < 0.01
        if step == 10.0:
            # Centred differences of the projected AFFINE pencil only.
            # No claim that finite epsilon models solve a nonlinear Earth problem.
            def surface(t, model=model):
                M = (A + t * model)[free, :][:, free].tocsc()
                return splu(M).solve(rhs[free])[np.searchsorted(free, n - 1)]

            for eps in (0.04, 0.02, 0.01):
                fd = (surface(eps) - surface(-eps)) / (2 * eps)
                print(
                    f"affine block step {eps:g}, dU {fd:.12g}, error {abs(fd - exact):.4g}"
                )
            assert abs(fd - exact) < 1e-7


def static_check(n):
    """Axisymmetric nonlinear fluid example, only to test the equilibrium tangent.

    Prescribe mantle Y20 density, keep both interfaces fixed. Iterate the
    Newton potential of F(Phi)-F(Phi0) using even Legendre degrees 0..10.
    Integrate each radial primitive on one Gauss grid by interpolation.
    """
    from numpy.polynomial import legendre as leg
    from numpy.polynomial.polynomial import polyval

    x, w = roots_legendre(n)
    r = (it.B + it.A + (it.B - it.A) * x) / 2
    w *= (it.B - it.A) / 2
    v = leg.legvander(x, n - 1)
    anti = leg.legint(np.eye(n), lbnd=-1)
    integ = (it.B - it.A) / 2 * leg.legvander(x, n) @ anti @ np.linalg.inv(v)
    t, weights = roots_legendre(16)
    P = leg.legvander(t, 10)[:, ::2]
    degrees = np.arange(0, 11, 2)
    transform = weights[:, None] * P * (2 * degrees + 1) / 2

    def phi0(y):
        # Primitive of g with an irrelevant constant offset.
        mass0 = it.g_fluid(it.A) * it.A**2
        value = -mass0 / y
        for j, c in enumerate(it.LIQ):
            value += 3 * c / (j + 3) * (y ** (j + 2) / (j + 2) + it.A ** (j + 3) / y)
        return value

    # Analytic continuation only a short distance beyond the two faces.
    def density_change(shift):
        y = r[:, None] + shift / it.g_fluid(r)[:, None]
        for _ in range(3):
            y -= (phi0(y) - phi0(r)[:, None] - shift) / it.g_fluid(y)
        assert np.min(y) > it.A - 1e-4 and np.max(y) < it.B + 1e-4
        assert abs(phi0(y) - phi0(r)[:, None] - shift).max() < 2e-14
        return polyval(y, it.LIQ) - polyval(r, it.LIQ)[:, None]

    def green(frac):
        vals = frac @ transform
        k = degrees[None, :]
        rad = r[:, None]
        inside = (integ @ (rad ** (k + 2) * vals)) / rad ** (k + 1)
        outside = ((w - integ) @ (rad ** (1 - k) * vals)) * rad**k
        return (-3 * (inside + outside) / (2 * k + 1)) @ P.T

    q0 = -0.6 * slip_test.integral(slip_test.MANTLE, slip_test.A1, slip_test.A2, -1)
    y20 = P[:, 1] * np.sqrt(5 / (4 * np.pi))
    src = q0 * r[:, None] ** 2 * y20
    ref = q0 * it.B**2 * it.response(2)(r)[0][:, None] * y20
    ref_rho = (polyval(r, it.DLIQ) / it.g_fluid(r))[:, None] * ref

    def fixed_point(eta):
        q = eta * src
        for _ in range(60):
            new = eta * src + green(density_change(q))
            if abs(new - q).max() < 2e-16:
                return np.array([new, density_change(new)])
            q = new
        raise ArithmeticError("fluid fixed point")

    for eps in (0.06, 0.03, 0.015):
        positive, negative = fixed_point(eps), fixed_point(-eps)
        even = (positive[0] + negative[0]) @ transform / (2 * eps**2)
        assert np.min(abs(even[:, [0, 2]]).max(axis=0)) > 1.0e-10
        print("  even-part sup, degrees 0 and 4", abs(even[:, [0, 2]]).max(axis=0))
        diff = (positive - negative) / (2 * eps)
        err = np.abs(diff - [ref, ref_rho]).max(axis=(1, 2))
        print("nonlinear fluid grid, step, max absolute dPhi, drho errors", n, eps, err)
    assert err.max() < 2e-10


def check_tractions():
    """Test div(delta T) and both interface tractions against P2 fields.

    Evaluate T:grad(w) and the body force, without differentiating the
    prescribed stress here.  The radial tests are independent in each of
    the three regions, so failure on one side cannot cancel on the other.
    """
    x, weights = roots_legendre(36)
    e = earth.Earth(10)
    source = (e.H > 191) & (e.H < 200)
    r, rho = e.r, e.rho
    k = len(e.X)
    n = 2 * k - 1
    index = 2 * e.e[:, None] + np.arange(3)
    left, right = [int(np.argmin(abs(e.X - v))) for v in (it.A, it.B)]
    zones = ((0, left), (left, right), (right, k - 1))
    worst = bad = 0.0
    total = 0
    for s in range(2, 9):
        (q, qp, _), qb, _, frac, _ = it.static(e, s, source, True)
        c = s * (s + 1)
        load = rho * (e.g * (source + frac) + qp)
        traction = np.r_[
            0.0, it.A**2 * it.RHO_A * qb[0], it.B**2 * it.RHO_B * qb[1], 0.0
        ]
        for m in (0, s):
            y, g, h = angular(s, m, x)
            h0 = h + 0.5 * c * y[:, None, None] * np.eye(2)

            def integral(a, b):
                return (
                    2 * np.pi * weights @ (a * b.conj()).real.reshape(len(x), -1).sum(1)
                )

            yy = integral(y, y)
            gg = integral(g, g)
            hy = integral(h.trace(axis1=1, axis2=2), y)
            hh = integral(h0, h)
            for variant in (1, 2):
                R = rho * q
                M, N = np.zeros_like(r), np.zeros_like(r)
                z = ~e.fluid
                R[z], _, ar, at = it.prestress(
                    r[z], rho[z], e.g[z], source[z], q[z], qp[z], qb, s, variant
                )
                M[z] = -r[z] * ar / 2
                N[z] = (M[z] - at) / (c / 2 - 1)
                d = e.w * r * r * R * yy
                a = e.w * r * (2 * (R + M) + load * r) * yy
                b = e.w * r * (hy * (R + M) + hh * N + gg * rho * q)
                ur = d[:, None] * e.B + a[:, None] * e.N
                vt = b[:, None] * e.N
                for i, (start, stop) in enumerate(zones):
                    mask = (e.e >= start) & (e.e < stop)
                    # Weak balance equals the outward boundary flux.
                    u, v = np.zeros((2, n))
                    np.add.at(u, index[mask], ur[mask])
                    np.add.at(v, index[mask], vt[mask])
                    # Control: omit endpoint work on a region in isolation.
                    bad = max(bad, abs(u).max())
                    u[2 * start] += traction[i]
                    u[2 * stop] -= traction[i + 1]
                    worst = max(worst, abs(u).max(), abs(v).max())
                    total += 1
    print(
        "P2 static equilibrium: regions, max residual and omitted-flux control",
        total,
        worst,
        bad,
    )
    assert total == 84 and worst < 1e-12 and bad > 1e-6


def main():
    check_tractions()
    for n in (28, 56):
        static_check(n)
    off_diagonal()
    for step in (10.0, 2.5, 0.625):
        print("max step", step)
        slip_test.solve(step, None, additional=direct)
    print("PASS")


if __name__ == "__main__":
    main()
