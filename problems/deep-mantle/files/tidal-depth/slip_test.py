"""A tangential test at a slipping fluid boundary, degree two.

OpenSciLang / dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
Model coefficients from Dziewonski & Anderson (1981), Table I.
Diagnostic and reference details in slip-interface.md.
No data downloads or output files. The default test uses only Python.
--fem adds NumPy and SciPy. --earth also imports the accompanying earth.py.
"""

import argparse
from itertools import pairwise
from math import ceil, fsum, log, pi, sqrt

R, C, ICB = 6371.0, 3480.0, 1221.5  # km
B = C / R
A1, A2 = (C + 191) / R, (C + 200) / R
UNIT = 5.515  # g/cm^3
MANTLE = (7.9565, -6.4761, 5.5283, -3.0807)
LIQUID = (12.5815, -1.2638, -3.6426, -5.5281)
J = -2 / 7 * sqrt(5 / (4 * pi))


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def poly(coeff, x):
    return sum(a * x**i for i, a in enumerate(coeff))


def integral(y, x0, x1, power, logarithm=log):
    """Integral of density polynomial y(t)/UNIT times t**power."""

    def term(n):
        return logarithm(x1 / x0) if n == 0 else (x1**n - x0**n) / n

    return sum(a * term(i + power + 1) for i, a in enumerate(y)) / UNIT


def average(fn, n=256):
    """Composite Simpson rule on [0,1]."""
    return (
        fn(0.0) + fn(1.0) + fsum((4 if i % 2 else 2) * fn(i / n) for i in range(1, n))
    ) / (3 * n)


def wedge():
    # U = 1, V = 0 on the test support. The angular integral is also
    # checked by integrating |Y22|^2 Y20 in x = cos(theta).
    integ = (
        4
        * pi
        * average(
            lambda t: (
                15
                / (32 * pi)
                * (1 - t * t) ** 2
                * sqrt(5 / (16 * pi))
                * (3 * t * t - 1)
            ),
            2048,
        )
    )
    check(abs(integ - J) < 2e-13, "Gaunt integral")
    q = -0.6 * integral(MANTLE, A1, A2, -1)
    num = (
        -0.6
        * (A2 - A1)
        * average(
            lambda t: poly(MANTLE, A1 + (A2 - A1) * t) / (UNIT * (A1 + (A2 - A1) * t))
        )
    )
    check(abs(q - num) < 2e-15, "shell Green integral")

    def rho(x):
        return poly(LIQUID, x) / UNIT

    def drho(x):
        return poly([i * a for i, a in enumerate(LIQUID) if i], x) / UNIT

    scale = -1.5 * J * q
    limit = scale * rho(B) * B**3

    def evaluate(h, value, slope):
        def r(t):
            return B - h * (1 - t)

        # Direct action before integration by parts and a separate
        # integrated formula, including the one-sided endpoint term.
        load = scale * average(
            lambda t: rho(r(t)) * r(t) ** 2 * (7 * h * value(t) + r(t) * slope(t))
        )
        rest = h * average(
            lambda t: (4 * rho(r(t)) - r(t) * drho(r(t))) * r(t) ** 2 * value(t)
        )
        check(
            abs(load - limit * value(1.0) - scale * rest) < abs(limit) * 2e-10,
            "integration by parts",
        )
        norm = sqrt(h * average(lambda t: (6 * r(t) ** 2 + 36) * value(t) ** 2))
        return load, norm

    print(f"Local trial U=1,V=0. J, Q(b), limit: {J:.12g} {q * B**2:.12g} {limit:.12g}")
    print("width_km Hdiv wedge_load abs_load/Hdiv zero_end_ratio")
    last = None
    for width in (10.0, 2.5, 0.625, 0.15625, 0.0390625):
        h = width / R
        wload, wnorm = evaluate(h, lambda t: t, lambda t: 1.0)
        zload, znorm = evaluate(h, lambda t: 4 * t * (1 - t), lambda t: 4 - 8 * t)
        ratios = abs(wload) / wnorm, abs(zload) / znorm
        print(f"{width:g} {wnorm:.9g} {wload:.11g} {ratios[0]:.9g} {ratios[1]:.9g}")
        if last:
            check(ratios[0] > 1.95 * last[0] and ratios[1] < 0.52 * last[1], "scaling")
        last = ratios
    check(abs(wload / limit - 1) < 4e-5, "wedge limit")


# Optional numerical experiment. All polynomial coefficients use r/R,
# g/cm^3 and km/s. Isotropic PREM, 1 s, top ocean replaced by upper crust.
LAYERS = (
    (ICB, (13.0885, 0, -8.8381), (11.2622, 0, -6.364), (3.6678, 0, -4.4475)),
    (C, LIQUID, (11.0487, -4.0362, 4.8023, -13.5732), (0.0,)),
    (
        3630.0,
        MANTLE,
        (15.3891, -5.3181, 5.5242, -2.5514),
        (6.9254, 1.4672, -2.0834, 0.9783),
    ),
    (
        5600.0,
        MANTLE,
        (24.952, -40.4673, 51.4832, -26.6419),
        (11.1671, -13.7818, 17.4575, -9.2777),
    ),
    (
        5701.0,
        MANTLE,
        (29.2766, -23.6027, 5.5242, -2.5514),
        (22.3459, -17.2473, -2.0834, 0.9783),
    ),
    (5771.0, (5.3197, -1.4836), (19.0957, -9.8672), (9.9839, -4.9324)),
    (5971.0, (11.2494, -8.0298), (39.7027, -32.6166), (22.3512, -18.5856)),
    (6151.0, (7.1089, -3.8045), (20.3926, -12.2569), (8.9496, -4.4597)),
    (6346.6, (2.691, 0.6924), (4.1875, 3.9382), (2.1519, 2.3481)),
    (6356.0, (2.9,), (6.8,), (3.9,)),
    (R, (2.6,), (5.8,), (3.2,)),
)
G0 = 4 * pi * 6.67430e-11 * (1000 * UNIT) * (1000 * R) / 3
OMEGA2 = (2 * pi * 1.93227362 / 86400) ** 2 * (1000 * R / G0)


def radial_fields(r, np):
    density, mu, bulk, gravity = np.empty((4, len(r)))
    mass = a = 0.0
    for edge, d, vp, vs in LAYERS:
        b = edge / R
        mask = (a < r) & (r < b)
        z = r[mask]
        density[mask] = poly(d, z) / UNIT
        factor = 1000 * density[mask] / (G0 * R)
        mu[mask] = factor * poly(vs, z) ** 2
        bulk[mask] = factor * poly(vp, z) ** 2 - 4 * mu[mask] / 3
        gravity[mask] = (mass + 3 * integral(d, a, z, 2)) / z**2
        mass += 3 * integral(d, a, b, 2)
        a = b
    z = np.clip(r, A1, A2)
    inner = integral(MANTLE, A1, z, 4)
    outer = integral(MANTLE, z, A2, -1, np.log)
    Q = -0.6 * (inner / r**3 + r**2 * outer)
    Qp = -0.6 * (-3 * inner / r**4 + 2 * r * outer)
    shell = (r > A1) & (r < A2)
    Qpp = 3 * density * shell - 2 * Qp / r + 6 * Q / r**2
    return density, mu, bulk, gravity, Q, Qp, Qpp, shell


def collar(nodes, top, ids, forcing, tangent):
    """A divergence-free test supported on the last four fluid P2 cells.

    Correct the radial profile by two C1 splines. The resulting coupling
    to both discrete harmonic potential lifts vanishes. An interior test
    potential then cancels *all* potential degrees of freedom on the patch.
    """
    import numpy as np

    edges = nodes[top - 4 : top + 1]
    h = (edges[-1] - edges[0]) / 4
    check(max(abs(np.diff(edges) / h - 1)) < 1e-10, "equal collar cells")
    q, wt = np.polynomial.legendre.leggauss(5)
    ix = 2 * np.arange(4)[:, None] + np.arange(3)
    N = np.zeros((20, 9))
    dN = np.zeros_like(N)
    for j, idx in enumerate(ix):
        sl = slice(5 * j, 5 * j + 5)
        N[sl, idx] = np.array([q * (q - 1) / 2, 1 - q**2, q * (q + 1) / 2]).T
        dN[sl, idx] = np.array([q - 0.5, -2 * q, q + 0.5]).T * 2 / np.diff(edges)[j]

    x = np.arange(9) / 2
    rx = np.interp(x, np.arange(5), edges)
    r = N @ rx
    vol = (np.diff(edges)[:, None] * wt / 2).ravel() * r**2
    rho, _, _, g, *_ = radial_fields(r, np)
    drho = poly([i * a for i, a in enumerate(LIQUID) if i], r) / UNIT
    G = dN.T @ (vol[:, None] * dN) + N.T @ ((6 * vol / r**2)[:, None] * N)
    H = np.column_stack([np.ones(9), x])
    H[1:-1] = -np.linalg.solve(G[1:-1, 1:-1], G[1:-1, [0, -1]] @ H[[0, -1]])

    # Cardinal quadratic spline, and the two-cell endpoint profile.
    def profiles(power):
        def ramp(shift):
            return np.maximum(x - shift, 0.0) ** power * (1 if power == 2 else 2)

        def bubble(i):
            return (ramp(i) - 3 * ramp(i + 1) + 3 * ramp(i + 2) - ramp(i + 3)) / 2

        return np.column_stack([ramp(2) / 4 - ramp(3), bubble(0), bubble(1)])

    shapes = profiles(2)
    moments = (N @ H).T @ ((vol * drho / h)[:, None] * (N @ shapes))
    c = np.r_[1.0, np.linalg.solve(moments[:, 1:], -moments[:, 0])]
    check(np.linalg.norm(moments @ c) < 1e-12, "harmonic moments")
    W = -6 * h * (shapes @ c) / B
    w = 2 * W / 6 - rx * (profiles(1) @ c) / B
    Rv, Sv = N @ W, N @ w
    div = dN @ W + (2 * Rv - 6 * Sv) / r
    check(
        max(abs(div)) < 5e-10 and W[-1] == w[0] == W[0] == 0 and abs(w[-1] - 1) < 1e-13,
        "collar geometry",
    )
    # G z / 3 = int rho' W N. Check all 9 rows including the two endpoints.
    rhs = N.T @ (vol * drho * Rv)
    z = np.zeros(9)
    z[1:-1] = 3 * np.linalg.solve(G[1:-1, 1:-1], rhs[1:-1])
    checks = G @ z / 3 + dN.T @ (vol * rho * Rv) + N.T @ (vol * rho * 6 * Sv / r)
    check(max(abs(checks)) < 2e-13, "potential cancellation")
    br = rho * ((3 * rho - 4 * g / r - OMEGA2) * Rv + 6 * g * Sv / r + dN @ z)
    bs = rho * (g * Rv / r - OMEGA2 * Sv + (N @ z) / r)
    dual = sqrt(vol @ (br**2 + 6 * bs**2))
    local = ids[top - 4 : top].reshape(4, 3, 3)
    indices = np.column_stack(
        (local[0, :, 0], local[:, :, 1:].transpose(1, 0, 2).reshape(3, 8))
    )
    test = np.stack((W, w, z))
    load = (forcing[indices] * test).sum()
    u, v, _ = tangent[indices, 0] @ N.T
    work = vol @ (br * u + 6 * bs * v)
    norm = sqrt(vol @ (u**2 + 6 * v**2))
    check(abs(work - load) < 3e-12 and abs(load) / dual <= norm, "collar estimate")
    print(
        f"collar c {c[1]:.9g} {c[2]:.9g} load {load:.11g} dual {dual:.9g} "
        f"lower {abs(load) / dual:.9g} L2 {norm:.9g} "
        f"div {max(abs(div)):.3g} cancel {max(abs(checks)):.3g} work_error {abs(work - load):.3g}"
    )
    return norm, abs(load) / dual


def solve(step, reference=None, additional=None, profile=None, end_tests=False, match=None):
    """Independent P2 forward, adjoint, and first-variation assemblies.

    Unknowns on each element are U, V, P, three nodal values each.
    Liquid V has two separate endpoint DOFs. Linear combinations in the
    integrands below are evaluations of basis functions, not mass lumping.
    """
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    limits = sorted(
        {
            0.0,
            *(layer[0] for layer in LAYERS),
            *(
                C + h
                for h in (
                    50,
                    100,
                    150,
                    191,
                    200,
                    250,
                    300,
                    350,
                    391,
                    500,
                    600,
                    667,
                    680,
                    700,
                    891,
                )
            ),
        }
    )
    nodes = (
        np.r_[
            0.0,
            np.concatenate(
                [
                    np.linspace(a, b, 1 + ceil((b - a) / step))[1:]
                    for a, b in pairwise(limits)
                ]
            ),
        ]
        / R
    )
    nele = len(nodes) - 1
    n = 2 * nele + 1
    a, b = [int(np.argmin(abs(nodes - r / R))) for r in (ICB, C)]
    ix = 2 * np.arange(nele)[:, None] + np.arange(3)
    iv = ix + n
    iv[a, 0], iv[b - 1, 2] = 3 * n, 3 * n + 1
    ids = np.hstack([ix, iv, ix + 2 * n])
    size = 3 * n + 2
    q, wt = np.polynomial.legendre.leggauss(5)
    blocks = np.empty((nele, 9, 9))

    def batches():
        for lo in range(0, nele, 256):
            hi = min(lo + 256, nele)
            left, right = nodes[lo:hi], nodes[lo + 1 : hi + 1]
            mid, h = (left + right) / 2, (right - left) / 2
            r = (mid[:, None] + np.outer(h, q)).reshape(-1, 1)
            vol = np.outer(h, wt).reshape(-1, 1) * r**2
            z = np.tile(q, hi - lo)
            N = np.column_stack((z * (z - 1) / 2, 1 - z * z, z * (z + 1) / 2))
            dN = np.column_stack((z - 0.5, -2 * z, z + 0.5)) / np.repeat(h, 5)[:, None]
            zero = N * 0
            U, V, P = [
                np.roll(np.hstack((N, zero, zero)), j, axis=1) for j in (0, 3, 6)
            ]
            dU, dV, dP = [
                np.roll(np.hstack((dN, zero, zero)), j, axis=1) for j in (0, 3, 6)
            ]
            D, S = dU + (2 * U - 6 * V) / r, dV + (U - V) / r
            fields = [v[:, None] for v in radial_fields(r.ravel(), np)]
            yield slice(lo, hi), r, vol, (U, V, P, dU, dV, dP, D, S), fields

    for sel, r, vol, fun, fields in batches():
        U, V, P, dU, _dV, dP, D, S = fun
        rho, mu, K, g = fields[:4]
        local = np.zeros((len(r), 9, 9))

        def add(c, x, y, local=local, vol=vol):
            local[:] += ((vol * c) * x)[:, :, None] * y[:, None, :]

        add(K, D, D)
        add(3 * mu, dU - D / 3, dU - D / 3)
        add(6 * mu, S, S)
        add(24 * mu / r**2, V, V)
        add(rho * (3 * rho - 4 * g / r - OMEGA2), U, U)
        add(-6 * rho * OMEGA2, V, V)
        add(12 * rho * g / r, U, V)
        add(2 * rho, dP, U)
        add(12 * rho / r, P, V)
        add(1 / 3, dP, dP)
        add(2 / r**2, P, P)
        m = local.reshape(-1, 5, 9, 9).sum(1)
        blocks[sel] = (m + m.transpose(0, 2, 1)) / 2
    blocks[-1, -1, -1] += 1.0  # (l+1)/3
    i, j = np.broadcast_arrays(ids[:, :, None], ids[:, None, :])
    A = coo_matrix((blocks.ravel(), (i.ravel(), j.ravel())), shape=(size, size)).tocsc()
    free = np.delete(np.arange(size), [0, n, 2 * n])
    lu = splu(A[free, :][:, free].tocsc())

    def invert(rhs):
        out = np.zeros_like(rhs)
        out[free] = lu.solve(rhs[free])
        return out

    rhs = np.zeros((size, 2))
    rhs[3 * n - 1, 0], rhs[n - 1, 1] = -5 / 3, 1.0
    incident, adj = invert(rhs).T

    def load_for(incident):
        forcing = np.zeros(size)
        for sel, r, vol, fun, fields in batches():
            U, V, P, dU, dV, dP, D, S = fun
            rho, mu, K, g, Q, Qp, Qpp, shell = fields
            coeff = np.repeat(incident[ids[sel]], 5, axis=0)
            u, v, p, du, dv, dp, d, s = [(f * coeff).sum(1, keepdims=True) for f in fun]
            # Angular Gaunt factor removed. For s=l=2 all mixed gradient
            # contractions are 3*J. Density varies at fixed Vs,Vb in shell.
            elastic = K * d * D + mu * (
                3 * (du - d / 3) * (dU - D / 3) + 3 * s * S - 24 * v * V / r**2
            )
            explicit = rho * (
                (3 * rho - 2 * g / r) * u * U
                + g / 2 * ((du - d) * U + u * (dU - D) + 3 * (u * V + U * v) / r)
                + dp * U
                + dP * u
                + 3 * (p * V + P * v) / r
                - OMEGA2 * (u * U + 3 * v * V)
            )

            def zpair(x, y, dx, dy, r=r, Q=Q, Qp=Qp, Qpp=Qpp):
                return (
                    x * Qp + 3 * y * Q / r,
                    dx * Qp + x * Qpp + 3 * (dy * Q / r + y * (Qp / r - Q / r**2)),
                )

            f, df = zpair(u, v, du, dv)
            F, dF = zpair(U, V, dU, dV)
            grav = (
                rho / 2 * (U * df + u * dF + (6 * V / r - D) * f + (6 * v / r - d) * F)
            )
            load = -J * vol * (shell * (elastic + explicit) + grav)
            np.add.at(forcing, ids[sel].ravel(), load.reshape(-1, 5, 9).sum(1).ravel())

        # Negative control only. Remove the two tangential fluid endpoint
        # contributions at each liquid interface, with fluid outward normal.
        remove = np.zeros(size)
        for sign, node, vnode in ((-1, a, 3 * n), (1, b, 3 * n + 1)):
            r = nodes[node]
            Q = -0.6 * r**2 * integral(MANTLE, A1, A2, -1)
            fac = 1.5 * J * sign * r * poly(LIQUID, r) / UNIT * Q
            remove[vnode] += fac * incident[2 * node]
            remove[2 * node] += fac * incident[vnode]
        # Replacing liquid traces by the solid ones is a separate test.
        solid = forcing + remove
        for sign, node in ((-1, a), (1, b)):
            r = nodes[node]
            Q = -0.6 * r**2 * integral(MANTLE, A1, A2, -1)
            fac = 1.5 * J * sign * r * poly(LIQUID, r) / UNIT * Q
            solid[n + 2 * node] -= fac * incident[2 * node]
            solid[2 * node] -= fac * incident[n + 2 * node]
        return forcing, remove, solid

    forcing, remove, solid = load_for(incident)
    tangent = invert(np.column_stack((forcing, forcing + remove, solid)))
    sq = np.zeros(tangent.shape[1])
    liquid_l2_sq = grad_sq = 0.0
    potential_work = tangent[3 * n - 1, 0] ** 2
    for sel, r, vol, fun, fields in batches():
        coeff = np.repeat(tangent[ids[sel]], 5, axis=0)
        u, v, d = [np.einsum("ij,ijk->ik", fun[k], coeff) for k in (0, 1, 6)]
        # Test the differentiated Poisson equation with the potential
        # itself. The angular coefficient of the shell term is 3*J.
        rho, shell = fields[0][:, 0], fields[-1][:, 0]
        rr = r[:, 0]
        base = np.repeat(incident[ids[sel]], 5, axis=0)
        ui, vi = [(f * base).sum(1) for f in fun[:2]]
        p, dp = [(f * coeff[:, :, 0]).sum(1) for f in (fun[2], fun[5])]
        grad_sq += vol[:, 0] @ ((fields[1][:, 0] == 0) * (dp**2 + 6 * (p / rr) ** 2))
        potential_work += vol[:, 0] @ (
            (dp**2 + 6 * (p / rr) ** 2) / 3
            + rho * (u[:, 0] * dp + 6 * v[:, 0] * p / rr)
            + J * shell * rho * (ui * dp + 3 * vi * p / rr)
        )
        liquid_l2_sq += ((fields[1] == 0) * vol * (u * u + 6 * v * v))[:, 0].sum()
        sq += ((fields[1] == 0) * vol * (u * u + 6 * v * v + d * d)).sum(0)

    check(abs(potential_work) < 5.0e-12, "differentiated Poisson equation")
    # One linear wedge on the last liquid element.
    action = forcing[3 * n + 1] + 0.5 * forcing[iv[b - 1, 1]]
    limit = -remove[3 * n + 1]
    # Two-element, exactly solenoidal P2 test. The printed residual
    # is the maximum absolute divergence at the ten integration points.
    h = (nodes[b] - nodes[b - 2]) / 2
    check(abs(nodes[b - 1] + h - B) < 1.0e-14, "equal adjacent cells")
    t = np.arange(5) / 2
    f = t**2 / 4 - np.maximum(0.0, t - 1) ** 2
    fp = t / 2 - 2 * np.maximum(0.0, t - 1)
    W = -6 * h * f / B
    w = (2 * W - 6 * (nodes[b - 2] + t * h) * fp / B) / 6
    trace_u = np.arange(2 * b - 4, 2 * b + 1)
    trace_v = trace_u + n
    trace_v[-1] = 3 * n + 1
    sol_action = forcing[trace_u] @ W + forcing[trace_v] @ w
    check(abs(w[-1] - 1) < 1.0e-13 and W[-1] == w[0] == W[0] == 0, "endpoint values")
    max_div = sqnorm = lhs = 0.0
    for j in range(2):
        ri = (nodes[b - 2 + j] + nodes[b - 1 + j]) / 2 + q * (
            nodes[b - 1 + j] - nodes[b - 2 + j]
        ) / 2
        N = np.column_stack((q * (q - 1) / 2, 1 - q * q, q * (q + 1) / 2))
        dN = (
            np.column_stack((q - 0.5, -2 * q, q + 0.5))
            * 2
            / (nodes[b - 1 + j] - nodes[b - 2 + j])
        )
        sel = slice(2 * j, 2 * j + 3)
        Rr, St = N @ W[sel], N @ w[sel]
        # Evaluate the reduced zero-divergence left side independently.
        rho_i, _, _, g_i, *_ = radial_fields(ri, np)
        X = tangent[ids[b - 2 + j], 0].reshape(3, 3)
        ru, sv, pp = X @ N.T
        terms = (
            (3 * rho_i - 4 * g_i / ri - OMEGA2) * ru * Rr
            + 6 * g_i / ri * (ru * St + sv * Rr)
            - 6 * OMEGA2 * sv * St
            + (dN @ X[2]) * Rr
            + 6 * pp * St / ri
        )
        lhs += (
            (wt @ (rho_i * ri**2 * terms)) * (nodes[b - 1 + j] - nodes[b - 2 + j]) / 2
        )
        max_div = max(max_div, abs(dN @ W[sel] + (2 * Rr - 6 * St) / ri).max())
        sqnorm += (
            (wt @ (ri**2 * (Rr**2 + 6 * St**2)))
            * (nodes[b - 1 + j] - nodes[b - 2 + j])
            / 2
        )
    check(abs(lhs - sol_action) < 1.0e-10, "solenoidal momentum equation")
    check(max_div < 2.0e-9 and abs(sol_action / limit - 1) < 0.005, "solenoidal test")
    print(
        f"solenoidal max_div {max_div:.3g} load {sol_action:.10g} norm {sqrt(sqnorm):.8g} "
        f"fluid_dU_L2 {sqrt(liquid_l2_sq):.8g} balance_error {abs(lhs - sol_action):.3g} "
        f"potential_error {abs(potential_work):.3g}"
    )
    patch, lower = collar(nodes, b, ids, forcing, tangent)
    # Local lower limit and conditional shape in slip-interface.md. No physical
    # response is inferred from this spurious boundary layer.
    rho_b = poly(LIQUID, B) / UNIT
    eta = 6 * poly(LAYERS[1][2], B) ** 2 * 1000 / (G0 * R * B**2 * OMEGA2)
    tau = 15 / (4 * (eta - 6))
    diag, off = (1 + tau) / 3, 1 / 6 + tau / 3
    root = sqrt(diag**2 - off**2)
    ratio = -off / (diag + root)
    peak = -limit / (6 * rho_b * B**2 * OMEGA2 * root)
    row = tangent[iv[b - 1], 0]
    midpoint = h * (row[1] - (row[0] + row[-1]) / 2)
    print(
        f"scaled Hdiv {sqrt(h * sq[0]):.9g} scaled potential gradient {sqrt(h * grad_sq):.9g}"
    )
    print(
        f"shape h*dV {h * row[-1]:.10g} ratio {row[0] / row[-1]:.9g} midpoint {midpoint:.9g}"
    )
    print(f"conditional limits {peak:.10g} {ratio:.9g} {tau * peak * (1 + ratio):.9g}")
    unit_mass = (1 + ratio + ratio**2) / 3 + (2 * tau / 3 + 8 * tau**2 / 15) * (
        1 + ratio
    ) ** 2
    asym = B * abs(peak) * sqrt(6 * unit_mass / (1 - ratio**2))
    # Take full cells up to a physical thickness of 100 km.
    width = int(100 / (R * h))
    assert width >= 4
    current = ids[b - width : b].reshape(width, 3, 3)
    N = np.array([q * (q - 1) / 2, 1 - q * q, q * (q + 1) / 2]).T
    u, v, _ = (tangent[current, 0] @ N.T).transpose(1, 0, 2)
    r = (nodes[b - width : b, None] + nodes[b - width + 1 : b + 1, None] + q * h) / 2
    scaled = h * sqrt(((u * u + 6 * v * v) * r * r @ wt).sum() / 2)
    j = np.arange(4)[:, None]
    y = (1 - q) / 2
    pred = peak * ratio**j * (1 - y + ratio * y + 4 * tau * (1 + ratio) * y * (1 - y))
    shape_error = abs(h * v[-4:][::-1] - pred).max()
    print(
        f"top km {width * h * R:.7g} scaled L2 {scaled:.11g} "
        f"asymptotic lower constant {asym:.11g} shape4_max_error {shape_error:.6g}"
    )
    check(
        abs(scaled / asym - 1) < 0.01 and shape_error < 4e-5,
        "scaled local L2 and shape",
    )
    check(
        abs(h * row[-1] / peak - 1) < 0.004 and abs(row[0] / row[-1] - ratio) < 0.005,
        "liquid shape",
    )
    if step <= 0.625:
        check(abs(midpoint / (tau * peak * (1 + ratio)) - 1) < 0.08, "midpoint defect")
    surf = tangent[n - 1, 0]
    check(abs(surf - adj @ forcing) < 2e-9, "surface reciprocity")
    check(abs(incident[2 * b] - 0.626689255) < 3e-7, "CMB reference tide")
    check(abs(surf + 0.0004464955) < 5e-9, "surface variation")
    if reference is not None:
        e = reference.Earth(step)
        shell = (e.H > 191) & (e.H < 200)
        predicted = J * (
            e.kernels(2, 2)[:, shell].sum()
            + reference.gravity_term(e, 2, 2, shell).sum()
        )
        check(abs(surf - predicted) < 2e-9, "earth.py comparison")
        print(f"earth.py |direct - adjoint| {abs(surf - predicted):.3g}")
    print(
        f"{(nodes[b] - nodes[b - 1]) * R:.6g} {incident[2 * b]:.9g} {action:.10g} {limit:.10g} "
        f"{surf:.11g} {tangent[3 * n + 1, 0]:.8g} {sqrt(sq[0]):.8g} "
        f"{tangent[3 * n + 1, 1]:.8g} {sqrt(sq[1]):.8g}"
    )
    print(
        f"solid trace: surface {tangent[n - 1, 2]:.11g} fluid edge {tangent[-1, 2]:.9g} "
        f"Hdiv {sqrt(sq[2]):.10g} adjoint error {abs(tangent[n - 1, 2] - adj @ solid):.3g}"
    )
    check(
        abs(sqrt(sq[2]) - 0.000574562) < 2e-8
        and abs(tangent[n - 1, 2] + 0.000436039065) < 1e-9,
        "solid trace",
    )
    if end_tests:
        # Same forms restricted to two dense families of P2 test spaces.
        # C forces V_liquid = factor * V_solid at both liquid faces.
        # The correction only costs a 2-by-2 Schur complement per case.
        pairs = []
        factors = (0.0, 1.0) if match is None else (0.0, 1.0, match[0])
        for factor in factors:
            constraint = np.zeros((2, size))
            constraint[0, 3 * n] = constraint[1, 3 * n + 1] = 1.0
            constraint[0, n + 2 * a] = constraint[1, n + 2 * b] = -factor
            lift = invert(constraint.T)
            H = constraint @ lift
            check(np.linalg.cond(H) < 1e6, "restricted space")
            base = np.column_stack([incident, adj])
            reaction = np.linalg.solve(H, constraint @ base)
            restricted = base - lift @ reaction
            check(np.max(abs(constraint @ restricted)) < 5e-12, "endpoint tie")
            eq = A @ restricted - rhs + constraint.T @ reaction
            check(np.max(abs(eq[free])) < 1e-8, "restricted equilibrium")
            load, _, replaced = load_for(restricted[:, 0])
            loads = np.column_stack((load, replaced))
            layer = invert(loads)
            multiplier = np.linalg.solve(H, constraint @ layer)
            layer -= lift @ multiplier
            eq = A @ layer - loads + constraint.T @ multiplier
            check(
                np.max(abs(eq[free])) < 1e-8
                and np.max(abs(constraint @ layer)) < 1e-11,
                "restricted variation",
            )
            pair = restricted[:, 1] @ loads
            response, regular = pair
            pairs.append(pair)
            check(np.max(abs(layer[n - 1] - pair)) < 1e-9, "restricted surface")
            # U, V, div contributions to liquid H(div) for both background fields.
            distance = np.zeros(2)
            for span, r, vol, fun, fields in batches():
                vec = np.repeat((restricted - base)[ids[span]], 5, axis=0)
                u, v, d = [np.einsum("ij,ijk->ik", fun[i], vec) for i in (0, 1, 6)]
                distance += ((fields[1] == 0) * vol * (u * u + 6 * v * v + d * d)).sum(
                    0
                )
            print(
                f"tie {factor:g} h_km {h * R:.7g} U(b) {restricted[2 * b, 0]:.11g} "
                f"volume {response:.12g} trace {regular:.12g} "
                f"Hdiv_differences {sqrt(distance[0]):.8g} {sqrt(distance[1]):.8g}"
            )
            if match is not None and factor == match[0]:
                match[1](nodes, ids, a, b, n, tangent[:, 0], layer[:, 0])
            if factor == 1.0:
                check(abs(response - regular) < 2e-13, "tied traces")
        change = pairs[0] - pairs[1]
        print(f"tie 0 minus tie 1: volume {change[0]:.12g} trace {change[1]:.12g}")
        check(
            4.6e-5 < change[0] < 4.7e-5 and abs(change[1]) < 2e-5 * h,
            "endpoint counterexample",
        )
    if profile is not None:
        profile(
            (B - nodes[a : b + 1]) * R,
            tangent[iv[a:b], 0],
            surf,
            sqrt(liquid_l2_sq),
            sqrt(sq[2]),
        )
    if additional is not None:
        additional(
            step,
            nodes,
            ids,
            a,
            b,
            n,
            A,
            free,
            rhs[:, 0],
            invert,
            incident,
            adj,
            batches,
        )
    return (
        tangent[3 * n + 1, 0],
        sqrt(sq[0]),
        sqrt(sq[1]),
        abs(action / limit - 1),
        patch,
        lower,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fem", action="store_true", help="run the standalone P2 diagnostic"
    )
    parser.add_argument(
        "--earth",
        action="store_true",
        help="also run earth.py supplied with this record",
    )
    args = parser.parse_args()
    wedge()
    reference = None
    if args.earth:
        import earth as reference
    if args.fem or reference is not None:
        print("h_km U(b) wedge_load limit dU(1) dV(b-) Hdiv dV_control Hdiv_control")
        prev = None
        for step in (10.0, 2.5, 0.625):
            v, n, c, err, patch, lower = solve(step, reference, end_tests=True)
            if prev:
                check(
                    3.8 < v / prev[0] < 4.2 and 1.95 < n / prev[1] < 2.05,
                    "mesh scaling",
                )
                check(
                    abs(c / prev[2] - 1) < 1e-4 and err < prev[3] / 3, "trace control"
                )
                check(
                    1.95 < patch / prev[4] < 2.05 and 1.9 < lower / prev[5] < 2.1,
                    "local growth",
                )
            prev = v, n, c, err, patch, lower
    print("PASS")


if __name__ == "__main__":
    main()
