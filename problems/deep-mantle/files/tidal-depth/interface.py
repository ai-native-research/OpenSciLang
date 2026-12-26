"""Fixed-interface alternatives to the volume-only derivative in earth.py.

dainuofei with OpenAI Codex (GPT-6). CC BY 4.0.
See balance.md. The equilibrium and constitutive choices here are examples.
The old CSV and the velocity witnesses are never used as corrected kernels.
"""

import argparse
from functools import lru_cache
from itertools import pairwise

import earth
import numpy as np
from bounds import DEGREES, HEIGHTS
from harmonics import footprints, gaunt, global_rms, project, templates
from inputs import check_inputs
from numpy.polynomial.polynomial import polyder, polyval
from scipy.integrate import solve_ivp

A, B = 1221.5 / earth.R, earth.C / earth.R
LIQ = np.array(earth.PREM[1][1]) * 1000 / earth.D0
DLIQ = polyder(LIQ)
RHO_A, RHO_B = polyval(np.array([A, B]), LIQ)
NAMES = ("volume", "trace", "fluid-K", "fluid-Vb", "stress-1", "stress-2")


def g_fluid(r):
    def primitive(x, coeff):
        return sum(3 * a * x ** (j + 3) / (j + 3) for j, a in enumerate(coeff))

    inner = primitive(A, earth.PREM[0][1]) * 1000 / earth.D0
    return (inner + primitive(r, LIQ) - primitive(A, LIQ)) / r**2


@lru_cache(None)
def response(s):
    """Fluid equilibrium for a unit potential imposed at B by external sources."""

    def ode(r, y):
        k = s * (s + 1) / r**2 + 3 * polyval(r, DLIQ) / g_fluid(r)
        return [y[1], k * y[0] - 2 * y[1] / r]

    result = solve_ivp(
        ode,
        (A, B),
        (1, s / A),
        method="DOP853",
        rtol=3e-13,
        atol=1e-15,
        dense_output=True,
    )
    if not result.success:
        raise ArithmeticError(result.message)
    c = (2 * s + 1) / (B * result.y[1, -1] + (s + 1) * result.y[0, -1])

    def sample(r):
        return c * result.sol(r)

    return sample


def static(e, s, source, hydro):
    """Potential at quadrature nodes and ICB/CMB, fractional density in fluid."""
    q_b = -3 * B**s / (2 * s + 1) * (e.w @ (e.rho * source * e.r ** (1 - s)))
    f = e.fluid
    r = e.r[f]
    frac = np.zeros_like(e.r)
    endpoints = np.array([A, B])
    if hydro:
        solved = response(s)
        q, qp = q_b * solved(r)
        frac[f] = polyval(r, DLIQ) * q / (e.g[f] * e.rho[f])
        qb, dqb = q_b * solved(endpoints)
    else:
        qb = q_b * (endpoints / B) ** s
        dqb = s * qb / endpoints
        q = q_b * (r / B) ** s
        qp = s * q / r
    potential = earth.potential(e, s, source + frac)
    error = max(abs(potential[0][f] - q).max(), abs(potential[1][f] - qp).max())
    if error > 1e-10:
        raise ArithmeticError(("Green vs ODE", s, error))
    return potential, qb, dqb, frac, error


def edge(e, f, i, fluid=False):
    """Evaluate P2 displacements from within one element. i=0 at ICB, 1 at CMB."""
    x = (A, B)[i]
    j = np.argmin(abs(e.X - x))
    assert abs(e.X[j] - x) < 1e-13
    j -= (i == 0) != fluid
    t = slice(5 * j, 5 * j + 5)
    shift = (e.r[t] - x) / (e.X[j + 1] - e.X[j])
    return np.linalg.lstsq(
        np.vander(shift, 3, increasing=True),
        np.column_stack([v[t] for v in f[:2]]),
        rcond=None,
    )[0][0]


def coefficients(s, l):
    a, j, c = 6, l * (l + 1), s * (s + 1)
    return a, j, c, (a + j - c) / 2, (a + c - j) / 2, (j + c - a) / 2


def volume(r, s, l, q, dq, ddq, forward, test):
    """G_Q / (rho J), for smooth fields in one region."""
    a, j, _, _, alpha, beta = coefficients(s, l)

    def half(u1, u2, k, z):
        u, v, _, du, dv, *_ = u1
        U, V, _, _, _, _, E, _ = u2
        value = u * dq + k * v * q / r
        slope = du * dq + u * ddq + k * (dv * q + v * (dq - q / r)) / r
        return U * slope + (z * V / r - E) * value

    return (half(forward, test, alpha, j) + half(test, forward, beta, a)) / 2


def interior(r, rho, s, l, q, dq, forward, test):
    """Integrated fluid G_Q / J. No tangential derivatives or traces."""
    _, _, _, _, alpha, beta = coefficients(s, l)
    u, v, _, _, _, _, d, _ = forward
    U, V, _, _, _, _, D, _ = test
    dr = polyval(r, DLIQ)
    return -0.5 * (
        (2 * rho * D + dr * U) * (u * dq + alpha * v * q / r)
        + (2 * rho * d + dr * u) * (U * dq + beta * V * q / r)
    )


def bounded(e, s, l, state):
    """Negative G_Q with solid traces. Separately check the signed jump identity."""
    (q, dq, ddq), qb, dqb, *_ = state
    f = e.fluid
    v = e.w * e.r**2
    adj = e.adj[l]
    _, _, _, _, alpha, beta = coefficients(s, l)
    val = 0.0
    for is_fluid in (True, False):
        sel = f if is_fluid else ~f
        ff, tt = (tuple(z[sel] for z in y) for y in (e.fw, adj))
        r, rho = e.r[sel], e.rho[sel]
        if is_fluid:
            term = interior(r, rho, s, l, q[sel], dq[sel], ff, tt)
        else:
            term = rho * volume(r, s, l, q[sel], dq[sel], ddq[sel], ff, tt)
        val -= v[sel] @ term

    smooth = -v @ (e.rho * volume(e.r, s, l, q, dq, ddq, e.fw, adj))
    jump = 0.0
    for i, (x, sign, rho) in enumerate([(A, -1, RHO_A), (B, 1, RHO_B)]):
        u, vs = edge(e, e.fw, i)
        U, Vs = edge(e, adj, i)
        fac = sign * x * rho / 2
        val -= fac * (2 * x * dqb[i] * U * u + qb[i] * (alpha * U * vs + beta * u * Vs))
        # Only this cross-check uses the tangential fluid traces.
        _, vf = edge(e, e.fw, i, True)
        _, Vf = edge(e, adj, i, True)
        jump += fac * qb[i] * (alpha * U * (vf - vs) + beta * u * (Vf - Vs))
    return val, smooth, abs(val - (smooth + jump))


def prestress(r, rho, g, source, q, dq, qb, s, variant):
    """Solid radial stress R, R', A_r, A_t. See balance.md for the choice of R."""
    inner = r < A
    n = variant  # linear/quadratic continuation of radial traction in mantle
    R = np.where(
        inner, RHO_A * qb[0] * (r / A) ** s, RHO_B * qb[1] * ((1 - r) / (1 - B)) ** n
    )
    # Evaluate the derivative at r=1 as well (endpoint collocation).
    Rp = np.where(
        inner, s * R / r, -n * RHO_B * qb[1] * ((1 - r) / (1 - B)) ** (n - 1) / (1 - B)
    )
    return R, Rp, rho * (g * source + dq) - Rp, rho * q - R


def stress_work(r, ar, at, s, l, forward, test):
    """Extra solid term / J in positive delta A, for the declared stored energy."""
    a, j, c, h, alpha, beta = coefficients(s, l)
    u, v, _, du, dv, _, d, _ = forward
    U, V, _, dU, dV, _, D, _ = test
    # div(tau) = ar * Y * n + (at/r) * grad_S Y.
    mean = -r * ar / 2
    shear = (mean - at) / (c / 2 - 1)
    b1 = (a * beta + j * alpha) / 2
    b2 = beta * (beta - 1) - c * j / 2
    b3 = alpha * (alpha - 1) - c * a / 2
    b4 = -(a * b2 + j * b3) / 2
    isotropic = (
        h * (u - v) * (U - V) + 2 * u * U - j * u * V - a * v * U + h * (h - 1) * v * V
    )
    anisotropic = b1 * (u - v) * (U - V) + b2 * u * V + b3 * v * U + b4 * v * V
    cr = ((du - d) * U + (dU - D) * u + h * ((u - v) * V + (U - V) * v) / r) / 2
    ct = (
        alpha * (dv * U - v * D)
        + beta * (dV * u - V * d)
        + (beta * u * V + alpha * U * v + c * h * v * V) / r
    ) / 2
    return (mean * isotropic + shear * anisotropic) / r**2 - ar * cr - at * ct / r


def comparison(e, tops, smax):
    """Alternative definitions for density at fixed mantle speeds. No file writes."""
    variants = {tag: {} for tag in NAMES}
    green = jump = original = 0.0
    for s in range(2, smax + 1):
        kernels = {l: e.kernels(l, s) for l in earth.outputs(s)}
        for top in tops:
            source = (e.H > 0) & (e.H < top)
            plain = static(e, s, source, False)
            flow = static(e, s, source, True)
            (q, dq, _), qb, _, frac, err = flow
            green = max(green, err, plain[-1])
            S = ~e.fluid
            r = e.r[S]
            weight = e.w[S] * r**2
            fw = [v[S] for v in e.fw]
            traces = [
                prestress(r, e.rho[S], e.g[S], source[S], q[S], dq[S], qb, s, n)[2:]
                for n in (1, 2)
            ]
            for l, k in kernels.items():
                regular, raw, err0 = bounded(e, s, l, plain)
                regular_f, _, err1 = bounded(e, s, l, flow)
                jump = max(jump, err0, err1)
                old = earth.gravity_term(e, l, s, source).sum()
                original = max(original, abs(old - raw))
                adj = [v[S] for v in e.adj[l]]
                df, _, dk = k @ frac
                hydro = regular_f + df
                stress = [
                    weight @ stress_work(r, ar, at, s, l, fw, adj) for ar, at in traces
                ]
                extra = [
                    old,
                    regular,
                    hydro,
                    hydro + dk,
                    hydro - stress[0],
                    hydro - stress[1],
                ]
                primary = k[:, source].sum(axis=1)
                for key, term in zip(NAMES, extra, strict=True):
                    # In these temporary arrays the last slot contains ALL additions.
                    variants[key][s, l, top] = np.r_[primary, term]
    print(
        f"{len(variants['volume'])} rows; maxima Green {green:.6g} jump {jump:.6g} original {original:.6g}"
    )
    for name, rows in variants.items():
        if not np.isfinite(list(rows.values())).all():
            raise ArithmeticError(("nonfinite coefficient", name))
    if max(green, jump, original) > 2e-10:
        raise ArithmeticError("radial consistency")
    return variants


def movement(k):
    return gaunt(2, 0, 2) * (k[2, 2, 200] - k[2, 2, 191]).sum()


def local_tests():
    """Test both signs of the normal, with vanishing solid traces."""
    widths = tuple(10.0 / 4**i for i in range(8))
    extra = tuple(x for h in widths for x in (1221.5 + h, 3480 - h))
    e = earth.Earth(10, extra=extra)
    for s, l in ((2, 2), (6, 8)):
        src = (e.H > 191) & (e.H < 200)
        state = static(e, s, src, False)
        for x, sign in ((A, -1), (B, 1)):
            i = int(sign > 0)
            beta = coefficients(s, l)[-1]
            target = (
                -0.5
                * sign
                * x
                * (RHO_A, RHO_B)[i]
                * state[1][i]
                * beta
                * edge(e, e.fw, i)[0]
            )
            ratios = []
            for km in widths:
                h = km / earth.R
                dist = sign * (x - e.r)
                z = (dist > 0) & (dist < h)
                v, dv = np.where(z, 1 - dist / h, 0.0), sign * z / h
                zero = v * 0
                j = l * (l + 1)
                e.adj[l] = (zero, v, zero, zero, dv, zero, -j * v / e.r, dv - v / e.r)
                val, old, err = bounded(e, s, l, state)
                np.testing.assert_allclose(
                    old, earth.gravity_term(e, l, s, src).sum(), atol=1e-13, rtol=0
                )
                norm = np.sqrt(e.w @ ((j * e.r**2 + j**2) * v**2))
                assert err < 2e-12
                ratios.append((abs(old) / norm, abs(val) / norm))
            change = np.array(ratios[-1]) / ratios[0]
            print(f"wedge s={s} l={l} r={x * earth.R:g} km; growth old, trace {change}")
            print(
                "  endpoint (no J), last relative error, last step factors",
                target,
                abs(old / target - 1),
                np.array(ratios[-1]) / ratios[-2],
            )
            assert abs(old / target - 1) < 0.02
            assert 1.8 < ratios[-1][0] / ratios[-2][0] < 2.2
            assert all(nxt[1] < 0.53 * cur[1] for cur, nxt in pairwise(ratios))


def template_test(folder, models):
    check_inputs(folder)
    bs = templates(footprints(folder / "S40RTS.dat")[0], DEGREES)[1]
    e = earth.Earth(10, extra=(3480 - 0.0390625,))
    sel = (e.H > 191) & (e.H < 200)
    h = 0.0390625 / earth.R
    z = (B - h < e.r) & (e.r < B)
    v, dv = np.where(z, 1 + (e.r - B) / h, 0.0), z / h
    zero = v * 0
    e.adj[8] = (zero, v, zero, zero, dv, zero, -72 * v / e.r, dv - v / e.r)
    q = static(e, 6, sel, False)[1][1]
    scale = 0.008 * gaunt(6, 6, 8) * np.array([b[6, 6] for b in bs])
    limit = -0.5 * B * RHO_B * edge(e, e.fw, 1)[0] * 54 * q * scale
    actual = earth.gravity_term(e, 8, 6, sel).sum() * scale
    print("B66, endpoint, relative difference (Africa, Pacific, joint)")
    print(np.array([b[6, 6] for b in bs]), limit, max(abs(actual / limit - 1)))
    assert min(abs(limit)) > 1e-9 and max(abs(actual / limit - 1)) < 2e-5
    print("Move rms (mm) and relative field change, Africa / Pacific / joint")
    for key, k in models.items():
        v = [
            0.8 * (project(k, b, 200, DEGREES) - project(k, b, 191, DEGREES))
            for b in bs
        ]
        if key == "volume":
            base = v
        print(
            key,
            *[
                f"{global_rms(x):.9g} {global_rms(x - y) / global_rms(y):.6g}"
                for x, y in zip(v, base, strict=True)
            ],
        )


def main():
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder",
        nargs="?",
        type=Path,
        help="optional directory of the nine model files",
    )
    args = parser.parse_args()
    local_tests()
    for step in (10.0, 2.5):
        print("step km", step)
        k = comparison(earth.Earth(step), HEIGHTS, 8)
        print("Y20, U22 per unit mantle fraction")
        for name, model in k.items():
            print(name, f"{movement(model):.12g}")
        if step == 10 and args.folder:
            template_test(args.folder, k)
    print("PASS")


if __name__ == "__main__":
    main()
