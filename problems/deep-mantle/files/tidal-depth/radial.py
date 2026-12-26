"""Log-radius collocation check of the surface pairings. No file or network I/O.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See balance.md.
Solve the spherical radial system again, eliminating liquid V algebraically.
Use analytic polynomial shell potentials and integrate gravity by parts
in ALL layers. Compare smooth-field pairings, not internal derivatives.
Shared inputs and contractions: earth.prem, Earth.kernels, interface.response
and interface.stress_work. No reuse of the P2 forward or adjoint fields.
"""

from itertools import pairwise
from types import SimpleNamespace

import earth
import interface as it
import numpy as np
from bounds import HEIGHTS
from numpy.polynomial import legendre as leg
from numpy.polynomial.polynomial import polyder, polyval
from scipy.special import roots_legendre


def grid(inner, order, step):
    """Common grid in log r. Both endpoints have zero quadrature weight."""
    x, w = roots_legendre(order)
    p = leg.legvander(x, order - 1)
    ant = leg.legint(np.eye(order), lbnd=-1)
    integrate = leg.legvander(x, order) @ ant @ np.linalg.inv(p)
    cuts = sorted({t[0] for t in earth.PREM} | {earth.C + h for h in HEIGHTS})
    out = []
    low = inner
    for high in cuts:
        size = int(np.ceil(max((high - low) / step, np.log(high / low) / 0.32)))
        edges = np.geomspace(low, high, size + 1) / earth.R
        coeff = next(row[1] for row in earth.PREM if row[0] >= high)
        for left, right in pairwise(edges):
            delta = np.log(right / left) / 2
            r = np.r_[left, left * np.exp(delta * (1 + x)), right]
            # Sample material parameters on the inside at duplicated endpoints.
            loc = r.copy()
            loc[[0, -1]] = np.nextafter(loc[[0, -1]], loc[1])
            rho, mu, k, g, _ = earth.prem(loc)
            assert np.all((mu == 0) == (mu[1] == 0))
            drho = polyval(r, polyder(np.asarray(coeff) * 1000 / earth.D0))
            out.append(
                SimpleNamespace(
                    r=r,
                    rho=rho,
                    mu=mu,
                    k=k,
                    g=g,
                    drho=drho,
                    fluid=mu[1] == 0,
                    w=np.r_[0, w, 0] * r * delta,
                    integ=integrate * delta,
                )
            )
        low = high
    return out


def state(p, l, y, values=False):
    """y has axes: node, state, solution. Derivatives are w.r.t. log r."""
    j = l * (l + 1)
    r, g, rho, mu, k = [v[:, None] for v in (p.r, p.g, p.rho, p.mu, p.k)]
    lam = k - 2 * mu / 3
    u, P, t, f = y.transpose(1, 0, 2)[:4]  # t=r*Trr, f=r*(P'+3*rho*u)
    if l and not p.fluid:
        v, s = y.transpose(1, 0, 2)[4:]  # s=r*Trt
    else:
        v = (rho * r * (g * u + P) - t) / (rho * earth.O2 * r * r) if l else 0 * u
        s = 0 * u
    du = (t - lam * (2 * u - j * v)) / (lam + 2 * mu)
    dp = f - 3 * rho * r * u
    div = du + 2 * u - j * v
    if values:
        shear = 0 * u if p.fluid else s / (r * mu)
        # Placeholder only for the unused liquid derivative; it is never
        # included in a contraction or flux.
        dv = np.full_like(v, np.nan) if p.fluid else shear + (v - u) / r
        # Never differentiate V in the liquid in this check.
        return np.array([u, v, P, du / r, dv, dp / r, div / r, shear])
    dt = (
        2 * lam * div
        - t
        + j * s
        + 2 * mu * (2 * u - j * v)
        + rho * r * ((-4 * g - r * earth.O2) * u + j * g * v + f)
    )
    df = -f + j * (P + 3 * r * rho * v)
    result = [du, dp, dt, df]
    if l and not p.fluid:
        ds = (
            -2 * s
            - lam * div
            + 2 * mu * ((j - 1) * v - u)
            + rho * r * (g * u + P - r * earth.O2 * v)
        )
        result.extend((s / mu + v - u, ds))
    return np.stack(result, axis=1)


def panel(p, l):
    """Map the left state to all nodes of one interval by Gauss collocation."""
    n = len(p.r) - 2
    d = 6 if l and not p.fluid else 4
    unit = np.eye(d)
    mat = state(p, l, np.broadcast_to(unit, (n + 2, d, d)))[1:-1]
    op = np.einsum("ij,jab->iajb", p.integ, mat).reshape(n * d, n * d)
    stages = np.linalg.solve(np.eye(n * d) - op, np.tile(unit, (n, 1))).reshape(n, d, d)
    end = unit + np.einsum("j,jab->ab", p.w[1:-1] / p.r[1:-1], mat @ stages)
    return np.concatenate((unit[None], stages, end[None]))


def profiles(parts, l):
    mats = [panel(p, l) for p in parts]
    offsets = np.cumsum([0] + [a.shape[-1] for a in mats])
    dim = offsets[-1]
    system = np.zeros((dim, dim))
    rhs = np.zeros((dim, 2))
    # Inner cutoff: U=P=V=0 for l>0; U=f=0 for l=0.
    start = [0, 1, 4] if l else [0, 3]
    i = len(start)
    system[np.arange(i), start] = 1
    for j, (left, right) in enumerate(pairwise(mats)):
        a, b, c = offsets[j : j + 3]
        m = min(b - a, c - b)
        system[i : i + m, a:b] = left[-1, :m]
        system[i : i + m, b : b + m] = -np.eye(m)
        i += m
        if b - a != c - b:
            if b - a == 6:
                system[i, a:b] = left[-1, 5]
            else:
                system[i, b + 5] = 1
            i += 1
    top = mats[-1][-1]
    system[i:, offsets[-2] :] = np.stack(
        [top[2], top[3] + (l + 1) * top[1]] + ([top[5]] if l else [])
    )
    # First column: radial adjoint. Second: tide only for l=2.
    rhs[i, 0] = 1
    if l == 2:
        rhs[i + 1, 1] = -5
    sol = np.linalg.solve(system, rhs)
    assert np.max(np.abs(system @ sol - rhs)) < 5e-10
    vals = [
        state(p, l, a @ sol[offsets[j] : offsets[j + 1]], True)
        for j, (p, a) in enumerate(zip(parts, mats, strict=True))
    ]
    return np.concatenate(vals, axis=1).transpose(2, 0, 1)


def potentials(e, s, top, feedback):
    """Polynomial shell. Optionally use the liquid ODE of interface.py."""
    r = e.r
    b = it.B
    hi = (earth.C + top) / earth.R
    z = np.clip(r, b, hi)

    def integ(x, y, power):
        out = 0.0
        for j, coef in enumerate(earth.LM):
            n = power + j + 1
            out = out + coef * ((y**n - x**n) / n if n else np.log(y / x))
        return out * (-3 / (2 * s + 1) * 1000 / earth.D0)

    inner = integ(b, z, s + 2) / r ** (s + 1)
    outer = integ(z, hi, 1 - s) * r**s
    q = inner + outer
    qp = (-(s + 1) * inner + s * outer) / r
    frac = np.zeros_like(r)
    if feedback:
        m0 = b**s * integ(b, hi, 1 - s)
        f = e.fluid
        q[f], qp[f] = m0 * it.response(s)(r[f])
        frac[f] = e.drho[f] * q[f] / (e.g[f] * e.rho[f])
        left, right = e.faces
        for sel, idx, power in [(r < it.A, left, s), (r > b, right, -s - 1)]:
            # Also change the corresponding solid endpoint.
            sel[idx - 1 if power > 0 else idx + 1] = True
            ref = it.A if power > 0 else b
            step = q[idx] - ref**s * integ(b, hi, 1 - s)
            correction = step * (r[sel] / ref) ** power
            q[sel] += correction
            qp[sel] += power * correction / r[sel]
    return q, qp, frac


def gravity(e, s, l, q, dq):
    """Integrate by parts separately in each panel, retaining both sides."""
    u, v, _, _, _, _, d, _ = e.fw
    U, V, _, _, _, _, D, _ = e.adj[l]
    r = e.r
    a = (6 + s * (s + 1) - l * (l + 1)) / 2
    b = s * (s + 1) - a
    z = u * dq + a * v * q / r
    Z = U * dq + b * V * q / r
    inside = 0.5 * ((2 * e.rho * D + e.drho * U) * z + (2 * e.rho * d + e.drho * u) * Z)

    def flux(x, y):
        return -0.5 * e.sign @ (e.rho * r * r * (U * x + u * y))

    raw = flux(z, Z)
    i, j = e.faces
    for liquid, solid in [(i, i - 1), (j, j + 1)]:
        z[liquid] = u[liquid] * dq[liquid] + a * v[solid] * q[liquid] / r[liquid]
        Z[liquid] = U[liquid] * dq[liquid] + b * V[solid] * q[liquid] / r[liquid]
    total = (e.w * r * r) @ inside
    return total + raw, total + flux(z, Z)


def dataset(inner, order, step):
    parts = grid(inner, order, step)

    def stack(name):
        return np.concatenate([getattr(p, name) for p in parts])

    e = SimpleNamespace(
        **{name: stack(name) for name in ("r", "w", "g", "k", "mu", "rho", "drho")}
    )
    e.fluid = e.mu == 0
    e.faces = np.flatnonzero(e.fluid)[[0, -1]]
    e.omega2 = earth.O2
    e.sign = np.tile(np.r_[-1, np.zeros(order), 1], len(parts))
    e.adj = {}
    for l in (0, *range(2, 11)):
        e.adj[l], f = profiles(parts, l)
        if l == 2:
            e.fw = f
            print(
                "collocation segments, inner km, order, U(1), U(b)",
                len(parts),
                inner,
                order,
                f[0, -1],
                f[0, e.faces[1]],
            )
            assert (
                abs(f[0, -1] - 0.6066467164) < 2e-8
                and abs(f[0, e.faces[1]] - 0.626689255) < 2e-8
            )
    S = ~e.fluid
    r = e.r[S]
    fw = e.fw[:, S]
    table = {name: {} for name in it.NAMES}
    for s in range(2, 9):
        kernels = {l: earth.Earth.kernels(e, l, s) for l in earth.outputs(s)}
        for h in HEIGHTS:
            mask = (e.r > it.B) & (e.r < (earth.C + h) / earth.R)
            q, dq, _ = potentials(e, s, h, False)
            z, dz, frac = potentials(e, s, h, True)
            residual = [
                it.prestress(
                    r, e.rho[S], e.g[S], mask[S], z[S], dz[S], z[e.faces], s, n
                )[2:]
                for n in (1, 2)
            ]
            for l, K in kernels.items():
                raw, tr = gravity(e, s, l, q, dq)
                df, _, dk = K @ frac
                hydro = gravity(e, s, l, z, dz)[1] + df
                stress = [
                    (e.w[S] * r * r)
                    @ it.stress_work(r, ar, at, s, l, fw, e.adj[l][:, S])
                    for ar, at in residual
                ]
                core = K[:, mask].sum(axis=1)
                vals = [
                    raw,
                    tr,
                    hydro,
                    hydro + dk,
                    hydro - stress[0],
                    hydro - stress[1],
                ]
                for tag, value in zip(it.NAMES, vals, strict=True):
                    table[tag][s, l, h] = np.r_[core, value]
    # Predict the gap between two endpoint rules from the solid traces.
    i = e.faces
    j = i + np.array([-1, 1])
    assert np.all(e.r[i] == e.r[j]) and not np.any(e.fluid[j])
    q = potentials(e, 2, 200, False)[0] - potentials(e, 2, 191, False)[0]
    uv = e.fw[0, i] * e.adj[2][1, j] + e.fw[1, j] * e.adj[2][0, i]
    parts = 1.5 * it.gaunt(2, 0, 2) * e.sign[i] * e.r[i] * e.rho[i] * q[i] * uv
    print("tie gap inner and outer, sum", parts, parts.sum())
    assert 4.6e-5 < parts.sum() < 4.7e-5
    print(
        "Y20 surface: volume smooth, tie 0 prediction, tie 1 prediction",
        it.movement(table["volume"]),
        it.movement(table["trace"]) + parts.sum(),
        it.movement(table["trace"]),
    )
    return table


def compare(first, second):
    ans = []
    for name in it.NAMES:
        a, b = first[name], second[name]
        assert a.keys() == b.keys() and len(a) == 200
        delta = np.stack([a[key] - b[key] for key in a])
        if not np.isfinite(delta).all() or abs(delta.sum(1)).max() >= 2e-6:
            raise ArithmeticError(("bad coefficient difference", name))
        ans.append(abs(delta[:, 3]).max())
        print(
            f"{name:10s} last column {ans[-1]:.7g}, total {abs(delta.sum(1)).max():.7g}, "
            f"Y20 shell {abs(it.movement(a) - it.movement(b)):.5g}"
        )
    return np.asarray(ans)


def main():
    coarse = dataset(2.0, 8, 350)
    fine = dataset(0.5, 12, 250)
    print("200 rows, two collocation grids")
    err = compare(coarse, fine)
    assert np.max(err) < 1e-9
    old = np.inf
    for step in (10.0, 2.5):
        print("200 rows, P2 step and fine collocation", step)
        diff = compare(it.comparison(earth.Earth(step), HEIGHTS, 8), fine)
        assert diff[0] < old and diff[0] > 1e-9
        assert np.max(diff[1:]) < 1e-9 and np.max(diff[1:]) < diff[0] / 100
        old = diff[0]
    print("PASS")


if __name__ == "__main__":
    main()
