"""Post-seal pressure and angular checks. All slips use the outward normal.

Test a fixed-interface pressure work term independently of unknown solid
stress terms. This does not claim a full equilibrium model of solid prestress.
CC BY 4.0, dainuofei.
"""

import argparse
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from diagnose import jumps, solve
from experiment import CENTRES, DEPTHS, MAIN, write
from fluid import Closure
from numpy.polynomial.legendre import Legendre, leggauss
from waves import P4, RADIUS, Grid, card
from woodhouse import balanced, equilibrium, factors, kernels


def harmonic(degree, m, t):
    """At phi=0 return Y, physical components of grad and Hessian on the unit sphere."""
    sn = np.sqrt(1 - t * t)
    k = abs(m)
    norm = (-1) ** (k if m >= 0 else 0) * math.sqrt(
        (2 * degree + 1) * math.factorial(degree - k) / (4 * math.pi * math.factorial(degree + k))
    )
    f = Legendre.basis(degree).deriv(k)
    y = norm * sn**k * f(t)
    yt = k * t / sn * y - norm * sn ** (k + 1) * f.deriv()(t)
    yp = 1j * m * y / sn
    pp = (t / sn) * yt - m * m * y / sn**2
    tp = 1j * m * (yt - t / sn * y) / sn
    tt = -degree * (degree + 1) * y - pp
    return y, np.array([yt, yp]), np.array([[tt, tp], [tp, pp]])


def dot(a, b):
    return np.einsum("i...,i...->...", a, b)


def surface_grad(h, g):
    return np.einsum("ij...,j...->i...", h, g)


def sphere(ell, m, order, n=64):
    """Direct polar quadrature including the azimuthal and mixed derivatives."""
    s = 2
    t, w = leggauss(n)
    out = m + order
    y, u, h = harmonic(ell, m, t)
    a, v, b = (z.conj() for z in harmonic(ell, out, t))
    z, d, e = harmonic(s, order, t)
    # phi integral is exactly 2 pi by the selection m'=m+order.
    norm = (2 * np.pi * w) @ (a * y * z)
    assert abs(norm) > 1e-5

    def avg(f):
        y = (2 * np.pi * w) @ f / norm
        assert abs(y.imag) < 1e-11
        return y.real

    J = ell * (ell + 1)
    uv = dot(u, v)
    ud = dot(u, d)
    vd = dot(v, d)
    # All angular contractions for A1, A2 (trace part of Hessian is -J*Y).
    b1 = avg(uv * z)
    b2 = 2 * avg(z * np.einsum("ij...,ij...->...", h, b)) - J * J
    c = avg(a * ud)
    cp = avg(y * vd)
    q = avg(dot(v, surface_grad(h, d) + surface_grad(e, u)))
    qp = avg(dot(u, surface_grad(b, d) + surface_grad(e, v)))
    tab = {
        "m": m,
        "t": order,
        "mp": out,
        "gaunt": norm,
        "b": b1,
        "d2": b2,
        "c": c,
        "cp": cp,
        "q": q,
        "qp": qp,
    }
    expected = J - 3
    np.testing.assert_allclose(
        [b1, b2, c, cp, q, qp],
        [expected, 2 * expected * (expected - 1) - J**2, 3, 3, 3 * J, 3 * J],
        rtol=2e-10,
        atol=1e-9,
    )

    def pressure(x, U, vm, vp, pi):
        # Direct Eq. (7) of Adourian et al. (2024), plus the end flux from
        # integrating the bulk pressure term by parts. pi=-rho_F*Psi.
        def side(V):
            normal = V * (U - V) * uv
            div = 2 * U - J * V
            flux = -pi * z * (normal - U * a * div * y)
            # Symmetric weak boundary form, including the derivative of pi*Z.
            work = pi * (
                z * normal - 0.5 * U * (a * (z * div * y + V * ud) + y * (z * div * a + V * vd))
            )
            return x * np.array([avg(flux), avg(work)])

        return side(vp) - side(vm)

    return tab, pressure


def interfaces(m):
    for i, tag, x, u, rm, rp, vm, vp, solid, fluid in jumps(m):
        if tag in ("ICB", "CMB", "seafloor"):
            rf = rm if m.grid.liquid[i - 1] else rp
            yield i, tag, x, u, rm, rp, rf, vm, vp, solid


def unit_potentials(m, cl):
    """Map M-,M+ to total equilibrium Psi at each fixed fluid-solid contact."""
    grid = m.grid
    core = grid.regions[1]
    z, w = grid.z[core], grid.dw[core]
    a, b = grid.a[core.start], grid.b[core.stop - 1]
    sea_floor = grid.b[grid.regions[2].stop - 1]
    change = m.earth.rho[core] * cl.unit_fraction
    im = np.sum(w * change / z)
    ip = np.sum(w * change * z**4)
    c = P4 / 5
    amp, sea = cl.gain
    water = m.earth.rho[-1, -1]
    return {
        "ICB": amp * a**2,
        "CMB": amp * (b**2 * (1 + c * im) - c * ip / b**3),
        "seafloor": -c
        * ((np.array([0.0, 1.0]) + amp * ip) / sea_floor**3 + water * sea * sea_floor**2),
    }


def check(m, name, cl, tables):
    g = m.grid
    scale = factors(m)[0]
    k, g12 = kernels(m, 2)
    adj, _ = cl.correction(m, k, g12)
    P = unit_potentials(m, cl)
    direct = -P4 / 5
    coefs = {
        tag: scale * 3 * x * rf * u * (vp - vm) * P[tag]
        for _, tag, x, u, _, _, rf, vm, vp, _ in interfaces(m)
    }
    corr = np.einsum("i,ijk->jk", sum(coefs.values()), cl.mom)
    # Restrict any new kernel to the solid mantle. Auxiliary contact and
    # sea-level displacements are already included in its source dependence.
    nz = (g.hkm > 0) & (g.hkm < 600)
    for h, wt, val in zip(
        g.hkm[nz], RADIUS * g.dw[nz], (k["full"] + adj + corr)[nz], strict=True
    ):
        tables["mantle"].append({"mode": name, "h_km": h, "weight_km": wt, "K2_F": val})
    ell = m.ell
    pairs = [(0, 0), (ell, 0), (-1, 2), (3, 1), (ell, -2)]
    fx = []
    for order, t in pairs:
        ang, f = sphere(ell, order, t)
        tables["angular"].append(dict(mode=name, **ang))
        fx.append(f)
    sources = {str(d): g.mask(d) for d in DEPTHS}
    sources["balanced"] = balanced(g)[0]
    for label, source in sources.items():
        _, _, mom = cl.project(g, source)
        df, sea, *_ = equilibrium(m.earth, source)
        drho = m.earth.rho * (source + df)
        water = m.earth.rho[-1, -1]
        contribution = {}
        independent = np.zeros((len(fx), 2))
        solid = 0.0
        gap = 0.0
        for i, tag, x, u, rm, rp, rf, vm, vp, vs in interfaces(m):
            psi = direct * (
                np.sum((g.dw * drho * g.z**4)[:i]) / x**3
                + x**2 * (np.sum((g.dw * drho / g.z)[i:]) + water * sea)
            )
            gap = max(gap, abs(psi - P[tag] @ mom))
            contribution[tag] = coefs[tag] @ mom
            for j, work in enumerate(fx):
                independent[j] += scale * work(x, u, vm, vp, -rf * psi)
            solid += scale * 3 * x * u * psi * (rp * vp - rm * vm - (rp - rm) * vs)
        delta = sum(contribution.values())
        angular_err = np.max(abs(independent.sum(axis=1) - delta))
        assert gap < 2e-12 and angular_err < 1e-9 and abs(solid - delta) < 1e-10
        mantle = np.sum(RADIUS * g.dw * source * k["full"])
        fluid = np.sum(RADIUS * g.dw * source * (k["full"] + adj))
        adjusted = np.sum(RADIUS * g.dw * source * (k["full"] + adj + corr))
        assert abs(fluid + delta - adjusted) < 1e-10
        if label == "balanced":
            assert abs(delta) < 1e-12
        tables["work"].append(
            dict(
                mode=name,
                source=label,
                plain=mantle,
                fluid=fluid,
                **contribution,
                delta=delta,
                with_work=adjusted,
                pressure_flux=independent[0, 0],
                interface=independent[0, 1],
                angular_err=angular_err,
                solid_form=solid,
                potential_err=gap,
            )
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    e = Grid(card(args.data / "prem_ocean.txt"), MAIN).earth()
    cl = Closure(e)
    tables = defaultdict(list)
    for name in CENTRES:
        check(solve(e, name), name, cl, tables)
        data = [r for r in tables["work"] if r["mode"] == name]
        row = {"mode": name}
        for key in ("plain", "fluid", "with_work"):
            for i, d in enumerate((100, 200)):
                row[f"{key}_{d}"] = data[i][key] / data[2][key]
        tables["weights"].append(row)
        print(name, *(f"{v:.7f}" for k, v in row.items() if k != "mode"))
    write(args.out, tables)


if __name__ == "__main__":
    main()
