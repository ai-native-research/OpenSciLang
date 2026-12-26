"""After unsealing: distinguish material, normalization, slip and quadrature.

Uses no prior solver. Reads a pinned list of polynomial coefficients as data.
See METHOD.md for the integration by parts and the convention for jumps.
CC BY 4.0, dainuofei.
"""

import argparse
import ast
import itertools
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

import numpy as np
from compare import KW, pinned, rows, weights
from experiment import CENTRES, DEPTHS, MAIN, B, write
from numpy.polynomial import Polynomial
from waves import (
    CMB,
    P4,
    RADIUS,
    RHO,
    VUNIT,
    Boundary,
    Grid,
    attenuation,
    card,
    gauss,
    isotropic,
)
from woodhouse import balanced, factors, kernels, potential


def parameters(problem):
    # Read numeric literals, never import or execute this program.
    path = pinned(problem, f"{KW}/stoneley_kernels.py")
    (assignment,) = [
        n
        for n in ast.parse(path.read_text("utf8")).body
        if isinstance(n, ast.Assign)
        and len(n.targets) == 1
        and isinstance(n.targets[0], ast.Name)
        and n.targets[0].id == "PREM"
    ]
    table = ast.literal_eval(ast.unparse(assignment.value).replace("np.inf", "0"))
    return [
        (a, b, Polynomial(c), Polynomial(v), Polynomial(t), qm, qk)
        for a, b, c, v, t, qm, qk in table
    ]  # qm=0 denotes no shear attenuation


def polynomial_earth(deck, table, setup=MAIN):
    """Same knots as the CIG case; replace material and inner mass analytically."""
    grid = Grid(deck, setup)
    assert len(grid.pieces) == len(table)
    for i, (a, b, rho, vp, vs, qm, qk) in enumerate(table):
        piece = grid.pieces[i].copy()
        np.testing.assert_allclose(piece[0, [0, -1]] / 1000, [a, b])
        piece[1] = 1000 * rho(piece[0] / (1000 * RADIUS))
        grid.pieces[i] = piece
        idx = grid.owner == i
        x = grid.z[idx]
        r = 1000 * rho(x) / RHO
        mu = r * (vs(x) * 1000 / VUNIT) ** 2
        k = r * (vp(x) * 1000 / VUNIT) ** 2 - 4 * mu / 3
        moduli = isotropic(k, mu)
        grid.data[0, idx] = r
        grid.data[1:6, idx] = moduli
        grid.data[6, idx] = (1000 / RHO) * rho.deriv()(x)
        grid.data[7:, idx] = moduli * attenuation(moduli, 1 / qk, 1 / qm if qm else 0.0)
    central = table[0][2] * Polynomial([0, 0, 1])
    grid.inner_mass = (P4 * 1000 / RHO) * central.integ()(grid.a[0])
    return grid.earth()


def sample(grid, values, y):
    """Interpolate within the containing smooth panel, never across a jump."""
    loc = np.searchsorted(grid.b, y)
    assert np.all((grid.a[loc] <= y) & (y <= grid.b[loc]))
    u = 2 * (y - grid.a[loc]) / grid.h[loc, 0] - 1
    return interpolate(grid, values[loc], u)


def interpolate(grid, y, u):
    n = len(grid.t) - 1
    mat = np.polynomial.legendre.legvander(2 * grid.t - 1, n)
    row = np.polynomial.legendre.legvander(u, n) @ np.linalg.inv(mat)
    return np.sum(y * row, axis=-1)


def jumps(m):
    """All material breaks, including welded contacts and the free surface."""
    grid = m.grid
    divs = np.r_[1 + np.flatnonzero(np.diff(grid.owner)), len(grid.b)]
    left = [grid.pieces[i][1, -1] / RHO for i in grid.owner[divs - 1]]
    right = [grid.pieces[i][1, 0] / RHO for i in grid.owner[divs[:-1]]] + [0.0]
    for i, rm, rp in zip(divs, left, right, strict=True):
        x = grid.b[i - 1]
        tag = "welded"
        u = float(interpolate(grid, m.U[i - 1], 1.0)[0])
        vm = float(interpolate(grid, m.V[i - 1], 1.0)[0])
        vp = vm
        slip = i < len(grid.b) and grid.liquid[i - 1] != grid.liquid[i]
        if slip or not rp:
            phase = next(j for j, reg in enumerate(grid.regions) if reg.stop == i)
            tag = ("ICB", "CMB", "seafloor", "surface")[phase]
            g = (grid.inner_mass + P4 * np.sum(m.earth.rho[:i] * grid.dm[:i])) / x**2

            def uv(trace, rho, g=g, x=x):
                if len(trace) == 6:
                    return trace[0], trace[4]
                u, tr, p, _ = trace
                return u, (g * u + p - tr / rho) / (m.w2 * x)

            u, vm = uv(m.traces[phase][1], rm)
            vp = uv(m.traces[phase + 1][0], rp)[1] if rp else vm
        solid = vp if grid.liquid[i - 1] else vm
        fluid = vm if grid.liquid[i - 1] else vp
        yield i, tag, x, u, rm, rp, vm, vp, solid, fluid


def ibp(m, s, source, scale):
    """A1 static potential term by layerwise integration by parts, plus alternatives.

    All results here use the frozen normalization. A discontinuous horizontal
    displacement makes [rho V] and [rho] mean(V) different, even for tiny [rho].
    """
    g, rho, rx = m.grid, m.earth.rho, m.earth.rhox
    z, u, v = g.z, m.U, m.V
    H = s * (s + 1)
    drho = source * rho
    phi, phix = potential(m, s, drho)
    div = m.Ux + (2 * u - m.j * v) / z
    bulk = -scale * np.sum(g.dm * (2 * rho * div + rx * u) * (u * phix + 0.5 * H * v * phi / z))
    jumps_exact = 0.0
    terms = {
        "ICB": 0.0,
        "CMB": 0.0,
        "seafloor": 0.0,
        "surface": 0.0,
        "welded": 0.0,
        "solid": 0.0,
        "fluid": 0.0,
    }
    for i, tag, x, U, rm, rp, vm, vp, solid, fluid in jumps(m):
        lower = np.sum((g.dw * drho * z ** (s + 2))[:i]) / x ** (s + 1)
        upper = np.sum((g.dw * drho * z ** (1 - s))[i:]) * x**s
        psi = -P4 * (lower + upper) / (2 * s + 1)
        psix = P4 * ((s + 1) * lower - s * upper) / ((2 * s + 1) * x)
        dr = rp - rm
        drv = rp * vp - rm * vm
        jumps_exact -= scale * x * x * U * (U * psix * dr + 0.5 * H * psi / x * drv)
        for name, picked in [(tag, (vm + vp) / 2), ("solid", solid), ("fluid", fluid)]:
            terms[name] += scale * 0.5 * H * x * U * psi * (drv - dr * picked)
    return bulk, jumps_exact, terms


def check_ibp(m, label, mode, tables):
    g = m.grid
    _, scale = factors(m)
    for s in (0, 2):
        k, (g1, g2) = kernels(m, s)
        tests = {str(d): g.mask(d) for d in DEPTHS}
        if s == 2:
            tests["balanced"] = balanced(g)[0]
        for case, f in tests.items():
            drho = f * m.earth.rho
            phi, phix = potential(m, s, drho)
            # In A1 only one local 4 pi G term is explicit. The other
            # comes from the second derivative of the imposed potential.
            direct = scale * np.sum(
                g.dm * (g1 * phi + g2 * phix + P4 * m.earth.rho * m.U**2 * drho)
            )
            bulk, exact, shifts = ibp(m, s, f, scale)
            base = RADIUS * np.sum(g.dw * k["frozen"] * f)
            mean_shift = sum(
                shifts[key] for key in ("ICB", "CMB", "seafloor", "welded", "surface")
            )
            err = bulk + exact - direct
            tables["parts"].append(
                dict(
                    mode=mode,
                    model=label,
                    s=s,
                    source=case,
                    frozen=base,
                    static=direct,
                    bulk=bulk,
                    exact_jump=exact,
                    residual=err,
                    mean_shift=mean_shift,
                    **shifts,
                )
            )
            assert abs(err) < 1e-7, (mode, label, case, direct, bulk, exact, err)
            if s == 0 or case == "balanced":
                assert abs(mean_shift) < 2e-12


def reference_nodes(table):
    """Only the quadrature rule behind the old profile, no FE approximation."""
    cuts = {r for reg in table for r in reg[:2]}
    cuts.update(CMB + h for h in (-100, -50, 50, 100, 150, 200, 250, 300, 391))
    cuts = sorted(cuts)
    t, w, _ = gauss(10)
    nodes, weights_ = [], []
    for a, b in itertools.pairwise(cuts):
        step = 8 if abs((a + b) / 2 - CMB) < 600 else 40
        if b > 6000:
            step = min(step, 20)
        n = int(np.ceil((b - a) / step))
        h = (b - a) / n
        nodes.extend((a + h * (np.arange(n)[:, None] + t)).ravel() / RADIUS)
        weights_.extend(np.tile(w * h / RADIUS, n))
    return np.array(nodes), np.array(weights_)


def quadrature(m, s, y, dw):
    """Pointwise change in the bulk term from splitting at a shared node.

    Return two shifts from the continuous integral: symmetric and right-only
    at equality. For r < y use the interior branch of the Green function.
    """
    g = m.grid
    x, u, v = g.z, m.U, m.V
    div = m.Ux + (2 * u - m.j * v) / x
    F = 2 * m.earth.rho * div + m.earth.rhox * u
    tangential = s * (s + 1) * v / 2
    low = F * (s * u + tangential) * x ** (s + 1)
    high = F * (-(s + 1) * u + tangential) * x ** (-s)
    precise = (
        sample(g, g.prefix(low), y) / y ** (s + 1) + sample(g, g.prefix(high, True), y) * y**s
    )
    left, right = dw * sample(g, low, y), dw * sample(g, high, y)
    # The omitted tiny inner portion enters the left integral only,
    # and is negligible at degrees 11 to 26.
    include_right = (
        np.r_[0.0, np.cumsum(left[:-1])] / y ** (s + 1) + np.cumsum(right[::-1])[::-1] * y**s
    )
    symmetric = include_right + 0.5 * (left / y ** (s + 1) - right * y**s)
    scale = factors(m)[1] * sample(g, m.earth.rho, y) * y**2 / RADIUS
    return tuple(scale * P4 / (2 * s + 1) * (a - precise) for a in (symmetric, include_right))


def mean_effect(m, s, y):
    """Difference [rho V] - [rho]*mean(V), expressed as a kernel correction."""
    H = s * (s + 1)
    b = np.zeros_like(y)
    for _, _, x, U, rm, rp, vm, vp, _, _ in jumps(m):
        delta = (rp + rm) * (vp - vm) / 2
        green = -P4 / (2 * s + 1) * np.minimum(x, y) ** s / np.maximum(x, y) ** (s + 1)
        b += H / 2 * x * U * delta * green
    return factors(m)[1] * sample(m.grid, m.earth.rho, y) * y**2 * b / RADIUS


def integrate_nodes(y, dw, k):
    h = y * RADIUS - CMB
    return [RADIUS * np.sum(dw * k * (h > 0) * (h < d)) for d in DEPTHS]


def profile_check(mode, m, main, table, ref, tables):
    y, dw = reference_nodes(table)
    g = m.grid
    ok = y >= g.a[0]
    y, dw = y[ok], dw[ok]
    h = y * RADIUS - CMB
    use = (h >= -300) & (h <= 600)
    old = ref["profile"]
    np.testing.assert_allclose(h[use], old["h_km"], atol=0.000501, rtol=0)
    k0 = sample(g, kernels(m, 0)[0]["frozen"], y)
    k2 = sample(g, kernels(m, 2)[0]["frozen"], y)
    main_k2 = sample(main.grid, kernels(main, 2)[0]["full"], y)
    mean = k2 + mean_effect(m, 2, y)
    sym, right = quadrature(m, 2, y, dw)
    ref_k2 = np.asarray(old["K2_rho_gen_mean"])
    ref_k0 = np.asarray(old["K0_rho"])
    measures = {
        "TI": (main_k2, ref_k2),
        "poly": (k2, ref_k2),
        "poly_mean": (mean, ref_k2),
        "poly_mean_mid": (mean + sym, ref_k2),
        "poly_mean_right": (mean + right, ref_k2),
        "poly_s0": (k0, ref_k0),
    }
    for key, (k, old_k) in measures.items():
        shell = integrate_nodes(y, dw, k)
        prior = ref["shell_integrals_uHz_per_unit_dlnm"]
        vals = prior["K2"]["rho_gen_mean"] if key != "poly_s0" else prior["K0"]["rho"]
        original = [vals[f"h0_{d}"] for d in DEPTHS]
        tables["sampling"].append(
            {
                "mode": mode,
                "variant": key,
                "B100": shell[0],
                "B200": shell[1],
                "B391": shell[2],
                "w100": shell[0] / shell[2],
                "w200": shell[1] / shell[2],
                "d100": shell[0] - original[0],
                "d200": shell[1] - original[1],
                "d391": shell[2] - original[2],
            }
        )
        # Gauss-weighted L2 differences on each phase separately.
        for label, sel in [
            ("core", h[use] < 0),
            ("mantle", h[use] > 0),
            ("target", (h[use] > 0) & (h[use] < 391)),
        ]:
            a, b, w = k[use][sel], old_k[sel], dw[use][sel]
            err = np.sqrt(w @ ((a - b) ** 2) / (w @ (b**2)))
            shape = np.sqrt(w @ ((a * original[2] / shell[2] - b) ** 2) / (w @ (b**2)))
            tables["profiles"].append(
                {
                    "mode": mode,
                    "region": label,
                    "variant": key,
                    "count": len(b),
                    "rms_rel": err,
                    "shape_rel": shape,
                    "max_abs": np.max(abs(a - b)),
                }
            )


def solve(earth, mode):
    op = Boundary(earth, int(mode.split("S")[1]))
    fc = CENTRES[mode]
    return op.solution(op.root(fc - 7, fc + 7))


def energy(m):
    g = m.grid
    k = g.dm * m.earth.rho * (m.U**2 + m.j * m.V**2)
    return np.sum(k[abs(g.hkm) < 400]) / m.inertia


def model_row(mode, label, m, base):
    k = kernels(m, 2)[0]["frozen"]
    b, c, d = [B(m.grid, k, h) for h in DEPTHS]
    return {
        "mode": mode,
        "model": label,
        "nu": m.nu,
        "I": m.inertia,
        "ke400": energy(m),
        "overlap": base.overlap(m),
        "frozen100": b,
        "frozen200": c,
        "frozen391": d,
        "numerator100": b * m.nu * m.inertia,
        "numerator391": d * m.nu * m.inertia,
        "w100": b / d,
        "w200": c / d,
    }


def path25(ti, voigt, tables):
    """Continuously turn off TI only in the upper 220 km of the model."""
    previous = None
    for alpha in np.linspace(0, 1, 11):
        e = ti.grid.earth()
        blend = alpha * (e.grid.z > 6151 / RADIUS)
        e.c0 = ti.c0 + blend * (voigt.c0 - ti.c0)
        e.slope = ti.slope + blend * (voigt.slope - ti.slope)
        op = Boundary(e, 25)
        pair = [op.solution(op.root(a, b)) for a, b in ((5390, 5404), (5410, 5430))]
        if previous is None:
            first = pair
            previous = first
        for i, m in enumerate(pair):
            row = model_row("2S25" if i == 0 else "upper_neighbor", "blend", m, first[i])
            tables["branch"].append(
                dict(
                    alpha=alpha,
                    **row,
                    other=first[1 - i].overlap(m),
                    prev=previous[i].overlap(m),
                    gap=pair[1].nu - pair[0].nu,
                )
            )
        previous = pair


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("data", "raw", "problem", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    a = parser.parse_args()
    if a.out.exists():
        parser.error("Use a new output directory.")
    table = parameters(a.problem)
    kw = weights(a.problem)
    deck = card(a.data / "prem_ocean.txt")
    ti = Grid(deck, MAIN).earth()
    iso = Grid(deck, replace(MAIN, isotropic=True)).earth()
    poly = polynomial_earth(deck, table)
    tables = defaultdict(list)
    for r in rows(a.raw / "summary.csv"):
        mode = r["mode"]
        base = solve(ti, mode)
        varied = solve(iso, mode)
        matched = solve(poly, mode)
        for label, m in (("TI", base), ("Voigt", varied), ("poly", matched)):
            row = model_row(mode, label, m, base)
            tables["models_matched"].append(row)
            if label == "TI":
                np.testing.assert_allclose(row["w100"], float(r["w100"]), atol=2e-9, rtol=0)
                np.testing.assert_allclose(row["nu"], float(r["nu"]), atol=2e-7, rtol=0)
            check_ibp(m, label, mode, tables)
        if mode in kw:
            profile_check(mode, matched, base, table, kw[mode], tables)
    path25(ti, iso, tables)
    for tag in ("TI", "poly", "poly_mean", "poly_mean_mid", "poly_mean_right", "poly_s0"):
        tab = [r for r in tables["profiles"] if r["variant"] == tag and r["region"] == "target"]
        tab2 = [r for r in tables["sampling"] if r["variant"] == tag]
        print(
            tag,
            "max L2 rel / renormalized / abs(d100):",
            *(f"{max(r[k] for r in tab):.6g}" for k in ("rms_rel", "shape_rel")),
            f"{max(abs(r['d100']) for r in tab2):.5g}",
        )
    print("max parts residual:", max(abs(r["residual"]) for r in tables["parts"]))
    write(a.out, tables)


if __name__ == "__main__":
    main()
