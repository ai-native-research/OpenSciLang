"""Reproduce the nine modes, signed kernels and controls without community inputs.

    python experiment.py --data DIR --out NEW_DIR

Only the three checked data files described in README.md are read. CC BY 4.0.
"""

import argparse
import csv
import hashlib
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

import numpy as np
from fluid import Closure
from waves import RADIUS, RHO, Boundary, Grid, Setup, card, earthscope
from woodhouse import (
    balanced,
    cross,
    dynamic_check,
    equilibrium,
    factors,
    hydro_test,
    kernels,
    responses,
    surface_matrix,
)

FROSPY = "a1d3aca11a3960465c95804905c836dce487d7934a158c99a4326770d404d3f1"
# Coarse frequency search centres (microHz); these are NOT targets of a fit.
CENTRES = {
    "1S11": 2350,
    "1S12": 2555,
    "1S13": 2765,
    "1S14": 2975,
    "2S15": 3240,
    "2S16": 3445,
    "2S17": 3655,
    "2S25": 5400,
    "3S26": 5620,
}
# Koelemeijer, Deuss & Ritsema (2013), Table 2, PREM column (not observations).
KDR = {
    "1S11": 2347.58,
    "1S12": 2555.09,
    "1S13": 2766.28,
    "1S14": 2975.83,
    "2S15": 3240.91,
    "2S16": 3443.51,
    "2S25": 5398.30,
    "3S26": 5620.57,
}
DEPTHS = (100, 200, 391)
MAIN = Setup(step=18.0, stages=6, inner=50.0)
COARSE = Setup(step=52.0, stages=4, inner=150.0)
FINE = Setup(step=9.0, stages=7, inner=25.0)


def catalogue(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != FROSPY:
        raise ValueError("Expected FrosPy modes-full.dat, see README.")
    result = {}
    with path.open(encoding="utf8", newline="") as f:
        for row in csv.reader(f, skipinitialspace=True):
            if len(row) >= 4 and row[1] == "s":
                result[row[0] + "S" + row[2]] = 1000.0 * float(row[3])
    return result


def write(out, tables):
    def fmt(x):
        if isinstance(x, (float, np.floating)):
            assert np.isfinite(x)
            return f"{x:.17g}"
        return x

    out.mkdir(parents=True, exist_ok=False)
    for name, records in tables.items():
        with (out / (name + ".csv")).open("x", newline="", encoding="utf8") as f:
            w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
            w.writeheader()
            for record in records:
                assert list(record) == w.fieldnames
                w.writerow({k: fmt(v) for k, v in record.items()})


def B(grid, values, d):
    return np.sum(grid.dw * RADIUS * values * (1 if d == "global" else grid.mask(d)))


def ratios(grid, k):
    den = B(grid, k, 391)
    assert abs(den) > 1.0e-6
    return B(grid, k, 100) / den, B(grid, k, 200) / den


def central_term(m, g0):
    # Only the static s=0 monopole of the unsolved central ball survives.
    # It gives delta g = M_in / x^2 on the wave grid, with M_in already
    # including 4 pi G.  In A17 this cancels the volume factor x^2.
    return factors(m)[0] * m.grid.inner_mass * np.sum(m.grid.dw * g0[1])


def branch_tests(name, m, survey, models, tables):
    """Frequency-indexed identification, a sign survey and mass overlaps."""
    ell, fc = m.ell, CENTRES[name]
    coarse = Boundary(survey, ell)
    fine = Boundary(m.earth, ell)
    for v in coarse.survey(fc - 120.0, fc + 120.0, 5.0):
        trial = fine.solution(fine.root(v - 0.5, v + 0.5))
        k, _ = kernels(trial, 2)
        a, b = ratios(m.grid, k["full"])
        tables["neighbors"].append(
            {
                "mode": name,
                "nu": trial.nu,
                "I": trial.inertia,
                "overlap": m.overlap(trial),
                "w100": a,
                "w200": b,
            }
        )
    for label, earth in models.items():
        op = Boundary(earth, ell)
        if label == "no_dispersion":
            # A neighbouring pole may move closer than the tracked branch.
            roots = Boundary(models["off_survey"], ell).survey(fc - 25.0, fc + 65.0, 4.0)
            pool = [op.solution(op.root(v - 0.5, v + 0.5)) for v in roots]
            trial = max(pool, key=m.overlap)
        elif label == "off_survey":
            continue
        else:
            trial = op.solution(op.root(fc - 7, fc + 7))
        ol = m.overlap(trial) if np.array_equal(m.grid.z, trial.grid.z) else ""
        k, parts = kernels(trial, 2)
        a, b = ratios(earth.grid, k["full"])
        ke, g0 = kernels(trial, 0)
        extra = central_term(trial, g0)
        full = B(earth.grid, ke["full"], "global") + extra
        aeq = beq = ""
        if earth.grid.setup.ocean:
            correction, _ = Closure(earth).correction(trial, k, parts)
            aeq, beq = ratios(earth.grid, k["full"] + correction)
        tables["models"].append(
            dict(
                mode=name,
                variant=label,
                nu=trial.nu,
                w100=a,
                w200=b,
                overlap=ol,
                global0=full,
                central=extra,
                eq100=aeq,
                eq200=beq,
                **trial.checks(),
            )
        )
        if label in ("fine", "coarse"):
            assert abs(trial.nu - m.nu) < 1.0e-4
            np.testing.assert_allclose(
                [a, b], ratios(m.grid, kernels(m, 2)[0]["full"]), atol=2.0e-7, rtol=0.0
            )


def radial(name, m, k0, g0, surfaces, tables):
    """Central differences with independent root searches and dispersive moduli."""
    grid = m.grid
    for d in (*DEPTHS, "global"):
        extra = central_term(m, g0) if d == "global" else 0.0
        exact = B(grid, k0["full"], d) + extra
        fac, fixed = factors(m)
        frozen = B(grid, k0["frozen"], d) + extra * fixed / fac
        for eps in (1.0e-4, 2.5e-5):
            values, ol = [], []
            for sign in (1, -1):
                b = Boundary(grid.earth(d, sign * eps), m.ell)
                nu = b.root(m.nu - 1, m.nu + 1)
                values.append(nu)
                ol.append(m.overlap(b.solution(nu)))
            fd = (values[0] - values[1]) / (2 * eps)
            assert min(ol) > 0.9999
            assert abs(fd - exact) <= max(1.0e-4, 0.001 * abs(exact))
            tables["radial"].append(
                {
                    "mode": name,
                    "km": d,
                    "eps": eps,
                    "plus": values[0],
                    "minus": values[1],
                    "fd": fd,
                    "K0": exact,
                    "frozen": frozen,
                    "central": extra,
                    "rel": fd / exact - 1,
                    "min_overlap": min(ol),
                }
            )
    surf = surface_matrix(m, 0, g0)[-1] / RADIUS
    for delta, (up, down) in surfaces.items():
        values = [Boundary(e, m.ell).root(m.nu - 1, m.nu + 1) for e in (up, down)]
        fd = (values[0] - values[1]) / (2 * delta)
        assert abs(fd - surf) < 2.0e-6 * abs(surf)
        tables["surface"].append(
            {
                "mode": name,
                "km": delta,
                "plus": values[0],
                "minus": values[1],
                "derivative": surf,
                "fd": fd,
                "rel": fd / surf - 1,
            }
        )


def control(name, m, k0, k, tables):
    grid = m.grid
    total = k["full"]
    omissions = {
        "fixed_moduli": total - k["elastic"],
        "drop_A48": total - k["inner"] - k["outer"],
        "drop_inner": total - k["inner"],
        "drop_outer": total - k["outer"],
        "drop_P_terms": total - k["dynamic"],
        "use_s0": k0["full"],
        "unsigned": abs(total),
        "constant_kg_m3": total / (m.earth.rho * RHO),
    }
    for label, profile in omissions.items():
        w1, w2 = ratios(grid, profile)
        tables["controls"].append(
            {
                "mode": name,
                "variant": label,
                "w100": w1,
                "w200": w2,
                "B100": B(grid, profile, 100),
                "B391": B(grid, profile, 391),
            }
        )


def profile(name, grid, k0, k, correction, tables):
    # A row is one quadrature point. Integrals use weight_km, never a trapezoid
    # across a discontinuity. The liquid-side curve is formal, not an independent
    # equilibrated liquid density variable.
    for i, j in zip(*np.where((grid.hkm >= -300) & (grid.hkm <= 600))):
        h = grid.hkm[i, j]
        tables["kernels"].append(
            dict(
                mode=name,
                h_km=h,
                weight_km=RADIUS * grid.dw[i, j],
                K0=k0["full"][i, j],
                K2=k["full"][i, j],
                K2_fluid_equilibrium=k["full"][i, j] + correction[i, j] if h > 0.0 else "",
                **{key: v[i, j] for key, v in k.items() if key != "full"},
            )
        )


def one(name, earth, fref, closure, models, surfaces, tables):
    g, fc = earth.grid, CENTRES[name]
    boundary = Boundary(earth, int(name.split("S")[1]))
    m = boundary.solution(boundary.root(fc - 7, fc + 7))
    k0, g0 = kernels(m, 0)
    k2, g2 = kernels(m, 2)
    correction, coefficients = closure.correction(m, k2, g2)
    augmented = k2["full"] + correction
    a, b = ratios(g, k2["full"])
    aeq, beq = ratios(g, augmented)
    fac, fixed = factors(m)
    checks = {**m.checks(), **dynamic_check(m)}
    assert checks["jumpmax"] < 1.0e-7 and max(checks["P_rel"], checks["q_rel"]) < 1.0e-7
    # Free liquid surface: the zero-traction limit of K2 times the radius
    # also gives the response to a sheet of water at the free surface.
    surf2 = surface_matrix(m, 2, g2)[-1] / RADIUS
    at_one = np.polynomial.legendre.legvander(2 * g.t - 1, g.setup.stages - 1)
    val = np.linalg.solve(at_one, k2["full"][-1]).sum()
    assert abs(val - surf2) < 1.0e-8
    for ireg, edge, side in ((1, 1.0, "core"), (2, -1.0, "mantle")):
        panel = g.regions[ireg].stop - 1 if edge == 1.0 else g.regions[ireg].start

        def limit(field, edge=edge, panel=panel):
            return np.polynomial.legendre.legval(edge, np.linalg.solve(at_one, field[panel]))

        tables["limits"].append(
            {
                "mode": name,
                "side": side,
                "K0": limit(k0["full"]),
                "K2": limit(k2["full"]),
                "U": limit(m.U),
                "V": limit(m.V),
                "R": limit(m.R),
                "T": limit(m.T),
                "P": limit(m.P),
                "Px": limit(m.Px),
                "q": limit(m.q),
                "q_check": limit(m.Px) + 4 * limit(m.earth.rho) * limit(m.U),
            }
        )
    df = m.nu - KDR[name] if name in KDR else ""
    print(f"{name:5} {m.nu:12.6f} {a:.8f} {b:.8f} {aeq:.8f} {beq:.8f}", flush=True)
    if name in KDR:
        assert abs(df) <= 0.1
    assert abs(m.nu - fref[name]) < 0.1
    tables["summary"].append(
        dict(
            mode=name,
            nu=m.nu,
            df_KDR13=df,
            df_catalog=m.nu - fref[name],
            w100=a,
            w200=b,
            B100=B(g, k2["full"], 100),
            B200=B(g, k2["full"], 200),
            B391=B(g, k2["full"], 391),
            w100_equilibrium=aeq,
            w200_equilibrium=beq,
            c_minus=coefficients[0],
            c_plus=coefficients[1],
            dispersion_factor=fac / fixed,
            surface2=surf2,
            surface2_limit=val,
            **checks,
        )
    )
    profile(name, g, k0, k2, correction, tables)
    control(name, m, k0, k2, tables)
    radial(name, m, k0, g0, surfaces, tables)
    shapes = {str(d): g.mask(d) for d in DEPTHS}
    shapes["balanced"] = balanced(g)[0]
    for label, source in shapes.items():
        for s, k, parts in [(0, k0, g0), (2, k2, g2)]:
            res = responses(m, k, source)
            tables["terms"].append(dict(mode=name, s=s, source=label, **res))
            check = cross(m, s, source, k, parts)
            assert max(abs(check[key] - check["A48"]) for key in ("A1", "A17")) < 2.0e-8
            tables["integrals"].append(dict(mode=name, s=s, source=label, **check))
        hydro = hydro_test(m, source, k2, g2)
        formula = np.sum(augmented * g.dw * RADIUS * source)
        induced, sea, moments = closure.project(g, source)
        induced2, sea2, *_ = equilibrium(earth, source)
        err = np.max(abs(induced - induced2[g.regions[1]]))
        assert abs(sea - sea2) < 1.0e-11 and err < 1.0e-11
        assert max(abs(hydro[key] - formula) for key in ("direct", "sum")) < 2.0e-8
        if label == "balanced":
            assert np.max(abs(moments)) < 1.0e-14 and abs(formula - hydro["free"]) < 1.0e-9
        tables["fluid"].append(
            dict(
                mode=name,
                source=label,
                minus=moments[0],
                plus=moments[1],
                moment_sum=formula,
                core_err=err,
                sea_err=abs(sea - sea2),
                **hydro,
            )
        )
    branch_tests(name, m, models["coarse"], models, tables)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Please use a fresh output directory.")
    deck = card(args.data / "prem_ocean.txt")
    emc = earthscope(args.data / "PREM_1s.csv")
    fref = catalogue(args.data / "modes-full.dat")
    base = Grid(deck, MAIN).earth()
    models = {
        "coarse": Grid(deck, COARSE).earth(),
        "fine": Grid(deck, FINE).earth(),
        "Voigt": Grid(deck, replace(MAIN, isotropic=True)).earth(),
        "card_Q": Grid(deck, replace(MAIN, dispersion="card")).earth(),
        "no_ocean": Grid(deck, replace(MAIN, ocean=False)).earth(),
        "no_dispersion": Grid(deck, replace(MAIN, dispersion="off")).earth(),
        "off_survey": Grid(deck, replace(COARSE, dispersion="off")).earth(),
        "EarthScope": Grid(emc, MAIN).earth(),
        "EarthScope_Voigt": Grid(emc, replace(MAIN, isotropic=True)).earth(),
    }
    surfaces = {
        delta: tuple(Grid(deck, replace(MAIN, surface=d)).earth() for d in (delta, -delta))
        for delta in (0.05, 0.01)
    }
    cl = Closure(base)
    _, coef = balanced(base.grid)
    tables = defaultdict(list)
    tables["coupling"].append(
        {
            "M11": cl.gain[0, 0],
            "M12": cl.gain[0, 1],
            "M21": cl.gain[1, 0],
            "M22": cl.gain[1, 1],
            "condition": cl.condition,
            "layer1": coef[0],
            "layer2": coef[1],
            "layer3": coef[2],
        }
    )
    print("mode   nu (uHz)      w100       w200       eq100      eq200")
    for name in CENTRES:
        one(name, base, fref, cl, models, surfaces, tables)
    write(args.out, tables)
    print("All checks passed.")


if __name__ == "__main__":
    main()
