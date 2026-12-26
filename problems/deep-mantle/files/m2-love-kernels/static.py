"""Quasi-static comparison on the identical no-ocean table.

Hydrostatic fluid potential only (Mochizuki 1988, eqs 3,7). Solid
displacements at the two fluid boundaries remain free. See kernels.md.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import contextlib
import csv
import io
import json
from pathlib import Path
from unittest.mock import patch

from flint import arb, arb_mat, arb_poly, ctx, fmpq
from kernel import CORE, Panel, R, integrate, ode, weights


def water(layer, degree, divisions):
    # y=(P/r,P'); dot = r d/dr. No division by the forcing frequency.
    start, stop, density, _, _, mass = layer
    mat = ode.identity(2)
    count = int(((stop - start) * divisions / start).ceil())
    h = (stop - start) / count
    for j in range(count):
        r = arb_poly([start + j * h, h])
        dr = arb_poly(density.derivative())(r)
        m = arb_poly(mass)(r)
        one = arb_poly([1])
        rows = [(r, [-h * one, h * one]), (m * r, [h * (6 * m + 3 * r**4 * dr), -2 * h * m])]
        a, b = ode.poles(rows, arb_mat)
        y = [ode.identity(2)]
        for n in range(1, degree + 1):
            term = arb_mat(2, 2)
            for k in range(1, min(n, len(a)) + 1):
                term += a[k - 1] * y[n - k]
                if k < len(b):
                    term -= b[k] * y[n - k] * (n - k)
            y.append(term / n)
        t, _, _ = ode.tail_end(y, a, b, False, degree)
        mat = t * mat
    return mat


OTHER = Path(__file__).resolve().parents[1] / "20261226-165712-ephemeral6-2a0b"
INDEX = {"h": 0, "k": 1, "l": 4, "H": 5, "K": 6}


def solve(data, degree, divisions, factor=1, need=True):
    # Changing all fluid densities by the same factor allows a check of
    # outer-core compensation without using a solid kernel inside a fluid.
    a, b, d, p, s, m0 = data[1]
    m = (m0 - m0(a)) * factor + m0(a)
    rho = d * factor
    fluid = a, b, rho, p, s, m
    shift = m(b) - m0(b)
    first = ode.center_series(data[0], 200)[0]
    mat = ode.identity(6)
    series = []
    with contextlib.redirect_stdout(io.StringIO()):
        for layer in data[2:]:
            row = (*layer[:5], layer[-1] + shift)
            mat = ode.propagate(row, degree, divisions, series) * mat
    flow = water(fluid, degree, divisions)
    scale = arb.pi() * ode.D / ode.SCALE

    def hydro(x):
        return [scale * rho(x) * m(x) / x, scale * rho(x) * x**2]

    icb = arb_mat([[0, 1, 0, 0, 0, 0], [-3 * rho(a), 0, 0, 1, 0, 0]]) * first
    top = flow * icb
    zero = [0, 0, 0]
    solid = arb_mat(
        [
            zero + [1, 0],
            top.tolist()[0] + [0, 0],
            zero + [0, 0],
            top.tolist()[1] + [3 * rho(b), 0],
            zero + [0, 1],
            zero + [0, 0],
        ]
    )
    g, h = hydro(b)
    for j in range(5):
        solid[2, j] = g * solid[0, j] + h * solid[1, j]
    surf = mat * solid
    g, h = hydro(a)
    left = arb_mat([[-g, -h, 1, 0, 0, 0], [0, 0, 0, 0, 0, 1]]) * first
    right = arb_mat([[0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 0, 1], [0, 3, 0, 1, 0, 0]]) * surf
    system = arb_mat([row + [0, 0] for row in left.tolist()] + right.tolist())
    assert abs(system.det()) > 0
    # Columns: incident tide, unit radial load, unit V test.
    solution = system.solve(
        arb_mat([[0, 0, 0], [0, 0, 0], [0, scale, 0], [0, 0, scale / 6], [-5, 0, 0]])
    )
    v = surf * solution
    mass = arb(data[-1][-1](1) + shift)
    hk = [mass * v[0, 0], -v[1, 0] - 1, mass * v[4, 0]]
    if not need:
        return hk
    params = []
    vec = solid * solution
    # Check what would happen if one imposed the finite-frequency
    # adiabatic relation as an extra constraint on this static closure.
    inner = first * arb_mat(solution.tolist()[:3])
    for x, state in [(a, inner), (b, vec)]:
        gravity = m(x) / x**2
        offset = state[0, 0] + x * state[1, 0] / gravity
        c2 = p(x) ** 2 / (arb.pi() * ode.D)
        strat = rho(x) * gravity + c2 * rho.derivative()(x)
        error = strat * offset
        print("static boundary", x * R, "u+P/g", offset.str(12), "product", error.str(12))
        assert abs(error) > 0
    for layer, lt, rt, poly, t in series:
        params.append((layer, lt, rt, poly, vec))
        vec = t * vec
    assert vec.overlaps(v)
    acc = [[arb(0), arb(0)] for _ in range(2)]
    panels = []
    for layer, lt, rt, poly, vec in reversed(params):
        output = []
        for i in (0, 1):
            start = arb_mat([[z[0], z[i + 1]] for z in vec.tolist()])
            love = [0, 0, mass, 0, v[4 * i, 0], 0]
            duty, acc[i] = weights(layer, lt, rt, poly, start, acc[i], love)
            output.append(duty)
        values, l = output
        values[4] = l[0]  # Static tables only. INDEX describes this layout.
        panels.append(Panel((lt - CORE) * R, (rt - CORE) * R, values))
    return hk, panels[::-1]


def intervals(panels, indices):
    a, b, c, d, e = [integrate(panels, 0, h) for h in (100, 200, 391, 667, 2891)]
    for j in indices:
        i = INDEX[j]
        line = [u[i] for u in (a, b, c, d, e)] + [a[i] / c[i], b[i] / c[i]]
        print("static", j, *[t.str(14) for t in line])


def read_table(panels, full):
    filename = "kernels.csv" if full else "kernels_moduli_fixed.csv"
    with (OTHER / filename).open(encoding="utf8") as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == (336 if full else 138)
    codes = "hkl" if full else "HK"
    true = {code: [] for code in codes}
    prev = 0
    for row in rows:
        a, b = int(row["h_lo"]), int(row["h_hi"])
        assert prev == a < b
        prev = b
        vec = integrate(panels, a, b)
        for code in codes:
            true[code].append(vec[INDEX[code]] / (b - a))
    assert prev == 2891
    for code in codes:
        v = true[code]
        peak = max(t.abs_lower() for t in v)
        for eps in ("0.01", "0.001"):
            k = [arb(row["K" + code.lower() + "_eps" + eps]) for row in rows]
            diffs = [abs(x - t) for x, t in zip(k, v, strict=True)]
            worst = max(t.abs_upper() for t in diffs)
            j = max(range(len(rows)), key=lambda a: diffs[a].abs_upper())
            signs = sum(x * t > 0 for x, t in zip(k, v, strict=True))
            print(
                filename,
                code,
                eps,
                "N",
                len(v),
                "signs",
                signs,
                "max diff",
                worst.str(8),
                "over peak",
                (worst / peak).str(8),
                "at",
                rows[j]["h_lo"],
            )
            assert worst / peak < arb("0.0001") and signs == len(v)


def compensation(data, degree, divisions, panels):
    with (OTHER / "compensated.json").open(encoding="utf8") as file:
        other = json.load(file, parse_float=arb)
    a, b, _, _, _, m = data[1]
    shell = integrate(panels, 0, 2891)
    outer = []
    for eps in (fmpq(1, 1000), fmpq(1, 10**8)):
        xp = solve(data, degree, divisions, 1 + eps, False)
        xm = solve(data, degree, divisions, 1 - eps, False)
        outer = [(u - v) / (2 * eps) for u, v in zip(xp, xm, strict=True)]
        print("outer-core central difference", eps, *[x.str(14) for x in outer])
        if eps == fmpq(1, 1000):
            for j, t in enumerate("hkl"):
                assert abs(outer[j] - other["D_outer_core"][t]) < arb("1e-8")
    for tag, mass, vec in [("mantle", shell[2], shell), ("outer_core", m(b) - m(a), outer)]:
        for i, name in enumerate("hk"):

            def effect(h, i=i, vec=vec, mass=mass):
                q = integrate(panels, 0, h)
                return q[i] - q[2] * vec[i] / mass

            v = [effect(h) / effect(391) for h in (100, 200)]
            diff = [q - other[tag][name]["w" + str(h)] for q, h in zip(v, (100, 200), strict=True)]
            print(
                tag,
                name,
                "weights",
                *[t.str(13) for t in v],
                "vs source",
                *[t.str(6) for t in diff],
            )
            assert all(abs(t) < arb("0.0001") for t in diff)


def comparison(second):
    if not __debug__:
        raise ValueError("assertions required")
    ctx.prec, degree, divisions = (384, 97, 33) if second else (288, 80, 24)
    ctx.cap = 98
    data = ode.materials()
    for layer in data:
        ode.check_positive(layer)
    for numer in (667430, 667230):
        print("G", numer, "e-16")
        with patch.object(ode, "W", fmpq(0)), patch.object(ode, "D", ode.D * fmpq(numer, 667430)):
            hk, panels = solve(data, degree, divisions)
            for name, x, ref in zip(
                ("h", "k", "l"), hk, ("0.603741", "0.298231", "0.084010"), strict=True
            ):
                assert x.rad() < arb("1e-30")
                print(
                    "static",
                    name,
                    x.str(21),
                    "relative to eq. 6, percent",
                    ((x / arb(ref) - 1) * 100).str(10),
                )
            intervals(panels, INDEX)
            if numer == 667230:
                other = json.loads((OTHER / "kernel_summary.json").read_text(), parse_float=arb)
                print(
                    "vs source base",
                    *[(x - other["base"][k]).str(5) for k, x in zip("hkl", hk, strict=True)],
                )
                for full in (True, False):
                    read_table(panels, full)
                compensation(data, degree, divisions, panels)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--second", action="store_true")
    comparison(p.parse_args().second)
