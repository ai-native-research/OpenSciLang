"""Replay the M2 tests from the small model files, fits and numerical witnesses.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from bounds import (
    CASES,
    DEGREES,
    HEIGHTS,
    ROOT,
    SPEEDS,
    energy_bound,
    observe,
    problem,
    quoted_limits,
    stack,
    upper_bound,
    verify,
)
from compensate import BOTH, FLIP, MOVE, replay, solve, speed_bounds
from earth import Earth, dissipative, radial
from harmonics import bound, footprints, global_rms, inner, project, templates
from inputs import check_inputs
from network import analysis


def fields(k, b, degrees=DEGREES, mode="rho"):
    return {h: project(k, b, h, degrees, mode) for h in HEIGHTS}


def weights(g):
    u = g[350]
    return [inner(g[h], u) / inner(u, u) for h in (100, 191, 200)]


def summaries(k, bs):
    print("\nGlobal complex phasor. rms and upper bounds in mm, positive uplift.")
    print(
        "area, mode, rms(350 at 1%), w100/191/200, equivalent toy %, rms flip/move, max bound move"
    )
    for name, b in zip(("Africa", "Pacific", "joint"), bs, strict=True):
        for mode in ("rho", "moduli", "freeze") if name == "joint" else ("rho",):
            g = fields(k, b, mode=mode)
            w = weights(g)
            move = 0.8 * (g[200] - g[191])
            print(
                name,
                mode,
                global_rms(g[350]),
                *w,
                -0.2 + 0.8 * w[0],
                0.8 * global_rms(g[100]),
                global_rms(move),
                bound(move),
            )
    g = fields(k, bs[2])
    print(
        "350 at 1% vs 667/680/700 at 0.5%, rms mm:",
        *[global_rms(g[350] - 0.5 * g[h]) for h in (667, 680, 700)],
    )
    print("density and Vs directions at 350: normalized inner products, global")
    for b in bs:
        rho = project(k, b, 350, DEGREES)
        vs = project(k, b, 350, DEGREES, "Vs")
        print(inner(rho, vs) / global_rms(rho) / global_rms(vs))
    print(
        "Radial test s=2,l=2,h=350: rho explicit, mu, kappa, static potential",
        k[2, 2, 350],
    )


def bounds_table(k, b, cert, bundled):
    print("\nNumerical witnesses (speed in %, residual in mm):")
    print(
        "case, lower, sampled, upper, rms (tested), rms (full phasor), rms floor at cap 0.05%"
    )
    rows = {}
    for case in CASES:
        key = "-".join(case)
        result = verify(k, b, case, cert[key], goals=cert["goals"])
        rows[key] = result
        print(key, *[f"{r:.9g}" for r in result])
    if bundled:
        quoted_limits(rows)
    print("Move: weaker L2 dual bounds, free / fixed / complex (in %)")
    for key, sp in SPEEDS.items():
        m, v = problem(k, DEGREES, b, MOVE, sp)
        row = []
        for ch in ("free", "fixed", "complex"):
            aa, ww = (observe(ch, DEGREES, o) for o in (m, v))
            row.append(float(energy_bound(aa, ww, len(sp) * 4)))
        print(key, *row)


def radial_replay(k, b):
    print(
        "\nIndependent per-degree solution and held-out potential (-P/g* in equivalent mm)"
    )
    kg = radial(Earth(10, channel="potential"), HEIGHTS, max(DEGREES))
    for key, d in (("move", MOVE), ("flip", FLIP)):
        x, c, r = solve(k, DEGREES, d)
        print(
            key,
            "max cond, mismatch, Vs/Vb upper:",
            c,
            r,
            speed_bounds(b, x).max(axis=1),
        )
        for name, chan in (("radial", k), ("potential", kg)):
            initial, final = replay(chan, b, DEGREES, d, x)
            print(
                "   ",
                name,
                "rms before/after and upper after:",
                global_rms(initial),
                global_rms(final),
                bound(final),
            )
            if name == "radial":
                assert bound(final) < 1.0e-11
            else:
                assert global_rms(final) > 1.0e-6


def mesh_checks(b, cert):
    print("\nFixed 10 km maps transferred without refitting.")
    print(
        "step, U V k, rms move, residual joint complex, residual Vs fixed phase, residual flip joint complex"
    )
    for step in (40, 20, 10, 5, 2.5):
        e = Earth(step)
        k = radial(e, HEIGHTS, max(DEGREES))
        err = []
        for name, sp, d, ch in (
            ("move", "both", MOVE, "complex"),
            ("move", "shear", MOVE, "fixed"),
            ("flip", "both", FLIP, "complex"),
        ):
            m, w = problem(k, DEGREES, b, d, SPEEDS[sp])
            x = np.array(cert[f"{name}-{sp}-{ch}"]["x"]).ravel()
            err.append(np.linalg.norm(observe(ch, DEGREES, m @ x - w)) / ROOT)
        print(
            step,
            *e.love,
            np.linalg.norm(problem(k, DEGREES, b, MOVE, BOTH)[1]) / ROOT,
            *err,
        )


def fallback(k, raw, d):
    """A phase-only feasible map vs a full-complex lower bound, Vs only.
    This comparison needs no saved LP results or specific site coordinates.
    """
    _, bs = templates(raw, d)
    b = bs[2]
    g = fields(k, b, d)
    upper, lower = separation(k, b, d)
    z, c, _ = solve(k, d, MOVE)
    return [
        global_rms(0.8 * (g[200] - g[191])),
        weights(g)[0],
        weights(fields(k, b, d, "moduli"))[0],
        upper,
        lower,
        float(np.max(speed_bounds(b, z))),
        c,
    ]


def sensitivity(path, k, raw):
    print("\nRecompute for changed masks and harmonic bands. No LP optimization.")
    print(
        "case, rms move, w100, w100 fixed moduli, Vs fixed-phase upper, Vs complex lower, joint complex upper, max cond"
    )
    for key, opt in (
        ("default", {}),
        ("grid1024", {"n": 1024}),
        ("grid256", {"n": 256}),
        ("h50", {"h": 50}),
        ("h200", {"h": 200}),
        ("cut0.5", {"cut": -0.5}),
        ("cut0.8", {"cut": -0.8}),
        ("split90", {"east": 90}),
        ("split130", {"east": 130}),
    ):
        changed = footprints(path, **opt)[0] if opt else raw
        print(key, *[f"{q:.8g}" for q in fallback(k, changed, DEGREES)])
    for key, d in (
        ("s2", (2,)),
        ("s2and4", (2, 4)),
        ("even", (2, 4, 6)),
        ("s2to8", tuple(range(2, 9))),
    ):
        print(key, *[f"{q:.8g}" for q in fallback(k, raw, d)])


def layer_variants(k, b):
    print(
        "\nMove with varying speed layers. Fixed gauge phase and complex: rank and unconstrained minimum rms"
    )
    for tops in (
        (891,),
        (350, 891),
        (100, 350, 891),
        (100, 350, 680, 891),
        (100, 200, 350, 500, 680, 891),
    ):
        for speeds in (("Vs",), BOTH):
            a, w = problem(k, DEGREES, b, MOVE, speeds, tops)
            stats = []
            for ch in ("fixed", "complex"):
                m, v = (observe(ch, DEGREES, q) for q in (a, w))
                x, _, rank, _ = np.linalg.lstsq(m, v, rcond=1e-12)
                stats.extend([int(rank), float(np.linalg.norm(m @ x - v) / ROOT)])
            print(tops, speeds, *stats)


def alternative_q(b, cert):
    print(
        "\nKjartansson fixed-Q extrapolation stress test, all speed perturbations real."
    )
    e = Earth(10, model=dissipative, extra=(6291,))
    k = radial(e, HEIGHTS, 6)
    print("U,V,k", e.love)
    print(
        "case, rank, condition, transferred rms, refitted rms, L2 lower and constructed upper (%)"
    )
    for name, sp, ch in CASES:
        key = f"{name}-{sp}-{ch}"
        d = MOVE if name == "move" else FLIP
        m, w = problem(k, DEGREES, b, d, SPEEDS[sp])
        a, v = [observe(ch, DEGREES, q) for q in (m, w)]
        x0 = np.asarray(cert[key]["x"]).ravel()
        x, _, rank, sv = np.linalg.lstsq(a, v, rcond=1.0e-12)
        nmaps = 4 * len(SPEEDS[sp])
        left = np.linalg.norm(a @ x - v) / ROOT
        assert left < 1e-9
        lower = energy_bound(a, v, nmaps)
        upper = max(upper_bound(DEGREES, x.reshape(-1, nmaps), 140)[1])
        print(
            key,
            rank,
            sv[0] / sv[rank - 1],
            np.linalg.norm(a @ x0 - v) / ROOT,
            left,
            lower,
            upper,
        )


def depth_windows(k, bs):
    print("\nGlobal projection coefficients 100/H, for H=350 391 667 891 km")
    for name, b in zip(("Africa", "Pacific", "joint"), bs, strict=True):
        for mode in ("rho", "moduli"):
            g = fields(k, b, mode=mode)
            for channel in ("complex", "fixed", "free"):
                spectra = {h: observe(channel, DEGREES, stack(v)) for h, v in g.items()}
                print(
                    name,
                    mode,
                    channel,
                    *[
                        spectra[100] @ spectra[h] / (spectra[h] @ spectra[h])
                        for h in (350, 391, 667, 891)
                    ],
                )
            if mode == "rho":
                print(
                    "fixed in-phase rms flip/move, mm",
                    name,
                    *[
                        np.linalg.norm(observe("fixed", DEGREES, stack(t))) / ROOT
                        for t in (0.8 * g[100], 0.8 * (g[200] - g[191]))
                    ],
                )
                print(
                    "Vs-only phase upper and complex lower (%)",
                    name,
                    *separation(k, b, DEGREES),
                )


def separation(k, b, d):
    a, w = problem(k, d, b, MOVE, ("Vs",))
    fixed, rhs = (observe("fixed", d, y) for y in (a, w))
    x = np.linalg.lstsq(fixed, rhs, rcond=1e-12)[0]
    assert np.linalg.norm(fixed @ x - rhs) / ROOT < 1.0e-9
    return max(upper_bound(d, x.reshape(-1, 4), 140)[1]), energy_bound(a, w, 4)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "folder", type=Path, help="directory with inputs verified by inputs.py"
    )
    cli.add_argument(
        "--cert", type=Path, default=Path(__file__).with_name("witness.json")
    )
    cli.add_argument(
        "--kernels", type=Path, help="create a new CSV with cumulative signed kernels"
    )
    args = cli.parse_args()
    check_inputs(args.folder)
    path = args.folder / "S40RTS.dat"
    raw, stats = footprints(path)
    mean, bs = templates(raw, DEGREES)
    e = Earth(10)
    k = radial(e, HEIGHTS, 8)
    if args.kernels:
        with args.kernels.open("x", encoding="ascii", newline="") as f:
            table = csv.writer(f, lineterminator="\n")
            table.writerow(
                ["s", "l", "height_km", "rho_explicit", "mu", "kappa", "static_gravity"]
            )
            for key, value in sorted(k.items()):
                table.writerow([*key, *value])
    cert = json.loads(args.cert.read_text(encoding="ascii"))
    print("Volume-only finite-dimensional pairing. No physical inference.")
    print("Earth g(surface)/g*, U V k", e.mass, e.love)
    print(
        "Scaled h at g_s, percent difference from g* scaling",
        e.mass * e.love[0],
        100 * (e.mass - 1),
    )
    print("S40RTS Africa,Pacific (area fraction, mean dVs%):", stats)
    print("mask means before normalization")
    print(mean)
    summaries(k, bs)
    depth_windows(k, bs)
    bounds_table(
        k, bs[2], cert, args.cert.samefile(Path(__file__).with_name("witness.json"))
    )
    radial_replay(k, bs[2])
    analysis(args.folder, k, bs, cert)
    mesh_checks(bs[2], cert)
    sensitivity(path, k, raw)
    layer_variants(k, bs[2])
    alternative_q(bs[2], cert)
    print("\nAll witness checks passed.")


if __name__ == "__main__":
    main()
