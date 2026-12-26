"""Optional: regenerate the primal maps and dual witnesses in a NEW file.
Only the bounds.py checks are needed to verify a saved certificate.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
"""

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
from bounds import (
    CASES,
    CONTRASTS,
    DEGREES,
    HEIGHTS,
    SPEEDS,
    harmonics,
    observe,
    problem,
    verify,
)
from compensate import TOPS
from earth import Earth, radial
from harmonics import footprints, templates
from inputs import check_inputs
from scipy.optimize import OptimizeWarning, linprog
from scipy.sparse import csr_matrix, hstack, vstack


def seed_points():
    k = np.arange(75)
    return np.column_stack(
        (np.arccos(1 - (2 * k + 1) / len(k)), k * np.pi * (np.sqrt(5) - 1))
    )


def search_points(n):
    th, ph = np.meshgrid(
        (np.arange(n) + 0.5) * np.pi / n, np.arange(2 * n) * np.pi / n, indexing="ij"
    )
    return np.column_stack((th.ravel(), ph.ravel()))


def constraints(selected, evals):
    """Sparse rows for both signs at each active position, one map at a time."""
    blocks = []
    for j, sites in enumerate(selected):
        vals = evals[sorted(sites)]
        block = np.zeros((len(vals), evals.shape[1] * len(selected)))
        block[:, j :: len(selected)] = vals
        blocks.append(csr_matrix(block))
    t = vstack(blocks)
    return hstack((vstack([t, -t]), -np.ones((2 * t.shape[0], 1)))).tocsr()


def add_peaks(amps, n, selected, seed_count, limit):
    for j, sites in enumerate(selected):
        z = amps[:, j].reshape(n, 2 * n)
        peak = z > limit
        for axis in (0, 1):
            for direction in (-1, 1):
                peak &= z >= np.roll(z, direction, axis)
        loc = np.flatnonzero(peak)
        sites.update(seed_count + int(k) for k in loc[np.argsort(-amps[loc, j])[:16]])
        sites.add(seed_count + int(np.argmax(amps[:, j])))


def optimize(kernel, b, case, n=96, steps=17):
    contrast, speed, ch = case
    sp = SPEEDS[speed]
    pair = problem(kernel, DEGREES, b, CONTRASTS[contrast], sp)
    a, w = (observe(ch, DEGREES, q) for q in pair)
    nj = len(sp) * len(TOPS)
    x0 = np.linalg.lstsq(a, w, rcond=1.0e-12)[0]
    sc = 1 / np.linalg.norm(x0)
    normw = np.linalg.norm(w)
    g = a / (normw * sc)
    # Condition the equalities and remove redundant rows. Verification uses
    # the original map, not this rank decision.
    u, sv, _ = np.linalg.svd(g, full_matrices=False)
    keep = sv > sv[0] * 1.0e-12
    R = (u[:, keep] / sv[keep]).T
    eq = np.column_stack((R @ g, np.zeros(keep.sum())))
    target = R @ (w / normw)
    initial = seed_points()
    points = np.concatenate((initial, search_points(n)))
    evals = harmonics(DEGREES, *points.T)
    selected = [set(range(len(initial))) for _ in range(nj)]
    c = np.r_[np.zeros(len(x0)), 1.0]
    best = None
    for _ in range(steps):
        mat = constraints(selected, evals)
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message="Unrecognized options detected:.*threads.*",
                category=OptimizeWarning,
            )
            res = linprog(
                c,
                A_ub=mat,
                b_ub=np.zeros(mat.shape[0]),
                A_eq=eq,
                b_eq=target,
                bounds=(None, None),
                method="highs-ds",
                options={
                    "threads": 1,
                    "parallel": False,
                    "primal_feasibility_tolerance": 3.0e-9,
                    "dual_feasibility_tolerance": 3.0e-9,
                },
            )
        if not res.success:
            raise RuntimeError(res.message)
        x = res.x[:-1] / sc
        x += np.linalg.lstsq(a, w - a @ x, rcond=1.0e-12)[0]
        x = x.reshape(-1, nj)
        y = R.T @ res.eqlin.marginals / (normw * sc)
        pos, neg = np.split(-res.ineqlin.marginals, 2)
        mults = iter(pos - neg)
        alpha = []
        for sites in selected:
            triples = []
            for idx in sorted(sites):
                val = next(mults)
                if val:
                    triples.append([*points[idx], val])
            alpha.append(triples)
        amps = abs(evals[len(initial) :] @ x)
        ratio = np.max(amps) / (res.fun / sc)
        if best is None or ratio < best[0]:
            best = ratio, {"x": x.tolist(), "y": y.tolist(), "alpha": alpha}
        if ratio < 1.006:
            break
        add_peaks(amps, n, selected, len(initial), res.fun / sc)
    return best[1]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("out", type=Path, help="new .json file")
    args = cli.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    check_inputs(args.folder)
    k = radial(Earth(10), HEIGHTS, max(DEGREES))
    raw, _ = footprints(args.folder / "S40RTS.dat")
    template = templates(raw, DEGREES)[1][2]
    certs = {
        "goals": {
            tag: problem(k, DEGREES, template, delta, SPEEDS["both"])[1].tolist()
            for tag, delta in CONTRASTS.items()
        }
    }
    for case in CASES:
        print("Solving", case, flush=True)
        v = optimize(k, template, case)
        print("Verified", np.array(verify(k, template, case, v)), flush=True)
        certs["-".join(case)] = v
    with args.out.open("x", encoding="ascii") as file:
        json.dump(certs, file, allow_nan=False, separators=(",", ":"))
        file.write("\n")
