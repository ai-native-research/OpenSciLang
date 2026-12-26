"""Free-mode predictions for the two profiles of each tidal example.

Same gravitational constant, PREM formulae, no ocean or dispersion,
fixed wave speeds. The calculation uses the author's earlier mode code,
not the quoted table of Stoneley weights. See README.md for limitations.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import sys
import tempfile
from copy import copy
from itertools import pairwise
from pathlib import Path

import numpy as np
from difference import CASES, EXAMPLES, earth

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stoneley-depth"))
import modes

# Numerical centres for the no-ocean elastic run. Not observations.
CENTRES = dict(
    zip(modes.SEEDS, [2360, 2568, 2781, 2994, 3263, 3461, 3674, 5421, 5643], strict=True)
)
modes.G4 = 4 * np.pi * earth.G * 1000 * modes.TIME**2


def mesh(w):
    # Four ordinates suffice to reproduce cubic polynomials by not-a-knot splines.
    # The two columns for dissipation are dummy entries, both 1/Q are set to zero.
    table = []
    low = 0
    for high, d, p, s in earth.PREM:
        for x in np.linspace(low, high, 4):
            rho, vp, vs = [np.polynomial.polynomial.polyval(x / earth.R, v) for v in (d, p, s)]
            table.append([x, 0, rho, vp, vp, vs, vs, 1, 0, 1])
        low = high
    extra = earth.C + np.unique(np.concatenate([[-400, 400]] + [q[0] for q in CASES.values()]))
    with tempfile.TemporaryDirectory() as d:
        np.savetxt(Path(d, "PREM_1s.csv"), np.array(table)[::-1], delimiter=",")
        t = modes.mesh(d, w, extra=extra)
    t.qk[:] = t.qm[:] = 0
    h = t.r * earth.R - earth.C
    den, _, _, g, _ = earth.prem(t.r)
    assert np.max(abs(t.rho - den * earth.D0 / 1000)) < 1e-11
    assert np.max(abs(t.g / g - earth.g0 * modes.TIME**2 / (earth.R * 1000))) < 1e-10
    return t, h


def shifted(t, q):
    new = copy(t)
    new.rho = t.rho * (1 + q)
    new.g = modes.G4 * new.prim(new.rho * t.r**2) / t.r**2
    return new


def scalar(t, b, a, c):
    return np.sum(t.w * t.r**2 * t.rho * (a.U * c.U + b * a.V * c.V))


def solve(t, h, key, freq, reference=None):
    sol = modes.mode(t, key, freq)
    z = t.w * t.r**2 * t.rho * (sol.U**2 + sol.b * sol.V**2)
    loc = z[abs(h) < 400].sum()
    assert abs(z.sum() - 1) < 1e-8 and sol.res < 2e-7 and sol.gap > 15
    if reference is None:
        assert abs(sol.f - freq) < 1
        overlap = 1
    else:
        overlap = abs(scalar(t, sol.b, sol, reference)) / np.sqrt(
            scalar(t, sol.b, reference, reference)
        )
        assert overlap > 0.98
    assert loc > 0.4
    return sol, loc, overlap


def run(w):
    t, h = mesh(w)
    examples = {}
    for top, row in EXAMPLES.items():
        q = np.zeros_like(h)
        for (a, b), v in zip(pairwise(CASES[top][0]), row, strict=True):
            q[(h > a) & (h < b)] = v / 100
        examples[top] = q
    out = []
    print(
        "width",
        w,
        "mode, frequency, gap estimate, local energy, w(100,200), min overlap, then first/recomputed differences by top",
    )
    for key, centre in CENTRES.items():
        sol, loc, _ = solve(t, h, key, centre)
        ker = modes.kernels(sol, s=0)[0][2] * modes.R * t.w

        def integral(z, ker=ker):
            return ker[(h > 0) & (h < z)].sum()

        weights = [integral(j) / integral(391) for j in (100, 200)]
        if key in ("2S25", "3S26"):
            other = modes.mode(t, key, 5454 if key == "2S25" else 5612)
            energy = t.w * t.r**2 * t.rho * (other.U**2 + other.b * other.V**2)
            local = energy[abs(h) < 400].sum() / energy.sum()
            print("neighbour", key, f"{other.f:.6f}", f"{local:.6f}", flush=True)
            assert local < 0.15
        diff = []
        corr = []
        for q in examples.values():
            plus, _, s1 = solve(shifted(t, q), h, key, sol.f, sol)
            minus, _, s2 = solve(shifted(t, -q), h, key, sol.f, sol)
            corr.extend((s1, s2))
            diff.extend((2 * ker @ q, plus.f - minus.f))
        print(
            key,
            *[f"{v:.9f}" for v in [sol.f, sol.gap, loc, *weights, min(corr), *diff]],
            flush=True,
        )
        out.append([sol.f, *weights, *diff])
    return np.array(out)


if __name__ == "__main__":
    base = run(90)
    middle = run(45)
    fine = run(22.5)
    for coarse in (base, middle):
        print("max differences", np.max(abs(coarse - fine), axis=0))
    assert np.max(abs(middle - fine)) < 1e-5
