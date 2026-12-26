"""Direct changes in the forward solution and a second discretization.

No derivatives of the forward code, or stored reference tables needed.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from itertools import pairwise

import numpy as np
from flint import arb
from kernel import Transfer, integrate
from twins import CASES

# isort: split
# Import after kernel sets the path to the other record.
import earth

BANDS = [
    (0, 100),
    (0, 200),
    (0, 391),
    (0, 667),
    (100, 200),
    (149, 151),
    (191, 200),
    (391, 667),
    (667, 1050),
    (740, 741),
]

# Rounded percentages. Used only as a numerical test of the examples.
EXAMPLES = {
    391: [
        0.075,
        -0.574528766060154,
        0.574159686587010,
        -0.183744675824206,
        0.090954213647026,
        -0.031275,
    ],
    667: [0.2, -0.596443728189863, 0.594431771775963, -0.578923425533132, 0.582976677502747, -0.59],
    1050: [0.6, -0.599180240739605, 0.599342455282013, -0.598527991716450, 0.580330443050738],
}


def direct(tm, panels, fixed):
    steps = [arb(1) / 10**k for k in [2, 3, 4, 6]]
    ids = (5, 6) if fixed else (0, 1)
    errors = []
    print("fixed", "moduli" if fixed else "speeds")
    print("layer limits, h and k derivatives, errors at four log steps (h then k)")
    for a, b in BANDS:
        heights = [0, a, b] if a else [0, b]
        target = integrate(panels, a, b)
        desired = [target[i] for i in ids]

        def change(q, a=a, heights=heights):
            factors = ([1] if a else []) + [q.exp()]
            return tm.solve(heights, factors, fixed, False)[0][:2]

        residual = []
        for h in steps:
            v = change(h)
            w = change(-h)
            dif = [(x - y) / (2 * h) - z for x, y, z in zip(v, w, desired, strict=True)]
            assert all(x.rad() < arb("1e-28") for x in dif)
            residual.append(dif)
        print(
            a,
            b,
            *[f"{float(t):.12g}" for t in desired],
            *[f"{float(v):+.5e}" for col in zip(*residual, strict=True) for v in col],
        )
        assert all(abs(q) < arb("1e-12") for q in residual[-1])
        errors.append(np.array([[float(abs(x).abs_upper()) for x in row] for row in residual]))
    print("max |difference| h,k", np.max(errors, axis=0))


def perturbed(edges, x):
    # Independent mass integral through the affected part of the lower mantle.
    def model(r):
        density, mu, bulk, g, mass = earth.prem(r)

        def primitive(x):
            return (3000 / earth.D0) * sum(
                c * x ** (j + 3) / (j + 3) for j, c in enumerate(earth.LM)
            )

        scale = np.ones_like(r)
        for (a, b), q in zip(pairwise(edges), x, strict=True):
            l, h = (earth.C + a) / earth.R, (earth.C + b) / earth.R
            scale[(r > l) & (r < h)] += q
            g += q * (primitive(np.clip(r, l, h)) - primitive(l)) / r**2
            mass += q * (primitive(h) - primitive(l))
        return density * scale, mu * scale, bulk * scale, g, mass

    return model


def fem(step, y, p):
    knots = earth.C + np.unique(np.array(BANDS))
    for channel, j in [("radial", 0), ("potential", 1)]:
        e = earth.Earth(step, extra=knots, channel=channel)
        assert abs(e.mass * e.love[0] - float(y[0])) < 1e-7 and abs(e.love[2] - float(y[1])) < 1e-7
        mult = e.mass if j == 0 else 1
        kernels = e.kernels(2, 0)
        worst = []
        for a, b in BANDS:
            mask = (e.H > a) & (e.H < b)
            dg = 3 * (e.w * e.r**2 * e.rho)[mask].sum()
            grav = earth.gravity_term(e, 2, 0, mask).sum()
            row = kernels[:, mask].sum(1)
            den = mult * (row[0] + grav) + (e.love[0] * dg if j == 0 else 0)
            full = den + mult * sum(row[1:])
            target = integrate(p, a, b)
            worst.append([abs(full - float(target[j])), abs(den - float(target[j + 5]))])
        error = np.max(worst, axis=0)
        print("P2", step, channel, "max |difference| fixed speeds, fixed moduli", error)
        assert np.max(error) < 2e-7
    for case, example in EXAMPLES.items():
        edges = CASES[case][0]

        def run(sign, edges=edges, example=example):
            model = perturbed(edges, sign * np.array(example) / 100)
            q = earth.Earth(step, model=model, extra=earth.C + np.array(edges))
            return np.array([q.mass * q.love[0], q.love[2], q.mass, 3 * q.w @ (q.r**4 * q.rho)])

        left, right = run(1), run(-1)
        print("P2", step, case, "h+, k+", left[:2], "differences h,k,m,I", left - right, flush=True)
        assert np.max(abs(left - right)) < 1e-7


if __name__ == "__main__":
    np.set_printoptions(precision=12)
    tm = Transfer()
    y, p = tm.solve()
    for step in [16, 8, 4]:
        fem(step, y, p)
    for fixed in (False, True):
        direct(tm, p, fixed)
