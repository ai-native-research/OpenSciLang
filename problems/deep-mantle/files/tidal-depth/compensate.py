"""Construct and replay velocity perturbations without fitting any observations.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See README.md for conventions.
"""

import numpy as np
from earth import outputs
from harmonics import WEIGHTS, project

TOPS = (100, 350, 680, 891)
MOVE = {200: 0.8, 191: -0.8}
FLIP = {100: 0.8}
BOTH = ("Vs", "Vb")


def system(kernel, s, density, speeds=BOTH, mode="rho", tops=TOPS):
    """One row per retained output degree. No angular factor or units here."""

    def cumulative(h, key):
        return np.array([kernel[s, l, h] @ WEIGHTS[key] for l in outputs(s)])

    def layers(key):
        return np.diff(
            np.stack([cumulative(h, key) for h in tops], axis=1), axis=1, prepend=0
        )

    rhs = sum(value * cumulative(h, mode) for h, value in density.items())
    return np.column_stack([layers(k) for k in speeds]), rhs


def solve(kernel, degrees, density, speeds=BOTH, mode="rho"):
    """Minimum coefficient norm in each degree, not minimum peak velocity."""
    coeff = {}
    conditions = []
    residuals = []
    for s in degrees:
        mat, rhs = system(kernel, s, density, speeds, mode)
        x, _, rank, sv = np.linalg.lstsq(mat, -rhs, rcond=None)
        if rank != len(rhs):
            raise ValueError(f"rank loss at degree {s}")
        conditions.append(sv[0] / sv[-1])
        residuals.append(np.max(abs(mat @ x + rhs)))
        coeff[s] = x.reshape(len(speeds), len(TOPS))
    return coeff, max(conditions), max(residuals)


def speed_bounds(b, coeff):
    """Global pointwise upper bound per speed and layer, in percentage points."""
    return sum(
        np.sqrt(
            (2 * s + 1) / (4 * np.pi) * sum(abs(b[s, t]) ** 2 for t in range(-s, s + 1))
        )
        * abs(v)
        for s, v in coeff.items()
    )


def replay(kernel, b, degrees, density, coeff, speeds=BOTH, mode="rho"):
    """Synthesize every layer again, possibly on a new mesh or in a new channel."""
    initial = sum(
        value * project(kernel, b, h, degrees, mode) for h, value in density.items()
    )
    result = initial.copy()
    for j, key in enumerate(speeds):
        bottom = 0
        for k, top in enumerate(TOPS):
            factors = {s: coeff[s][j, k] for s in degrees}
            result += project(kernel, b, top, degrees, key, factors)
            if bottom:
                result -= project(kernel, b, bottom, degrees, key, factors)
            bottom = top
    return initial, result
