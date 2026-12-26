"""Subtract the predicted singular layers and reproduce the surface mimic.

Rounded constants from pair.py, evaluated before the P2 solves.
No tuning at any grid point. See convergence.md for all formulas.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import contextlib
import io

import numpy as np
import slip_test as fem

RATIO = 1.225739627392825291239
# Inner, then outer: scaled peak, geometric ratio and gamma.
PROFILES = [
    (1.8262756077353682e-6, -0.2680023250202693, 21840.12163352175),
    (0.006068682800780499, -0.26866153232348063, 1631.9587528417414),
]


def diagnostics(nodes, ids, a, b, n, free, tied):
    # Assemble analytic profiles at four quadrature points per element.
    # Integrate the projected linear polynomial from smaller to larger r.
    h = (nodes[b] - nodes[a]) / (b - a)
    t, wt = np.polynomial.legendre.leggauss(4)
    wt /= 2
    y = (1 + t) / 2
    r = nodes[a:b, None] + h * y
    zv, dz, zu = np.zeros((3, b - a, 4))
    jumps = []
    for i, (peak, ratio, gamma) in enumerate(PROFILES):
        tau = 15 / (4 * (gamma - 6))
        x = nodes[(a, b)[i]]
        left, right = (1, ratio) if i == 0 else (ratio, 1)
        k = np.arange(b - a)[:: 1 - 2 * i]
        values = peak * ratio**k
        chord = (1 - y) * left + y * right
        curve = 4 * tau * (1 + ratio)
        zv += (values / h)[:, None] * (chord + curve * y * (1 - y))
        constant = curve / 6  # P1 projection of curve*y*(1-y)
        slope = 6 / x * values
        dz += (slope / h)[:, None] * (chord + constant)
        avg = (left + right) / 2 + constant
        shift = np.r_[0, np.cumsum(slope[:-1])] * avg
        zu += shift[:, None] + slope[:, None] * y * ((left + chord) / 2 + constant)
        jumps.append(6 / x * avg * peak / (1 - ratio))
    shape = np.array([t * (t - 1) / 2, 1 - t * t, t * (1 + t) / 2])
    gradient = np.array([t - 0.5, -2 * t, t + 0.5]) * 2 / h

    def measure(vec, subtract=False):
        u, v, _ = vec[ids[a:b]].reshape(b - a, 3, 3).transpose(1, 0, 2)
        du = u @ gradient
        u, v = u @ shape, v @ shape
        if subtract:
            u, v, du = u - zu, v - zv, du - dz
        l2 = h * (r**2 * (u**2 + 6 * v**2) @ wt)
        div2 = h * ((r * du + 2 * u - 6 * v) ** 2 @ wt)
        return np.sqrt((l2 + div2).sum()), np.sqrt(l2.sum()), l2[-4:].sum() / l2.sum()

    norm, l2, share = measure(free)
    remainder, _, _ = measure(free, True)
    bounded, _, _ = measure(tied)
    width = int(np.ceil(-np.log(h)))
    # Neither sample interval contains elements on the solid side.
    inner = free[2 * (a + width)] - free[2 * a]
    outer = free[2 * b] - free[2 * (b - width)]

    def local(j, direction, i):
        factor = 1 - PROFILES[i][1]
        k = j + direction * np.arange(4)
        u0, u1, u2, u3 = free[2 * k]
        return direction * (u1 - u0) / factor, direction * (-u0 + 3 * u1 - 3 * u2 + u3) / factor**3

    gap = tied[n - 1] - free[n - 1]
    return [
        h * fem.R,
        free[n - 1],
        tied[n - 1],
        gap,
        norm,
        bounded,
        remainder,
        np.sqrt(h) * l2,
        share,
        width,
        inner,
        outer,
        *jumps,
        *local(a, 1, 0),
        *local(b, -1, 1),
    ]


def main():
    data = []

    def save(*args):
        data.append(diagnostics(*args))

    print("xi", RATIO)
    print(
        "h_km free_surface tied_surface gap free_Hdiv tied_Hdiv remainder_Hdiv "
        "free_scaled_L2 share4 width inner outer inner_limit outer_limit local1_inner local3_inner local1_outer local3_outer"
    )
    for step in (10, 5, 2.5, 1.25, 0.625, 0.3125, 0.15625):
        with contextlib.redirect_stdout(io.StringIO()):
            fem.solve(step, end_tests=True, match=(RATIO, save))
        print(" ".join(f"{x:.11g}" for x in data[-1]))
    d = np.array(data)
    assert np.max(np.abs(d[-3:, 3])) < 2e-10
    assert d[-1, 4] > 5 * d[0, 4] and d[:, 5].max() < 0.002
    assert d[:, 6].max() < 0.03 and abs(d[-1, 7] - 0.004369317259) < 1e-7
    assert abs(d[-1, 8] - 0.999972846746) < 1e-4
    assert np.max(abs(d[-1, 15::2] / d[-1, 12:14] - 1)) < 0.05


if __name__ == "__main__":
    main()
