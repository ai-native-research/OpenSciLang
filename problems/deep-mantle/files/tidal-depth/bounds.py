"""Global minimax tests for the M2 displacement. No station data in this module.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See conditional.md for the proof.

Matrices are in mm per percentage point, using the unaveraged spherical L2
norm. For a global rms divide by ROOT. Each velocity map is expanded in
orthonormal REAL harmonics. Complex OUTPUT spectra are stacked Re then Im.
"""

from functools import lru_cache

import numpy as np
from compensate import BOTH, FLIP, MOVE, TOPS, system
from earth import outputs
from harmonics import SCALE, gaunt, project
from scipy.special import roots_legendre
from scipy.special import sph_harm_y as Y

ROOT = np.sqrt(4 * np.pi)
TOL = 1.0e-9  # mm. A numerical reproducibility target, not a physical noise floor.
DEGREES = tuple(range(2, 7))
HEIGHTS = (100, 191, 200, 350, 391, 500, 667, 680, 700, 891)
CONTRASTS = {"move": MOVE, "flip": FLIP}
SPEEDS = {"both": BOTH, "shear": ("Vs",), "bulk": ("Vb",)}
# For joint speeds: in-phase allowing translations, or the whole phasor.
# Hold the degree-1 component fixed in the additional in-phase Vs-only upper test.
CASES = [(d, "both", ch) for d in CONTRASTS for ch in ("free", "complex")] + [
    ("move", "shear", ch) for ch in ("free", "fixed", "complex")
]


def basis(degrees):
    """(s, coefficients in complex basis), in m=0,cos1,sin1,... order."""
    for s in degrees:
        yield s, {0: 1}
        for t in range(1, s + 1):
            for v in [1.0, -1j]:
                yield s, {t: v / np.sqrt(2), -t: (-1) ** t * v.conjugate() / np.sqrt(2)}


def harmonics(degrees, theta, phi):
    """Point evaluation of all real velocity basis functions."""
    cols = []
    for s, p in basis(degrees):
        t = next(iter(p))
        cols.append((2 if t else 1) * (p[t] * Y(s, t, theta, phi)).real)
    return np.column_stack(cols)


def stack(z):
    return np.r_[z.real.ravel(), z.imag.ravel()]


def spectrum(z, degrees):
    n = max(degrees) + 3
    v = z.reshape(2, n, 2 * n - 1)
    return v[0] + 1j * v[1]


def matrix(kernel, degrees, speeds, tops=TOPS):
    """All velocity maps independent. Layers vary fastest, then speed, then harmonic."""
    size = max(degrees) + 2
    rows = []
    radial = {s: system(kernel, s, MOVE, speeds, tops=tops)[0] for s in degrees}
    for s, terms in basis(degrees):
        v = np.zeros((len(speeds) * len(tops), size + 1, 2 * size + 1), complex)
        for j, l in enumerate(outputs(s)):
            for t, val in terms.items():
                if abs(t + 2) <= l:
                    v[:, l, t + 2] += val * radial[s][j] * gaunt(s, t, l) * SCALE
        rows.extend(stack(a) for a in v)
    return np.array(rows).T


def problem(kernel, degrees, b, density, speeds, tops=TOPS):
    goal = -sum(value * project(kernel, b, h, degrees) for h, value in density.items())
    return matrix(kernel, degrees, speeds, tops), stack(goal)


@lru_cache(None)
def in_phase(degrees, free, extra=0):
    """Exact squared-norm grid (see conditional.md) including arbitrary degree-1 shifts."""
    size = max(degrees) + 2
    n = size + 2 + extra
    x, w = roots_legendre(n)
    lon = np.arange(2 * n + 1) * 2 * np.pi / (2 * n + 1)
    th, lam = np.meshgrid(np.arccos(x), lon, indexing="ij")
    z = np.zeros((th.size, size + 1, 2 * size + 1), complex)
    for l in range(size + 1):
        for m in range(-l, l + 1):
            z[:, l, m] = (Y(l, m, th, lam) * np.exp(-2j * lam)).ravel()
    p = np.column_stack((z.real.reshape(th.size, -1), -z.imag.reshape(th.size, -1)))
    p *= np.sqrt(np.repeat(w, len(lon)) * 2 * np.pi / len(lon))[:, None]
    if free:
        one = np.array([2 * size + 1, 2 * size + 2, 4 * size + 1])
        nuisance = p[:, np.r_[one, one + p.shape[1] // 2]]
        q, _ = np.linalg.qr(nuisance, mode="reduced")
        p -= q @ (q.T @ p)
    return p


def observe(channel, degrees, m, extra=0):
    if channel == "complex":
        return m
    if channel not in ("fixed", "free"):
        raise ValueError(channel)
    return in_phase(degrees, channel == "free", extra) @ m


def upper_bound(degrees, x, n=360):
    """Continuous sphere enclosure from samples and an analytic second derivative bound.
    x has one row per real harmonic and one column per speed-layer pair.
    """
    rows = np.arange(n)
    th = (rows + 0.5) * np.pi / n
    # Longitude FFT of each real map. Velocity degree is small, so using
    # this for the dense check is faster than a point-by-point evaluation.
    grid = np.zeros((x.shape[1], n, n + 1), complex)
    for (s, p), v in zip(basis(degrees), x, strict=True):
        t = next(iter(p))
        grid[:, :, t] += v[:, None] * p[t] * Y(s, t, th, 0)
    val = abs(np.fft.irfft(grid, n=2 * n, axis=-1, norm="forward")).max(axis=(1, 2))
    curvature = np.zeros(x.shape[1])
    i = 0
    for s in degrees:
        j = i + 2 * s + 1
        curvature += s * s * np.sqrt(2 * s + 1) / ROOT * np.linalg.norm(x[i:j], axis=0)
        i = j
    # Every point is within pi/n by first walking along a parallel, then a meridian.
    return val, val + 0.5 * (np.pi / n) ** 2 * curvature


def lower_bound(degrees, a, w, nmaps, y, samples, tol=TOL):
    """Recheck the dual inequality even if its multipliers are approximate.
    For Ax=w, use A^T y = T^T alpha + e. Then
    y.w <= cap * (sum |alpha| + sqrt(4pi) sum_j ||e_j||).
    A residual of global rms <= tol adds sqrt(4pi) tol ||y||.
    """
    err = (a.T @ y).reshape(-1, nmaps).copy()
    den = 0.0
    for j, pts in enumerate(samples):
        if len(pts):
            theta, phi, alpha = np.asarray(pts).T
            err[:, j] -= harmonics(degrees, theta, phi).T @ alpha
            den += np.abs(alpha).sum()
    den += ROOT * np.linalg.norm(err, axis=0).sum()
    gain = ROOT * np.linalg.norm(y)
    return (y @ w - tol * gain) / den, max(0.0, (y @ w - 0.05 * den) / gain)


def energy_bound(a, w, nmaps):
    """Simpler L2-only dual witness for any number of independent maps."""
    x = np.linalg.lstsq(a, w, rcond=1.0e-12)[0]
    y = np.linalg.lstsq(a.T, x, rcond=1.0e-12)[0]
    return lower_bound((), a, w, nmaps, y, [])[0]


def verify(kernel, b, case, cert, degrees=DEGREES, goals=None):
    contrast, speed, ch = case
    speeds = SPEEDS[speed]
    if b is None:
        full = matrix(kernel, degrees, speeds)
        target = np.asarray(goals[contrast])
    else:
        full, target = problem(kernel, degrees, b, CONTRASTS[contrast], speeds)
        if goals is not None:
            np.testing.assert_allclose(target, goals[contrast], atol=1.0e-10, rtol=0.0)
    a, w = (observe(ch, degrees, q) for q in (full, target))
    nj = len(speeds) * len(TOPS)
    x = np.array(cert["x"])
    assert x.shape == (sum(2 * s + 1 for s in degrees), nj)
    y = np.array(cert["y"])
    assert len(cert["alpha"]) == nj
    lower, remaining = lower_bound(degrees, a, w, nj, y, cert["alpha"])
    sampled, upper = upper_bound(degrees, x)
    r = full @ x.ravel() - target
    check = np.linalg.norm(observe(ch, degrees, r, extra=7)) / ROOT
    if not (0 < lower <= max(upper) and check <= TOL):
        raise ValueError((case, lower, max(upper), check))
    return lower, max(sampled), max(upper), check, np.linalg.norm(r) / ROOT, remaining


def quoted_limits(rows):
    """Strength of the bundled witnesses, in addition to ordinary feasibility."""
    limits = {
        "move-both-free": (0.01261, 0.01274),
        "move-both-complex": (0.01334, 0.01346),
        "flip-both-free": (0.1058, 0.1070),
        "flip-both-complex": (0.1257, 0.1266),
        "move-shear-free": (0.01710, 0.01723),
        "move-shear-fixed": (0.01719, 0.01731),
        "move-shear-complex": (0.4630, 0.4715),
    }
    if set(rows) != set(limits):
        raise ValueError("seven comparisons required")
    for tag, (lo, hi) in limits.items():
        data = rows[tag]
        if not (lo <= data[0] <= data[2] <= hi and data[3] <= TOL):
            raise ValueError((tag, data))
    ratio = rows["move-shear-complex"][0] / rows["move-shear-fixed"][2]
    if not ratio > 26:
        raise ValueError("fixed-gauge comparison failed")
    print("Bundled witnesses: all seven ranges, ratio lower bound", ratio)


def tolerance_control(kernel, goal):
    """A looser mathematical tolerance. Neither ridge solution has to be optimal."""
    a = matrix(kernel, DEGREES, ("Vs",))
    w = np.asarray(goal)
    eps = 1.2e-4

    def candidate(A, W):
        u, s, v = np.linalg.svd(A, full_matrices=False)
        lo, hi = 0.0, 1.0
        for _ in range(78):
            mid = (lo + hi) / 2
            x = v.T @ (s * (u.T @ W) / (s * s + mid))
            if np.linalg.norm(A @ x - W) / ROOT > eps * (1 - 1e-6):
                hi = mid
            else:
                lo = mid
        return x

    m, t = (observe("fixed", DEGREES, op) for op in (a, w))
    y = t - m @ candidate(m, t)
    low = lower_bound(DEGREES, m, t, 4, y, [], tol=eps)[0]
    v = candidate(a, w)
    err = np.linalg.norm(a @ v - w) / ROOT
    hi = max(upper_bound(DEGREES, v.reshape(-1, 4), 360)[1])
    print(
        "Tolerance, fixed lower, complex upper, ratio upper, residual",
        eps,
        low,
        hi,
        hi / low,
        err,
    )
    if not (0 < low and hi / low < 6.21 and err <= eps):
        raise ValueError("looser tolerance counterexample")
