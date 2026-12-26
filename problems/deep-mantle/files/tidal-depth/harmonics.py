"""S40RTS footprints, mean normalization, coupling and station synthesis.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
"""

from functools import lru_cache

import numpy as np
from earth import C, outputs
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre
from scipy.special import sph_harm_y as Y

# Excitation -Psi_eq / g* in mm / (Y22 prefactor * 100).
SCALE = 0.01 * 242.334 / np.sqrt(15 / (32 * np.pi))
# d ln rho at fixed Vs,Vb, at fixed moduli, or with gravity update off;
# then d ln Vs and d ln Vb with density and the other speed fixed.
WEIGHTS = {
    "rho": (1, 1, 1, 1),
    "moduli": (1, 0, 0, 1),
    "freeze": (1, 1, 1, 0),
    "Vs": (0, 2, 0, 0),
    "Vb": (0, 0, 2, 0),
}
KNOTS = np.array(
    [
        -1,
        -0.78631,
        -0.59207,
        -0.41550,
        -0.25499,
        -0.10909,
        0.02353,
        0.14409,
        0.25367,
        0.35329,
        0.44384,
        0.52615,
        0.60097,
        0.66899,
        0.73081,
        0.78701,
        0.83810,
        0.88454,
        0.92675,
        0.96512,
        1,
    ]
)


def s40(path):
    coeff = np.fromstring(path.read_text(), sep=" ").reshape(21, 41**2)[::-1]
    grad = np.gradient(coeff, KNOTS, axis=0, edge_order=2)
    return CubicSpline(KNOTS, coeff, bc_type=((1, grad[0]), (1, grad[-1])))


def velocity(spl, h, n):
    x, w = roots_legendre(n)
    th = np.arccos(x)
    c = spl(-1 + 2 * h / (6346.6 - C))
    a = np.zeros((n, n + 1), complex)
    for l in range(41):
        m = np.arange(l + 1)
        weight = Y(l, m[None, :], th[:, None], 0).real
        a[:, 0] += c[l * l] * weight[:, 0]
        v = c[l * l + 1 : (l + 1) ** 2]
        a[:, 1 : l + 1] += (v[::2] - 1j * v[1::2]) * weight[:, 1:] * 0.5
    return th, w, np.fft.irfft(a, n=2 * n, axis=1, norm="forward") * 100


def coeffs(th, w, b, smax):
    f = np.fft.fft(b, axis=1, norm="forward")
    return {
        (s, t): 2 * np.pi * np.sum(w * Y(s, t, th, 0).conj() * f[:, t])
        for s in range(smax + 1)
        for t in range(-s, s + 1)
    }


def footprints(path, n=512, h=91, cut=-0.65, east=110, smax=8):
    """Indicator harmonics of the two longitude sectors and their statistics."""
    th, w, vs = velocity(s40(path), h, n)
    phi = np.arange(2 * n) * 180 / n
    af = (phi < east) | (phi >= east + 180)
    raw = []
    stats = []
    for mask in ((vs < cut) & af, (vs < cut) & ~af):
        area = float(np.sum(mask * w[:, None]))
        mean = float((vs * mask * w[:, None]).sum() / area)
        stats.append((area / (4 * n), mean))
        raw.append(coeffs(th, w, mask, smax))
    return raw, stats


def templates(raw, degrees):
    """Normalize truncated templates to unit mean in one region, zero in the other."""
    k = [(s, t) for s in degrees for t in range(-s, s + 1)]
    x = np.array([[b[j] for b in raw] for j in k])
    area = np.array([b[0, 0].real * np.sqrt(4 * np.pi) for b in raw])
    m = (x.conj().T @ x).real / area[:, None]
    y = x @ np.linalg.inv(m)
    np.testing.assert_allclose((x.conj().T @ y) / area[:, None], np.eye(2), atol=1e-12)
    a = np.column_stack((y, y.sum(axis=1)))
    return m, [dict(zip(k, v, strict=True)) for v in a.T]


@lru_cache(None)
def gaunt(s, t, l):
    """Integral Y_st Y_22 Y_l,m* for m=t+2 (complex, orthonormal)."""
    m = t + 2
    if abs(m) > l:
        return 0.0
    x, w = roots_legendre(s + l + 4)
    th = np.arccos(x)
    return (
        2
        * np.pi
        * np.sum(w * Y(s, t, th, 0) * Y(2, 2, th, 0) * np.conj(Y(l, m, th, 0)))
    ).real


def project(kernel, b, height, degrees, mode="rho", factors=None):
    """Output spectrum in mm for a region-mean coefficient of 1 percentage point.
    Signed m is stored by Python indexing: column -1 is m=-1.
    Optional factors multiply one whole structural degree at a time.
    """
    size = max(degrees) + 2
    out = np.zeros((size + 1, 2 * size + 1), complex)
    for s in degrees:
        for l in outputs(s):
            coeff = kernel[s, l, height] @ WEIGHTS[mode]
            if factors is not None:
                coeff *= factors[s]
            for t in range(-s, s + 1):
                m = t + 2
                if abs(m) <= l:
                    out[l, m] += gaunt(s, t, l) * coeff * b[s, t]
    return out * SCALE


def synth(a, lon, lat):
    """Phasor relative to the local exciting potential; degrees east and north."""
    lam = np.deg2rad(lon)
    th = np.deg2rad(90 - lat)
    z = np.zeros_like(lon, dtype=complex)
    for l, m in zip(*a.nonzero(), strict=True):
        if m >= len(a):
            m -= a.shape[1]
        z += a[l, m] * Y(l, m, th, lam)
    return z * np.exp(-2j * lam)


def inner(a, b):
    """Area-mean product of complex fields with a real fit coefficient."""
    return np.vdot(a, b).real / (4 * np.pi)


def global_rms(a):
    return np.sqrt(inner(a, a))


def bound(a):
    """Addition theorem and triangle inequality; includes all retained m."""
    return np.sum(
        np.sqrt((2 * np.arange(len(a)) + 1) / (4 * np.pi)) * np.linalg.norm(a, axis=1)
    )
