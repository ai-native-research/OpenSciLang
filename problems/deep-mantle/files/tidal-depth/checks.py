"""Numerical controls for earth.py, harmonics.py, bounds.py and fit.py.
Uses only the included CSV and JSON files. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import json
from pathlib import Path

import numpy as np
from bounds import (
    CASES,
    DEGREES,
    HEIGHTS,
    ROOT,
    basis,
    harmonics,
    matrix,
    observe,
    quoted_limits,
    spectrum,
    stack,
    tolerance_control,
    upper_bound,
    verify,
)
from earth import (
    D0,
    LM,
    C,
    Earth,
    R,
    dissipative,
    gravity_term,
    outputs,
    potential,
    prem,
)
from fit import design, fit_site
from harmonics import gaunt, global_rms, project, synth
from scipy.special import roots_legendre
from scipy.special import sph_harm_y as Y


def sphere():
    def homogeneous(r):
        a = np.ones_like(r)
        return a, 0.5 * a, 1e4 * a, r, 1.0

    sol = Earth(10, 0, homogeneous)
    expected = np.array([2.5, 0.75, 1.5]) / (1 + 9.5 * 0.5)
    print("homogeneous U,V,k:", sol.love, "incompressible limit:", expected)
    np.testing.assert_allclose(sol.love, expected, rtol=0, atol=1e-5)


def antiderivative(r, power):
    """Primitive of rho * r^power for the lower mantle."""
    total = 0
    for j, c in enumerate(LM):
        k = power + j + 1
        total += c * (np.log(r) if k == 0 else r**k / k)
    return total * 1000 / D0


def perturbed(h, index, eps):
    def model(r):
        rho, mu, k, g, mass = prem(r)
        a, b = C / R, (C + h) / R
        sel = (r > a) & (r < b)
        (rho, mu, k)[index][sel] *= 1 + eps
        if index == 0:
            increment = (
                3 * eps * (antiderivative(np.clip(r, a, b), 2) - antiderivative(a, 2))
            )
            g += increment / r**2
            mass += increment[-1]
        return rho, mu, k, g, mass

    return model


def finite_differences(with_q=False):
    def make(base):
        if not with_q:
            return Earth(25, model=base)
        return Earth(25, model=lambda r: dissipative(r, base), extra=(6291,))

    e = make(prem)
    eps = 2e-4
    errors = []
    for h in (100, 350, 680):
        mask = (e.H > 0) & (e.H < h)
        analytic = e.kernels(2, 0)[:, mask].sum(axis=1)
        analytic[0] += gravity_term(e, 2, 0, mask).sum()
        for j, expected in enumerate(analytic):
            up = make(perturbed(h, j, eps)).love[0]
            down = make(perturbed(h, j, -eps)).love[0]
            errors.append(abs((up - down) / (2 * eps) - expected))
    print(
        "9 symmetric perturbations, constant-Q =",
        with_q,
        "max absolute dU error:",
        max(errors),
    )
    assert max(errors) < 3.0e-7


def gravity():
    """Compare the perturbed equilibrium potential with exact PREM integrals."""
    e = Earth(20)
    r = e.r
    errs = []
    for h in (100, 350, 680):
        a, b = C / R, (C + h) / R
        z = np.clip(r, a, b)
        for s in range(2, 9):
            f = antiderivative(z, s + 2) - antiderivative(a, s + 2)
            g = antiderivative(b, 1 - s) - antiderivative(z, 1 - s)
            fac = -3 / (2 * s + 1)
            val = fac * (r ** (-s - 1) * f + r**s * g)
            grad = fac * (-(s + 1) * r ** (-s - 2) * f + s * r ** (s - 1) * g)
            q, qp, _ = potential(e, s, (e.H > 0) & (e.H < h))
            errs.append(max(np.max(abs(q - val)), np.max(abs(qp - grad))))
    print("analytic equilibrium potential, max value/gradient error:", max(errs))
    assert max(errs) < 1e-10


def derivatives(l, m, t):
    y, d, h = Y(l, m, t, 0, diff_n=2)
    f = np.sin(t)
    cot = np.cos(t) / f
    # Orthonormal tangent basis, including the spherical connection.
    grad = np.array([d[:, 0], d[:, 1] / f])
    cross = (h[:, 0, 1] - cot * d[:, 1]) / f
    hess = np.array([h[:, 0, 0], cross, cross, h[:, 1, 1] / f**2 + cot * d[:, 0]])
    return y, grad, hess


def angular():
    np.testing.assert_allclose(
        gaunt(2, 0, 2), -2 / 7 * np.sqrt(5 / (4 * np.pi)), atol=2e-14
    )
    assert gaunt(2, 1, 0) == 0 and abs(gaunt(3, -2, 2)) < 1e-13
    # 45 analytic top-degree couplings, including all signs of t.
    top = [
        abs(
            gaunt(s, t, s + 2)
            - np.sqrt(
                15
                / (32 * np.pi)
                * np.prod([s + t + k for k in range(1, 5)])
                / ((2 * s + 1) * (2 * s + 3) ** 2 * (2 * s + 5))
            )
        )
        for s in DEGREES
        for t in range(-s, s + 1)
    ]
    print("highest-degree Gaunt integrals", len(top), max(top))
    assert len(top) == 45 and max(top) < 1e-13
    x, w = roots_legendre(48)
    t = np.arccos(x)
    _, grad, hess = derivatives(2, 2, t)
    errs = []
    for s in range(2, 9):
        for l in outputs(s):
            h = (6 + l * (l + 1) - s * (s + 1)) / 2
            for m in range(-s, s + 1):
                if abs(m + 2) > l:
                    continue
                _, g, H = derivatives(l, m + 2, t)
                factor = 2 * np.pi * w * Y(s, m, t, 0)
                target = gaunt(s, m, l)
                errs.append(abs((grad * g.conj() * factor).sum() - h * target))
                errs.append(
                    abs((hess * H.conj() * factor).sum() - h * (h - 1) * target)
                )
    print("gradient/Hessian angular integrals:", len(errs), "max error:", max(errs))
    assert max(errs) < 1.0e-9


def test_spectra():
    from compensate import BOTH, TOPS
    from earth import radial

    e = Earth(20)
    k = radial(e, HEIGHTS, max(DEGREES))
    # Recover all velocity maps from a dense deterministic test vector.
    x = np.sin(np.arange(45 * 8) * 0.37).reshape(45, 8)
    a = matrix(k, DEGREES, BOTH)
    direct = np.zeros((9, 17), complex)
    for j, speed in enumerate(BOTH):
        for i, top in enumerate(TOPS):
            b = {}
            for row, (s, terms) in zip(x, basis(DEGREES), strict=True):
                for m, y in terms.items():
                    b[s, m] = b.get((s, m), 0) + row[4 * j + i] * y
            direct += project(k, b, top, DEGREES, speed)
            if i:
                direct -= project(k, b, TOPS[i - 1], DEGREES, speed)
    z = spectrum(a @ x.ravel(), DEGREES)
    err = global_rms(z - direct)
    assert err < 1.0e-12
    # A fine synthesis away from the norm grid used by the optimizer.
    u, w = roots_legendre(47)
    lat, lon = np.meshgrid(
        np.rad2deg(np.arcsin(u)), np.arange(71) * 360 / 71, indexing="ij"
    )
    vals = synth(z, lon, lat)
    np.testing.assert_allclose(
        np.sqrt(w @ np.mean(abs(vals) ** 2, axis=1) / 2), global_rms(z), atol=1e-12
    )
    np.testing.assert_allclose(
        np.sqrt(w @ np.mean(vals.real**2, axis=1) / 2),
        np.linalg.norm(observe("fixed", DEGREES, stack(z))) / ROOT,
        atol=1e-12,
    )
    # Degree one must vanish after allowing translations, including imaginary parts.
    shift = z * 0
    shift[1, :2] = 0.3 + 0.1j
    shift[1, -1] = -0.4j
    assert np.linalg.norm(observe("free", DEGREES, stack(shift))) < 1e-12
    full = np.abs(
        harmonics(DEGREES, np.deg2rad(90 - lat).ravel(), np.deg2rad(lon).ravel()) @ x
    )
    assert np.all(full.max(axis=0) <= upper_bound(DEGREES, x, 120)[1])
    print("velocity matrix vs cumulative layer synthesis, rms difference (mm):", err)
    mask = (e.H > 0) & (e.r < 6346.6 / R)
    v = e.kernels(2, 2)[:, mask].sum(1)
    v[0] += gravity_term(e, 2, 2, mask).sum()
    print(
        "mantle 0.01 Y20, delta h22 for rho / mu / kappa:",
        0.01 * e.mass * gaunt(2, 0, 2) * v,
    )


def quadrature():
    """Pure quadrature from real order-2 structure. Scale = 10^(-5) mm."""
    from earth import radial

    k = radial(Earth(10), HEIGHTS, 4)
    det = np.linalg.det([[gaunt(s, t, 4) for s in (2, 4)] for t in (-2, 2)])
    assert abs(det) > 0.05
    print("quadrature example: determinant of the two l=4 couplings", det)
    for d in ((2,), (2, 4)):
        size = max(d) + 2
        # e^(2i lambda) * i sin(theta)^4 sin(2 lambda) in complex harmonics.
        target = np.zeros((size + 1, 2 * size + 1), complex)
        target[4, 4] = 0.5 / Y(4, 4, np.pi / 2, 0)
        for l, v in ((0, 8 / 15), (2, -16 / 21), (4, 8 / 35)):
            target[l, 0] = -0.5 * v / np.sqrt((2 * l + 1) / (4 * np.pi))
        w = stack(target * 1.0e-5)
        full = matrix(k, d, ("Vs",))
        cols = np.array([2 in p and p[2].real > 0 for _, p in basis(d)]).repeat(4)
        a = full[:, cols]
        x = np.linalg.lstsq(a, w, rcond=1e-12)[0]
        ranks = [
            int(np.linalg.matrix_rank(observe(ch, d, full), tol=1e-10))
            for ch in ("complex", "fixed")
        ]
        err = np.linalg.norm(a @ x - w) / ROOT
        print(d, "ranks complex / in phase", ranks, "rms mismatch (mm)", err)
        if d == (2,):
            all_err = (
                np.linalg.norm(full @ np.linalg.lstsq(full, w, rcond=1e-12)[0] - w)
                / ROOT
            )
            assert err > 1e-7 and ranks == [12, 12] and abs(err - all_err) < 1e-15
        else:
            assert err < 1e-15 and ranks == [33, 29]
            lon = np.arange(-179, 180, 5)
            lat = 77 * np.sin(lon)
            values = synth(spectrum(a @ x, d), lon, lat)
            ideal = 1.0e-5j * np.cos(np.deg2rad(lat)) ** 4 * np.sin(2 * np.deg2rad(lon))
            np.testing.assert_allclose(values, ideal, rtol=0, atol=1e-15)


def series():
    """Known upward cosine and lag, identical tidal signal with missing data."""
    x = design()
    z = 6 * np.exp(-1j * np.deg2rad(132))
    u = np.tile((z.real * x[:, 0] + z.imag * x[:, 1])[:, None], (1, 3))
    u += x[:, [3, 7, 9]]
    u[::19, 1] = np.nan
    u[::23, 2] = np.nan
    _, est, _ = fit_site(
        u, (x, design(modulate=False)), np.array_split(np.arange(len(x)), 5)
    )
    print(
        "synthetic joint-mask fit and block deletions, max phasor error (mm):",
        np.max(abs(est[:7] - z)),
    )
    np.testing.assert_allclose(est[:7], z, rtol=0, atol=1.0e-10)


def offline():
    from earth import radial

    kernel = radial(Earth(10), HEIGHTS, 8)
    prefix = Path(__file__).parent
    data = np.loadtxt(prefix / "kernels.csv", delimiter=",", skiprows=1)
    np.testing.assert_allclose(
        data,
        np.array([[*key, *val] for key, val in sorted(kernel.items())]),
        rtol=0,
        atol=1e-7,
    )
    table = json.loads((prefix / "witness.json").read_text(encoding="ascii"))
    print(
        "Offline tests using saved model targets. Rebuild them from S40RTS with run.py."
    )
    rows = {}
    for case in CASES:
        name = "-".join(case)
        values = verify(kernel, None, case, table[name], goals=table["goals"])
        rows[name] = values
        print(name, "lower & upper (%), rms (mm)", values[0], values[2], values[3])

    quoted_limits(rows)
    tolerance_control(kernel, table["goals"]["move"])
    # A numerically feasible but loose pair of bounds should not pass the table.
    import copy

    name = "move-shear-fixed"
    loose = copy.deepcopy(table[name])
    loose["alpha"] = [[] for _ in range(4)]
    a = observe("fixed", DEGREES, matrix(kernel, DEGREES, ("Vs",)))
    y = np.cos(0.27 * np.arange(a.shape[1]))
    z = y - np.linalg.lstsq(a, a @ y, rcond=1e-12)[0]
    loose["x"] = np.asarray(loose["x"]) + 0.2 * z.reshape(-1, 4) / np.linalg.norm(z)
    row = verify(kernel, None, tuple(name.split("-")), loose, goals=table["goals"])
    try:
        quoted_limits({**rows, name: row})
    except ValueError:
        print("Feasible but loose limits rejected", row[0], row[2])
    else:
        raise AssertionError("loose limits accepted")


if __name__ == "__main__":
    sphere()
    finite_differences()
    finite_differences(True)
    gravity()
    angular()
    test_spectra()
    quadrature()
    series()
    offline()
    print("All controls passed.")
