"""Compare predicted directions with observed solution changes, in mm.
No formal inversion errors or site independence are assumed.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import numpy as np
from bounds import DEGREES, problem, spectrum
from compensate import MOVE
from fit import N, read_stations
from harmonics import project, synth
from inputs import MODELS, loading


def rms(a):
    return np.sqrt(np.mean(abs(a) ** 2, axis=0))


def jack(a):
    return np.sqrt(0.8 * np.sum((a - a.mean(axis=0)) ** 2, axis=0))


def direction(t, d):
    """Signed component along t, in rms units, without a fitted intercept."""
    return np.tensordot(t.conj(), d, axes=(0, 0)).real / len(t) / rms(t)


def orthogonal(x, design):
    q, _ = np.linalg.qr(design, mode="reduced")
    flat = x.reshape(len(x), -1)
    return (flat - q @ (q.T @ flat)).reshape(x.shape)


def shifts(lon, lat):
    u, v = np.deg2rad(lon), np.deg2rad(lat)
    xyz = np.column_stack((np.cos(v) * np.cos(u), np.cos(v) * np.sin(u), np.sin(v)))
    return np.column_stack((xyz * np.cos(2 * u)[:, None], xyz * np.sin(2 * u)[:, None]))


def analysis(folder, kernel, templates, cert):
    ids, n, z = read_stations()
    lon, lat, o = loading(folder, ids)
    phase = np.exp(-2j * np.deg2rad(lon))
    d = (z[:, :, :, None] - o[:, None, :, :]) * phase[:, None, None, None]
    diff = d[:, :, 1, 0] - d[:, :, 2, 0]
    # The common CE loading cancels for all fits and ocean models.
    np.testing.assert_allclose(
        np.repeat(diff[..., None], len(MODELS), axis=-1),
        d[:, :, 1, :] - d[:, :, 2, :],
        rtol=0,
        atol=1.0e-12,
    )
    print("\nGNSS in mm. Products JPL, ESA, CODE. Models:", *MODELS)
    print(
        "sites, common epochs, coverage, min/median/max:",
        len(n),
        n.sum(),
        n.mean() / N,
        n.min(),
        np.median(n),
        n.max(),
    )
    print("lon, lat:", lon.min(), lon.max(), lat.min(), lat.max())
    print("rms in phase by product x ocean model")
    print(rms(d[:, 0].real))
    print(
        "rms complex BLQ and complex residual; conjugate-lag control:",
        rms(o[:, :, 0]),
        rms(d[:, 0, :, 0]),
        rms(z[:, 0] - o[:, :, 0].conj()),
    )
    print(
        "median 5-block scatter (in phase):",
        np.median(jack(d[:, 1:6, :, 0].real.swapaxes(0, 1)), axis=0),
    )
    print(
        "ESA-CODE rms real, imag, complex:",
        rms(diff[:, 0].real),
        rms(diff[:, 0].imag),
        rms(diff[:, 0]),
    )

    def field(b, h):
        return synth(project(kernel, b, h, DEGREES), lon, lat)

    def centred(name, t, obs):
        v, x = t - t.mean(), obs - obs.mean()
        share = (t.mean() / rms(t)) ** 2
        np.testing.assert_allclose(
            share + (rms(v) / rms(t)) ** 2, 1.0, atol=1e-14, rtol=0
        )
        proj = direction(v, x)
        print(
            "    mean removed: name, constant share, rms, E-C",
            name,
            share,
            rms(v),
            proj,
        )
        if name in ("whole", "upper250"):
            assert rms(t) > abs(direction(t, obs)) and rms(v) < abs(proj)
        if name == "move":
            assert 0.994 < share < 0.996

    nmat = shifts(lon, lat)
    print("translation design condition:", np.linalg.cond(nmat))
    print("area, rms 350/100, rms flip and move; ESA-CODE projections on flip,move")
    for name, b in zip(("Africa", "Pacific", "joint"), templates, strict=True):
        u = field(b, 350).real
        f = field(b, 100).real
        m = 0.8 * (field(b, 200) - field(b, 191)).real
        print(
            name,
            rms(u),
            rms(f),
            0.8 * rms(f),
            rms(m),
            direction(f, diff[:, 0].real),
            direction(m, diff[:, 0].real),
        )

    joint = templates[-1]
    g = {h: field(joint, h) for h in (100, 191, 200, 350, 667, 680, 700)}
    w = g[100].real @ g[350].real / (g[350].real @ g[350].real)
    print(
        "AU in-phase weights 100,191,200 (350 reference):",
        *[
            g[h].real @ g[350].real / (g[350].real @ g[350].real)
            for h in (100, 191, 200)
        ],
    )
    tests = {
        "whole": 0.8 * g[350],
        "upper250": 0.8 * (g[350] - g[100]),
        "flip": 0.8 * g[100],
        "move": 0.8 * (g[200] - g[191]),
        "thin-vs-fit": 0.8 * (g[100] - w * g[350]),
        "350-vs-667": g[350] - 0.5 * g[667],
    }
    print(
        "in-phase: name, rms, max |t|, E-C, omit-block scatter(E-C), J-E, E-C with short/undressed fits"
    )
    for name, a in tests.items():
        t = a.real
        p = direction(t, d.real)
        de = p[:, 1, 0] - p[:, 2, 0]
        print(
            name,
            rms(t),
            np.max(abs(t)),
            de[0],
            jack(de[1:6]),
            p[0, 0, 0] - p[0, 1, 0],
            de[6:],
        )
        print(
            "    J/E/C projections FES, block scatters, JPL range over loads:",
            p[0, :, 0],
            jack(p[1:6, :, 0]),
            np.ptp(p[0, 0]),
        )
        centred(name, t, diff[:, 0].real)
        rem = orthogonal(t, nmat)
        print(
            "    after translations: rms(t), E-C projected, size of fitted shift:",
            rms(rem),
            direction(rem, diff[:, 0].real),
            np.linalg.norm(np.linalg.lstsq(nmat, t, rcond=None)[0]),
        )
        groups = np.array_split(np.argsort(lon), 4)
        leave = [np.setdiff1d(np.arange(len(t)), q) for q in groups]
        print(
            "    drop longitude quartile E-C:",
            np.array([direction(t[idx], diff[idx, 0].real) for idx in leave]),
        )
    print(
        "broader height proxy 667,680,700: rms in phase",
        [float(rms((g[350] - 0.5 * g[h]).real)) for h in (667, 680, 700)],
    )
    print("E-C move, complex projection:", direction(tests["move"], diff[:, 0]))
    # What would the additional quadrature channel see for one fixed-gauge,
    # Vs-only, in-phase solution? No re-optimization on the sites.
    a, w = problem(kernel, DEGREES, joint, MOVE, ("Vs",))
    x = np.asarray(cert["move-shear-fixed"]["x"])
    held = synth(spectrum(a @ x.ravel() - w, DEGREES), lon, lat)
    print(
        "held-out fixed-gauge shear solution: rms(real), rms(imag), projected E-C imag:",
        rms(held.real),
        rms(held.imag),
        direction(held.imag, diff[:, 0].imag),
    )
    centred("held-out", held.imag, diff[:, 0].imag)
    assert rms(held.real) < 1.0e-9 and rms(held.imag) > 1.0e-7
