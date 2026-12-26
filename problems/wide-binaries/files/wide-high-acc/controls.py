"""Unit, boundary, covariance, injection and independent orbit controls.

dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
"""

import numpy as np

from catalog import (
    bin_id,
    checks,
    disjoint,
    dump,
    fingerprint,
    require,
    rng,
    select,
    variants,
    write,
)
from physics import (
    AU,
    GM,
    K,
    LIMIT,
    draw_errors,
    frame,
    hard_cut,
    mass,
    observed,
    rotate,
    speed,
    unrotate,
)
from inject import inner, split_flux
from scale import window


def boundary():
    require(list(bin_id([249.999, 250, 500, 1000, 1500])) == [-1, 0, 1, 2, 3], "bins")
    a = np.array([[1, 2], [4, 5], [5, 6], [7, 8], [8, 7]], np.int64)
    require(list(disjoint(a)) == [True, False, False, False, False], "shared IDs")
    require(fingerprint(a) == fingerprint(a[::-1, ::-1]), "orderless digest")
    # Exact boundaries of strict and inclusive catalogue cuts, with invalid data.
    n = 15
    x = {
        k: np.full((n, 2), val, float)
        for k, val in dict(
            id=1,
            psn=51,
            ru=1,
            sol=31,
            ipd=2,
            pa=0,
            pb=0,
            ab=0,
            a=0,
            b=2,
            ea=1,
            eb=1,
            ra=20,
            dec=0,
            G=12,
            color=1.2,
            mg=6.2,
            fg=51,
            fb=11,
            fr=11,
        ).items()
    }
    x["id"][:, 1] = 2
    x.update(theta=np.full(n, 2.0), d=np.full(n, 200.0))
    for i, (k, t) in enumerate(
        (
            ("psn", 50),
            ("ru", 1.2),
            ("ru", 0),
            ("sol", 95),
            ("ipd", 3),
            ("ab", 1),
            ("a", np.nan),
            ("color", np.nan),
            ("fg", 50),
            ("fr", 10),
            ("mg", 6.19),
            ("mg", 12.0),
            ("color", 0.7),
            ("color", 2.5),
        ),
        1,
    ):
        x[k][i, i % 2] = t
    require(
        np.array_equal(np.flatnonzero(np.logical_and.reduce([v for _, v in checks(x)])), [0]),
        "cut edges",
    )
    x["R"] = np.array([0, 0.01, 0.1, np.nan, -1] + [1.0] * (n - 5))
    require(variants(x)["P"].sum() == 1 and variants(x)["R10"].sum() == 2, "R")
    require(np.isnan(mass(np.array([6.0, 13.5]))).all(), "MLR")
    require(np.isnan(mass(np.array([0.6, 11.1]), "Banik")).all(), "Banik")
    require(abs(mass(4.887, "Banik") - 1) < 1e-12, "solar root")
    require(abs(mass(10) - 0.36812897364253) < 1e-12, "mass at Gabs=10")
    # A calibration factor of one must be feasible in this synthetic example.
    require(window(np.array([0.1, 0.2, 0.5, 1.2, 1.3]), 0.49, 0.51, 1, 1)[-1], "positive window")
    # Strict PM rule, and exact 4 arcsec belongs to the tighter parallax cut.
    q = dict(
        ea=np.ones((2, 2)),
        eb=np.ones((2, 2)),
        ep=np.array([[3.0, 4.0]] * 2),
        theta=np.array([4.0, 3.999]),
    )
    p = np.array([[40.0, 25.0]] * 2)
    pm = 0.44428 * p[:, 0] ** 1.5 / np.sqrt(q["theta"]) + 2 * np.sqrt(2)
    pm[1] -= 1.0e-7
    al = np.column_stack([np.zeros(2), pm])
    pp, ok, _, _ = hard_cut(q, p, al, al * 0, al)
    require(list(pp) == list(ok) == [False, True], "PM/parallax limits")


def geometry():
    # Face-on circular orbit, a=400 au at 100 pc, across RA=0.
    # Use independent SI formula for the proper motion.
    target = np.sqrt(GM / (400 * AU))
    mu = target * 31557600 / (AU * 100) * 1000
    p = dict(
        ra=np.array([[360 - 2 / 3600, 2 / 3600]]),
        dec=np.zeros((1, 2)),
        theta=np.array([4.0]),
        a=np.array([[0.0, 0.0]]),
        b=np.array([[0.0, mu]]),
    )
    r = frame(p)
    da, db = rotate(r, p["a"], p["b"])
    v = np.hypot(np.diff(da), np.diff(db)).item() * K * 0.1
    circle = v / speed(1.0, 400.0)
    heavy = v / speed(4.0, 400.0)
    require(abs(circle - 1) < 1e-12 and abs(heavy - 0.5) < 1e-12, "face-on control")
    # Near a celestial pole: identical components after parallel transport,
    # different in east/north. Check inverse transport and negative control.
    pole = dict(
        ra=np.array([[0.0, 180.0]]), dec=np.array([[89.999, 89.999]]), theta=np.array([7.2])
    )
    fr = frame(pole)
    east, north = unrotate(fr, np.full((1, 2), 30.0), np.full((1, 2), 40.0))
    aa, bb = rotate(fr, east, north)
    transported = np.hypot(np.diff(aa), np.diff(bb)).item()
    direct = np.hypot(np.diff(east), np.diff(north)).item()
    require(transported < 1e-10 and abs(direct - 100) < 1e-10, "pole transport")
    return dict(
        face_on=circle, mass4=heavy, pole_direct_masyr=direct, pole_transport_masyr=transported
    )


def noise_check(x):
    # Check generated joint noise on the observed source with the largest
    # |rho(pmra,pmdec)|. This checks the generator, not Gaia calibration.
    row, star = np.unravel_index(abs(x["ab"]).argmax(), x["ab"].shape)
    q = select(x, slice(row, row + 1))
    samples = draw_errors(q, rng(5, 0), 200000)
    err = q["ep"], q["ea"], q["eb"], 1 / q["fg"]
    z = np.stack([a[:, 0, star] / b[0, star] for a, b in zip(samples, err)])
    a, b, c = (q[k][0, star] for k in ("pa", "pb", "ab"))
    target = np.array([[1, a, b, 0], [a, 1, c, 0], [b, c, 1, 0], [0, 0, 0, 1]])
    gap = abs(np.cov(z) - target).max()
    require(gap < 0.02, "correlated noise")
    return dict(
        n=200000,
        row1=q["row"][0],
        star=star + 1,
        max_cov_error=gap,
        target=target.tolist(),
        empirical=np.cov(z).tolist(),
    )


def injection_check(x):
    # A continuous uniformly sampled sinusoid, least-squares slope at mid-epoch.
    mi, photo, _, _ = inner(x, 0.4)
    i = mi.argmax()
    v = speed(mi[i], 10.0)
    omega = v * 1000 * 31557600 / (10 * AU)
    z = np.linspace(-34 / 24, 34 / 24, 200001)
    slope = np.trapezoid(z * np.sin(z * omega), z) / np.trapezoid(z * z, z)
    expected = v * (0.4 / 1.4 - 0.4**4 / (1 + 0.4**4)) * slope / omega
    twin = inner(x, 1.0)[1]
    require(abs(photo[i] - expected) < 1e-9 and np.max(abs(twin)) == 0, "centroid")
    ratio, valid = split_flux(x["mg"][:, 0], 0.4)
    g = x["mg"][valid, 0]
    host = g + 2.5 * np.log10(1 + ratio[valid])
    faint = host - 2.5 * np.log10(ratio[valid])
    require(np.all((host > 6) & (faint < 13.5)), "dual domain")
    residual = abs(mass(faint) / mass(host) - 0.4).max()
    require(residual < 1e-10, "dual flux ratio")
    # A catalogue star passing p_i/ep_i need not pass common p/ep_i.
    miss = (x["plx"][:, None] / x["ep"] <= 50).any(axis=1)
    return dict(
        fit_kms=photo[i],
        integrated_kms=expected,
        twins_max_kms=twin.max(),
        dual_invalid=(~valid).sum(),
        dual_max_q_error=residual,
        noiseless_plx_snr_misses=[
            dict(
                row1=x["row"][i],
                table=x["psn"][i].tolist(),
                synthetic=(x["plx"][i] / x["ep"][i]).tolist(),
            )
            for i in np.flatnonzero(miss)
        ],
    )


def independent_orbits(seed, kind, size):
    """Independent Cartesian code. Uniform mean, Halley, random observer.

    No calls to projection.py. Bad phase uses uniform true anomaly.
    """
    rand = rng(5, 1, seed)
    q, t, phi, z = rand.random((4, size))
    e = {
        "circular": 0.0,
        "thermal": 0.999 * np.sqrt(q),
        "uniform": 0.999 * q,
        "bad_true": 0.999 * np.sqrt(q),
    }[kind]
    if kind == "bad_true":
        nu = 2 * np.pi * t
        E = np.arctan2(np.sqrt(1 - e * e) * np.sin(nu), e + np.cos(nu))
    else:
        mean = np.pi * (2 * t - 1)
        E = mean + 0.85 * e * np.sign(mean)
        for _ in range(10):
            f = E - e * np.sin(E) - mean
            df = 1 - e * np.cos(E)
            E -= f / (df - 0.5 * f * e * np.sin(E) / df)
        require(abs(E - e * np.sin(E) - mean).max() < 1e-12, "Halley")
    s, c, k = np.sin(E), np.cos(E), np.sqrt(1 - e * e)
    x, y = c - e, k * s
    vx, vy = -s / (1 - e * c), k * c / (1 - e * c)
    nz = 2 * z - 1
    nx = np.sqrt(1 - nz**2) * np.cos(2 * np.pi * phi)
    ny = np.sqrt(1 - nz**2) * np.sin(2 * np.pi * phi)
    sep = np.sqrt(x * x + y * y - (x * nx + y * ny) ** 2)
    u = np.sqrt(sep * (vx * vx + vy * vy - (vx * nx + vy * ny) ** 2))
    require(u.max() < LIMIT, "Cartesian bound")
    if kind == "circular":
        require(u.max() <= 1, "circular orbit bound")
    return u, sep


def compare_orbits(predictions, out):
    rows = []
    size = 2**17
    for j, model in enumerate(("thermal", "uniform", "circular", "thermal_steep", "bad_true")):
        data, maximum = [], 0
        for batch in range(16):
            u, g = independent_orbits(16 * j + batch, model.split("_steep")[0], size)
            if model == "thermal_steep":
                ix = np.argsort(u)
                w = np.sqrt(g)
                cdf = np.cumsum(w[ix])
                m = u[ix[np.searchsorted(cdf, 0.5 * cdf[-1])]]
                p = w[u > 1.2].sum() / w.sum()
            else:
                m, p = np.median(u), (u > 1.2).mean()
            data.append([m, p])
            maximum = max(maximum, u.max())
        (m, p), (dm, dp) = np.mean(data, axis=0), np.std(data, axis=0, ddof=1) / 4
        zm = zp = None
        if model == "bad_true":
            require(p > 0.05 and m > 0.7, "wrong phase did not separate")
        else:
            base = next(r for r in predictions if r["model"] == model)
            zm = (m - base["pred_median"]) / np.hypot(dm, base["numeric_se_median"])
            if model == "circular":
                require(p == base["pred_f12"] == 0, "circular tail")
            else:
                zp = (p - base["pred_f12"]) / np.hypot(dp, base["numeric_se_f12"])
        rows.append(
            dict(
                model=model,
                n=16 * size,
                max=maximum,
                median=m,
                median_se=dm,
                f12=p,
                f12_se=dp,
                z_median=zm,
                z_f12=zp,
            )
        )
    write(out, "orbit_check", rows)


def controls(x, predictions, out):
    boundary()
    # Reverse both IDs and their astrometry in the measurement, not the
    # convention of the original catalogue.
    rev = {k: v[:, ::-1] if v.ndim == 2 else v for k, v in x.items()}
    reverse = abs(observed(rev)["u"] - x["u"]).max()
    require(reverse < 1e-10, "star ordering")
    result = dict(
        geometry=geometry(),
        boundary="passed",
        reverse_max_du=reverse,
        covariance=noise_check(x),
        injection=injection_check(x),
    )
    dump(out, "controls", result)
    compare_orbits(predictions, out)
