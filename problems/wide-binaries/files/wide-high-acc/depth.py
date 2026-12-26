"""Post-plan geometric stress test on the observed members.

No prior on depth, no measurement-error correction. See notes.md for the
hypotheses, independent derivation, relation to Ephemeral6 b4e4 and limits.
dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import numpy as np

from catalog import BINS, require, select, write
from physics import ARCSEC, K, LIMIT, frame, mass, rotate


def ratios(t, w):
    """Distances relative to the adopted weighted-parallax distance."""
    f = w[:, 0] / (1 - t) + w[:, 1] / (1 + t)
    return np.stack((f * (1 - t), f * (1 + t)), axis=1)


def corrected(x, h, vel, factors, rv):
    """Exact tangent-plane projection at the angular midpoint. rv is
    the arithmetic mean of the two individual line-of-sight velocities.
    """
    v = vel * factors[..., None]
    a, b = (v[:, 1] - v[:, 0]).T
    trans = np.hypot(np.cos(h) * a + 2 * np.sin(h) * rv, b)
    sr = np.sin(h) / h * factors.mean(axis=1)
    m = mass(x["mg"] - 5 * np.log10(factors)).sum(axis=1)
    return trans / x["vc"] * np.sqrt(sr * x["mt"] / m)


def envelopes(x, h, v, w, ratio, rv):
    """Conservative for *every* pair-specific |z|/s_true <= ratio."""
    T = ratio * np.tan(h)
    require(np.all(T < 1), "depth geometry")
    plus, minus = ratios(T, w), ratios(-T, w)
    for f in (plus, minus):
        require(abs((w / f).sum(axis=1) - 1).max() < 1e-12, "harmonic distance")
    dlow, dhigh = np.minimum(plus, minus), np.maximum(plus, minus)
    mlow = mass(x["mg"] - 5 * np.log10(dlow)).sum(axis=1)
    mhigh = mass(x["mg"] - 5 * np.log10(dhigh)).sum(axis=1)
    require(np.isfinite(mlow + mhigh).all(), "MLR outside depth envelope")
    norm = np.linalg.norm(v, axis=2)
    dv = 2 * T / (1 - T) * (w[:, 0] * norm[:, 1] + w[:, 1] * norm[:, 0])
    proj = (1 - np.cos(h)) * abs(v[:, 1, 0] - v[:, 0, 0])
    eps = (dv + proj + 2 * rv * np.sin(h)) / x["vc"]
    scale = (np.sin(h) / h) * x["mt"]
    lo = np.maximum(x["u"] - eps, 0) * np.sqrt(scale / (1 + T) / mhigh)
    hi = (x["u"] + eps) * np.sqrt(scale / (1 - T) / mlow)
    # Test exact corrections on a grid; the bound itself is analytic.
    gaps = []
    for t in np.linspace(-1, 1, 11):
        f = ratios(t * T, w)
        for r in (-rv, 0.0, rv):
            u = corrected(x, h, v, f, r)
            gaps.append(np.maximum(lo - u, u - hi).max())
    require(max(gaps) < 1e-11, "depth envelope test")
    return lo, hi, dv / x["vc"], max(gaps)


def cartesian_test(x, h, v, w):
    """Compare the midpoint formula with 3D positions and velocities.

    Reconstruct both local frames from ICRS, without using frame() or
    rotate() for the independent side of the check. Unequal radial speeds
    test that only their mean enters the transverse velocity difference.
    """
    ra, dec = np.deg2rad(x["ra"]), np.deg2rad(x["dec"])
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    n = np.stack((ca * cd, sa * cd, sd), axis=-1)
    east = np.stack((-sa, ca, np.zeros_like(ca)), axis=-1)
    north = np.stack((-ca * sd, -sa * sd, cd), axis=-1)
    mid = n.mean(axis=1)
    mid /= np.linalg.norm(mid, axis=1)[:, None]
    mu = east * x["a"][..., None] + north * x["b"][..., None]

    def transverse_norm(vec):
        dv = vec[:, 1] - vec[:, 0]
        dv -= (dv * mid).sum(axis=1)[:, None] * mid
        return np.linalg.norm(dv, axis=1)

    err = 0.0
    for sign in (-1, 1):
        f = ratios(10 * sign * np.tan(h), w)
        r = f * x["d"][:, None]
        s = transverse_norm(n * r[..., None]) / ARCSEC
        for rv in (-50.0, 50.0):
            space = mu * r[..., None] * (K / 1000) + n * (rv + np.array([-3.0, 3.0]))[:, None]
            dv = transverse_norm(space)
            mt = mass(x["G"] + 5 - 5 * np.log10(r)).sum(axis=1)
            test = dv / x["vc"] * np.sqrt((s / x["s"]) * (x["mt"] / mt))
            err = max(err, np.max(abs(test - corrected(x, h, v, f, rv))))
    require(err < 1e-8, "Cartesian depth test")
    return err


def depth(p, predictions, out):
    rows, split = [], []
    for j, b in enumerate(BINS):
        x = select(p, p["bin"] == j)
        h = x["theta"] * ARCSEC / 2
        w = 1 / x["ep"] ** 2
        w = w / w.sum(axis=1, keepdims=True)
        v = np.stack(rotate(frame(x), x["a"], x["b"]), axis=2) * K / x["plx"][:, None, None]
        r = next(
            z
            for z in predictions
            if z["model"] == "thermal" and z["bin_au"] == b and z["tests"] == 6
        )
        for ratio in (0, 1, 3, 10):
            lo, hi, dv, gap = envelopes(x, h, v, w, ratio, 50.0)
            # If this tail minimum exceeds this median maximum, no joint
            # depth, radial velocity and common mass rescaling can match.
            med_max = (np.median(hi) / r["median_lo"]) ** 2
            tail_min = (np.sort(lo)[::-1][r["k12_hi"]] / 1.2) ** 2
            rows.append(
                dict(
                    bin_au=b,
                    n=len(lo),
                    depth_cap=ratio,
                    rv_cap=50,
                    depth_du_bound_med=np.median(dv),
                    depth_du_bound_p95=np.quantile(dv, 0.95),
                    depth_du_bound_max=dv.max(),
                    median_low=np.median(lo),
                    median_high=np.median(hi),
                    k12_low=(lo > 1.2).sum(),
                    k12_high=(hi > 1.2).sum(),
                    ksqrt2_low=(lo > LIMIT).sum(),
                    ksqrt2_high=(hi > LIMIT).sum(),
                    max_possible_median_lambda=med_max,
                    min_required_tail_lambda=tail_min,
                    disjoint_certified=int(med_max < tail_min),
                    grid_max_violation=max(0.0, gap),
                )
            )
        # Deliberately misleading if taken as real geometry: use each
        # measured parallax as exact, setting mean radial velocity to zero.
        f = x["plx"][:, None] / x["p"]
        u = corrected(x, h, v, f, 0.0)
        ok = np.isfinite(u)
        q = np.abs(f[:, 1] - f[:, 0]) / (f[:, 1] + f[:, 0]) / np.tan(h)
        split.append(
            dict(
                bin_au=b,
                n=len(u),
                max_Cartesian_du=cartesian_test(x, h, v, w),
                invalid=(~ok).sum(),
                valid=ok.sum(),
                apparent_depth_ratio_median=np.median(q),
                apparent_ratio_gt10=(q > 10).sum(),
                median=np.median(u[ok]),
                k12=(u > 1.2).sum(),
                f12=(u[ok] > 1.2).mean(),
                ksqrt2=(u > LIMIT).sum(),
                max_central_projection_du=abs(
                    corrected(x, h, v, np.ones_like(f), 0.0) - x["u"]
                ).max(),
            )
        )
    write(out, "depth_bounds", rows)
    write(out, "own_parallax", split)
