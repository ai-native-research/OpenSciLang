"""Post-plan deterministic lower envelopes with fixed membership.

R is the joint radius in eight whitened coordinates, not a scalar Gaussian
significance. No coverage claim on this selected sample. See notes.md.
dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import numpy as np

from catalog import BINS, absolute, require, write
from physics import LIMIT, diff, frame, mass, remeasure, unrotate


def length(x):
    return np.sqrt(np.sum(x * x, axis=(1, 2)))


def linear_maps(x, rot):
    # Coordinates per star: parallax, pmra, pmdec, fractional G flux.
    sigma = np.stack([x["ep"], x["ea"], x["eb"], 1 / x["fg"]], axis=-1)
    corr = np.broadcast_to(np.eye(4), sigma.shape + (4,)).copy()
    for i, j, key in ((0, 1, "pa"), (0, 2, "pb"), (1, 2, "ab")):
        corr[..., i, j] = corr[..., j, i] = x[key]
    chol = np.linalg.cholesky(corr) * sigma[..., None]
    mu = np.hypot(x["ax"], x["ay"])
    require(mu.min() > 0, "relative motion direction")
    da, db = unrotate(rot, (x["ax"] / mu)[:, None], (x["ay"] / mu)[:, None])
    sign = np.array([-1, 1])
    a = (da[..., None] * chol[:, :, 1] + db[..., None] * chol[:, :, 2]) * (sign / mu[:, None])[
        ..., None
    ]
    w = 1 / x["ep"] ** 2
    w /= w.sum(axis=1)[:, None]
    b = chol[:, :, 0] * (w / x["plx"][:, None])[..., None]
    # Direct variance and covariance in the native components.
    u, v = da * x["ea"], db * x["eb"]
    va = (u * u + v * v + 2 * x["ab"] * u * v).sum(axis=1) / mu**2
    vb = ((w * x["ep"]) ** 2).sum(axis=1) / x["plx"] ** 2
    ab = ((x["pa"] * u + x["pb"] * v) * sign * x["ep"] * w).sum(axis=1) / (mu * x["plx"])
    for got, expected in (
        (length(a) ** 2, va),
        (length(b) ** 2, vb),
        ((a * b).sum(axis=(1, 2)), ab),
    ):
        require(np.allclose(got, expected, atol=1.0e-14, rtol=1.0e-12), "error map covariance")
    return mu, chol, a, b


def bound(x, rot, maps, radius):
    mu, chol, a, b = maps
    h = radius * length(b)
    rel = radius / x["fg"]
    require(h.max() < 1 and rel.max() < 1, "flux and parallax positivity")
    low = absolute(x["G"] - 2.5 * np.log10(1 + rel), x["plx"] * (1 - h))
    high = absolute(x["G"] - 2.5 * np.log10(1 - rel), x["plx"] * (1 + h))
    require(low.min() > 6 and high.max() < 13.5, "MLR on entire set")
    scale = x["u"] * np.sqrt(x["mt"] / mass(low).sum(axis=1))
    # Secant upper bound on (1+b.z)**1.5 for ||z|| <= radius.
    left, right = (1 - h) ** 1.5, (1 + h) ** 1.5
    intercept = (left + right) / 2
    slope = (right - left) / (2 * h)
    require((intercept - slope * h).min() > 0, "positive secant")
    lower, upper = np.zeros_like(mu), 1 / intercept
    for _ in range(46):
        t = (lower + upper) / 2
        normal = a - (t * slope)[:, None, None] * b
        ok = 1 - t * intercept >= radius * length(normal)
        lower, upper = np.where(ok, t, lower), np.where(ok, upper, t)
    floor = scale * lower
    # Simpler bound allowing the two motion and distance extremes separately.
    box = scale * np.maximum(0, 1 - radius * length(a)) / right
    require((floor + 1e-12 >= box).all(), "independent envelope")
    # A direction minimizing the linear proxy, evaluated in the *actual*
    # nonlinear measurement function. This checks units, signs and the bound.
    normal = a - (lower * slope)[:, None, None] * b
    z = -radius * normal / length(normal)[:, None, None]
    dp, da, db, df = np.moveaxis(np.einsum("nsij,nsj->nsi", chol, z), -1, 0)
    w = remeasure(x, x["p"] + dp, df)
    xa, xb = diff(rot, x["a"] + da, x["b"] + db)
    truth = w["factor"] * np.hypot(xa, xb)
    actual = (xa * x["ax"] + xb * x["ay"]) / mu**2
    witness = np.maximum(0, actual) / (intercept + slope * (w["plx"] / x["plx"] - 1))
    err = abs(witness - lower)
    require(err.max() < 1e-10 and (truth + 1e-10 >= floor).all(), "support check")
    require((x["u"] + 1e-10 >= floor).all(), "zero error must be allowed")
    return floor, box, err, truth - floor, low, high


def run(x, out):
    rot = frame(x)
    maps = linear_maps(x, rot)
    table, columns = [], {"both_G_ge13": (x["G"] >= 13).all(axis=1).astype(int)}
    prev = x["u"]
    for r in (3, 5, 8):
        floor, box, err, gap, low, high = bound(x, rot, maps, r)
        require((floor <= prev + 1e-11).all(), "radius nesting")
        prev = floor
        columns[f"u_lower_r{r}"] = floor
        for j, name in enumerate(BINS):
            pick = x["bin"] == j
            rows = floor[pick]
            for factor in (1.0, 1.1):
                f = rows / np.sqrt(factor)
                g = box[pick] / np.sqrt(factor)
                require(
                    min(abs(f - 1.2).min(), abs(f - LIMIT).min()) > 1.0e-9, "threshold clearance"
                )
                faint = (x["G"][pick] >= 13).all(axis=1)
                table.append(
                    dict(
                        bin_au=name,
                        radius=r,
                        mass_factor=factor,
                        n=len(rows),
                        k12_lower=(f > 1.2).sum(),
                        ksqrt2_lower=(f > LIMIT).sum(),
                        box12=(g > 1.2).sum(),
                        boxsqrt2=(g > LIMIT).sum(),
                        faint_n=faint.sum(),
                        faint_k12_lower=(f[faint] > 1.2).sum(),
                        faint_ksqrt2_lower=(f[faint] > LIMIT).sum(),
                        MG_min=low[pick].min(),
                        MG_max=high[pick].max(),
                        witness_max_error=err[pick].max(),
                        min_slack=gap[pick].min() / np.sqrt(factor),
                    )
                )
    write(out, "error_bounds", table)
    write(
        out,
        "pair_bounds",
        [dict(row1=i, **{key: v[k] for key, v in columns.items()}) for k, i in enumerate(x["row"])],
    )
