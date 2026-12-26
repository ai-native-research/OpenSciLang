"""Pure-projection baselines and finite-n comparisons. No catalogue fitting.

dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
"""

import numpy as np
from scipy.stats import beta, binom, qmc

from catalog import BINS, require, rng, write
from physics import LIMIT

MODELS = (
    ("thermal", 1, -1.0),
    ("uniform", 0, -1.0),
    ("circular", None, -1.0),
    ("thermal_steep", 1, -1.5),
)


def project(e, E, cospsi, phi):
    """a=GM=1. x along projected separation, y perpendicular to it.

    Position direction (sin psi, 0, cos psi). The in-plane tangent is a
    random unit vector perpendicular to the position. Phase weights, if
    needed, are applied by the caller. A large g means s/a is large.
    """
    r = 1.0 - e * np.cos(E)
    sinpsi = np.sqrt(1.0 - cospsi * cospsi)
    g = r * sinpsi
    vr = e * np.sin(E) / r
    vt = np.sqrt(1.0 - e * e) / r
    ux = np.sqrt(g) * (vr * sinpsi + vt * cospsi * np.cos(phi))
    uy = np.sqrt(g) * vt * np.sin(phi)
    return ux, uy, g, r


def kepler(e, mean):
    """Bisection for the injection only, no time weights."""
    lo, hi = mean - e, mean + e
    for _ in range(43):
        E = 0.5 * (lo + hi)
        left = E - e * np.sin(E) < mean
        lo, hi = np.where(left, E, lo), np.where(left, hi, E)
    require(np.max(abs(E - e * np.sin(E) - mean)) < 1e-12, "Kepler residual")
    return E


def draw_orbits(random, shape, model):
    a, b, c, d = random.random((4, *shape))
    e = 0.999 * np.sqrt(a)
    if model == "uniform":
        e = 0.999 * a
    elif model == "circular":
        e = np.zeros_like(a)
    E = kepler(e, 2 * np.pi * b)
    ux, uy, g, r = project(e, E, 2 * c - 1, 2 * np.pi * d)
    require(np.max(ux * ux + uy * uy) < 2, "projected bound")
    return ux, uy, g


def simulated_velocity(random, shape, model="thermal"):
    require(model in {m[0] for m in MODELS}, "orbit law")
    if model != "thermal_steep":
        return draw_orbits(random, shape, model)[:2]
    # Conditional gamma=-1.5 from rejection with probability sqrt(g/2).
    needed = np.prod(shape)
    xs, ys = [], []
    while needed:
        a, b, g = draw_orbits(random, (2 * needed,), "thermal")
        use = np.flatnonzero(random.random(g.shape) < np.sqrt(g / 2))[:needed]
        xs.append(a[use])
        ys.append(b[use])
        needed -= len(use)
    return np.concatenate(xs).reshape(shape), np.concatenate(ys).reshape(shape)


def median_probs(n, alpha):
    # Order k transformed by the CDF is Beta(k,n+1-k).
    k1, k2 = (n + 1) // 2, (n + 2) // 2
    return (beta.ppf(alpha / 2, k1, n + 1 - k1), beta.ppf(1 - alpha / 2, k2, n + 1 - k2))


def bands(model, data):
    for j, obs in enumerate(data):
        for ntests in (1, 6) if model == "thermal" else (1,):
            yield j, ntests, 0.05 / ntests, obs["n"]


def weighted(block, alpha, gamma, probs):
    e = 0.999 * block[:, 0] ** (1.0 / (alpha + 1.0)) if alpha is not None else 0.0
    ux, uy, g, r = project(e, 2 * np.pi * block[:, 1], 2 * block[:, 2] - 1, 2 * np.pi * block[:, 3])
    u = np.hypot(ux, uy)
    require(np.max(u) < LIMIT and (alpha is not None or np.max(u) <= 1), "upper bound")
    w = r * g ** (-1.0 - gamma)
    order = np.argsort(u)
    cdf = np.cumsum(w[order])
    index = np.searchsorted(cdf, np.asarray(probs) * cdf[-1])
    return np.r_[np.sum(w[u > 1.2]) / w.sum(), u[order[index]]]


def state(val, lower, upper):
    return "low" if val < lower else ("high" if val > upper else "inside")


def predictions(data, out):
    result, batches = [], []
    for code, (model, alpha, gamma) in enumerate(MODELS):
        cases = list(bands(model, data))
        probs = [0.5] + [q for _, _, a, n in cases for q in median_probs(n, a)]
        estimates = []
        for k in range(16):
            src = qmc.Sobol(4, scramble=True, seed=rng(2, code, k))
            row = weighted(src.random_base2(18), alpha, gamma, probs)
            estimates.append(row)
            batches.append(dict(model=model, batch=k, size=2**18, median=row[1], f12=row[0]))
        avg, se = np.mean(estimates, axis=0), np.std(estimates, axis=0, ddof=1) / 4
        p, med = avg[:2]
        dp, dm = se[:2]
        for i, (j, nt, a, n) in enumerate(cases):
            obs = data[j]
            sl = slice(2 + 2 * i, 4 + 2 * i)
            qlo, qhi = avg[sl]
            elo, ehi = se[sl]
            low, high = qlo - 3 * elo, qhi + 3 * ehi
            l0, h0 = binom.ppf([a / 2, 1 - a / 2], n, p)
            kl, kh = binom.ppf([a / 2, 1 - a / 2], n, [max(0, p - 3 * dp), min(1, p + 3 * dp)])
            result.append(
                dict(
                    model=model,
                    gamma=gamma,
                    bin_au=BINS[j],
                    n=n,
                    tests=nt,
                    alpha=a,
                    pred_median=med,
                    numeric_se_median=dm,
                    obs_median=obs["median"],
                    diff_median=obs["median"] - med,
                    median_lo_raw=qlo,
                    median_hi_raw=qhi,
                    median_lo_se=elo,
                    median_hi_se=ehi,
                    median_lo=low,
                    median_hi=high,
                    median_result=state(obs["median"], low, high),
                    pred_f12=p,
                    numeric_se_f12=dp,
                    pred_k12=p * n,
                    obs_k12=obs["k12"],
                    diff_f12=obs["f12"] - p,
                    k12_lo_raw=int(l0),
                    k12_hi_raw=int(h0),
                    k12_lo=int(kl),
                    k12_hi=int(kh),
                    f12_lo=kl / n,
                    f12_hi=kh / n,
                    f12_result=state(obs["k12"], kl, kh),
                )
            )
    write(out, "predictions", result)
    write(out, "sobol", batches)
    return result
