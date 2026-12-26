"""Exploratory inversion of the frozen thermal prediction bands.

Fixed members. Multipliers apply to the *estimated* total mass, not the
true mass in the synthetic orbits. Formula and proof in notes.md.
dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import numpy as np

from catalog import BINS, require, write


def window(u, lower, upper, kmin, kmax):
    n = len(u)
    descending = np.sort(u)[::-1]
    mid = np.median(u)
    amin, amax = (mid / upper) ** 2, (mid / lower) ** 2
    bmin = (descending[kmax] / 1.2) ** 2 if kmax < n else 0.0
    bmax = (descending[kmin - 1] / 1.2) ** 2 if kmin else np.inf
    jointly = max(amin, bmin) <= amax and max(amin, bmin) < bmax
    return amin, amax, bmin, bmax, jointly


def stress(u, r):
    kmin, kmax = r["k12_lo"], r["k12_hi"]
    lower, upper = r["median_lo"], r["median_hi"]
    a, b, c, d, attainable = window(u, lower, upper, kmin, kmax)
    require(not attainable and c > b and lower < 1.2, "expected disjoint thermal windows")
    ranked = np.sort(u)[::-1]
    h = np.count_nonzero(ranked > 1.2 * np.sqrt(b))
    # Numerically realize the exact mathematical construction with a tiny
    # slack toward the interior of each interval (avoids equality at 1.2).
    factors = np.full_like(ranked, b * (1 - 1e-12))
    factors[kmax:h] = (ranked[kmax:h] / 1.2) ** 2 * (1 + 1e-12)
    scaled = ranked / np.sqrt(factors)
    require(
        np.count_nonzero(scaled > 1.2) == kmax and lower <= np.median(scaled) <= upper,
        "row-wise construction",
    )
    require(abs(factors.max() / factors.min() - c / b) < 1e-9, "spread")
    # Check both endpoints using a direct count (distinct order stats).
    for f, below, above in ((c, kmax + 1, kmax), (d, kmin, kmin - 1)):
        left = (u / np.sqrt(f * (1 - 1e-9)) > 1.2).sum()
        right = (u / np.sqrt(f * (1 + 1e-9)) > 1.2).sum()
        require((left, right) == (below, above), "strict threshold")
    return dict(
        bin_au=r["bin_au"],
        tests=r["tests"],
        n=len(u),
        median_lambda_min=a,
        median_lambda_max=b,
        tail_lambda_min=c,
        tail_lambda_max_open=d,
        intersect=int(attainable),
        k_at_median_lambda_max=h,
        allowed_k=kmax,
        min_rows_above_median_lambda_max=h - kmax,
        min_spread=c / b,
        constructed_median=np.median(scaled),
        constructed_k=(scaled > 1.2).sum(),
        constructed_spread=factors.max() / factors.min(),
    )


def invert(x, predictions, out):
    rows = []
    for r in predictions:
        if r["model"] == "thermal":
            u = x["u"][x["bin"] == BINS.index(r["bin_au"])]
            rows.append(stress(u, r))
    write(out, "mass_window", rows)
    return rows
