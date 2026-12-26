"""Exploratory photometric diagnostic. Threshold and strata are post hoc.

Compute one contrast within observed cells. Neither conditioning nor
permutation accounts for the selection of this diagnostic after inspection.
dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import numpy as np
from scipy.stats import binomtest, hypergeom

from catalog import BINS, locus, require, rng, write
from observed import sky, summary
from physics import delta


def define(x):
    # Difference in vertical CMD residuals cancels the adopted distance.
    D = abs(delta(x["G"]) - delta(locus(x["color"])))
    require(
        np.max(abs(D - abs(delta(x["mg"] - locus(x["color"]))))) < 1e-12, "distance cancellation"
    )
    bins = np.stack(
        [
            x["bin"],
            (x["d"] > 100).astype(int) + (x["d"] > 150),
            x["theta"] >= 4,
            np.searchsorted([8, 9.5], x["mg"][:, 0], side="right"),
            delta(x["G"]) >= 1.5,
            x["fb"].min(axis=1) >= 50,
        ],
        axis=1,
    )
    levels, cell = np.unique(bins, axis=0, return_inverse=True)
    return D, levels, cell.ravel()


def counts(x, D):
    for j, b in enumerate(BINS):
        for group, flag in (
            ("D_le_0.3", D <= 0.3),
            ("D_gt_0.3", D > 0.3),
            ("d_le_100", x["d"] <= 100),
            ("d_gt_100", x["d"] > 100),
            ("both_G_ge13", x["G"].min(axis=1) >= 13),
            ("any_G_lt13", x["G"].min(axis=1) < 13),
        ):
            u = x["u"][(x["bin"] == j) & flag]
            row = summary(u)
            for k in ("12", "sqrt2"):
                ci = binomtest(row["k" + k], len(u)).proportion_ci()
                row["lo_" + k], row["hi_" + k] = ci
            yield dict(bin_au=b, group=group, **row)


def compare_weights(ok, high, fast, cell, count):
    w = np.bincount(cell, weights=ok, minlength=count)
    h = np.bincount(cell, weights=ok * high, minlength=count)
    k = np.bincount(cell, weights=ok * fast, minlength=count)
    a = np.bincount(cell, weights=ok * high * fast, minlength=count)
    f = h / np.maximum(w, 1)
    matched = (h > 0) & (w > h)
    weight = f * (w - h)
    den = weight.sum()
    if den == 0:
        return None
    low = ((k - a) * f).sum() / den
    top = (a * (1 - f)).sum() / den
    return dict(
        n_low=int((w - h)[matched].sum()),
        n_high=int(h[matched].sum()),
        k_low=int((k - a)[matched].sum()),
        k_high=int(a[matched].sum()),
        low=low,
        high=top,
        gap=top - low,
    )


def robustness(x, levels, D, cell, out):
    fast = x["u"] > 1.2
    region = sky(x["ra"][:, 0], x["dec"][:, 0])
    clean = (x["theta"] >= 4) & (x["fb"].min(axis=1) >= 50) & (x["fr"].min(axis=1) >= 50)
    # Fixed cell definitions. Recalculate support and weights on each resample.
    rand = rng(5, 2)
    draws = rand.multinomial(72, np.ones(72) / 72, size=2000)
    checks = []
    for j, b in enumerate((*BINS, "all")):
        incl = x["bin"] == j if b != "all" else np.ones(len(D), bool)
        for tag, ok, cut in (
            ("base", incl, 0.3),
            ("clean", incl & clean, 0.3),
            ("D20", incl, 0.2),
            ("D40", incl, 0.4),
        ):
            high = D > cut
            obs = compare_weights(ok, high, fast, cell, len(levels))
            if obs is None:
                raise ValueError("no eligible overlap")
            vals = []
            for mult in draws:
                w = compare_weights(ok * mult[region], high, fast, cell, len(levels))
                if w is not None:
                    vals.append(w["gap"])
            low, top = np.quantile(vals, [0.025, 0.975])
            checks.append(
                dict(
                    bin_au=b,
                    check=tag,
                    cut=cut,
                    total=len(x["bin"][incl]),
                    eligible=ok.sum(),
                    raw_low=(ok & ~high).sum(),
                    raw_high=(ok & high).sum(),
                    raw_fast_low=(ok & ~high & fast).sum(),
                    raw_fast_high=(ok & high & fast).sum(),
                    **obs,
                    sky_valid=len(vals),
                    gap_se=np.std(vals, ddof=1),
                    gap_lo=low,
                    gap_hi=top,
                )
            )
    write(out, "photo_robust", checks)
    return checks


def diagnostic(x, simulated, out):
    D, levels, cell = define(x)
    write(out, "subgroups", counts(x, D))
    # Keep the original observed cell and group for each template.
    u = x["u"]
    high = D > 0.30
    real = (u > 1.2).astype(int)
    rates = dict(observed=real)
    for label, (n, k) in simulated.items():
        # In "ideal" one template always fails when p1=p2 replaces the
        # measured parallaxes. Retain its zero count, do not impute a rate.
        if label == "ideal":
            continue
        require(n.min() > 0 and (k <= n).all(), "unrepresented template")
        rates[label] = k / n
    strata = []
    for i, lev in enumerate(levels):
        low, hi = (cell == i) & ~high, (cell == i) & high
        r = dict(
            cell=i,
            bin_au=BINS[lev[0]],
            distance_group=lev[1],
            theta_ge4=lev[2],
            MG1_group=lev[3],
            dG_ge1p5=lev[4],
            min_bp_snr_ge50=lev[5],
            n_low=low.sum(),
            n_high=hi.sum(),
            k_low=real[low].sum(),
            k_high=real[hi].sum(),
        )
        r["weight"] = r["n_low"] * r["n_high"] / (r["n_low"] + r["n_high"])
        for label, z in rates.items():
            r[label + "_low"] = z[low].mean() if low.any() else None
            r[label + "_high"] = z[hi].mean() if hi.any() else None
        strata.append(r)
    write(out, "cells", strata)
    sensitivity = robustness(x, levels, D, cell, out)
    contrast = []
    for b in (*BINS, "all"):
        all_rows = [r for r in strata if b == "all" or r["bin_au"] == b]
        both = [r for r in all_rows if r["weight"] > 0]
        weight = sum(r["weight"] for r in both)
        row = dict(
            bin_au=b,
            cells=len(all_rows),
            matched_cells=len(both),
            n=sum(r["n_low"] + r["n_high"] for r in all_rows),
            sum_weight=weight,
        )
        for k in ("n_low", "n_high", "k_low", "k_high"):
            row["matched_" + k] = sum(r[k] for r in both)
            row["excluded_" + k] = sum(r[k] for r in all_rows) - row["matched_" + k]
        for key in rates:
            for group in ("low", "high"):
                col = key + "_" + group
                row[col] = sum(r["weight"] * r[col] for r in both) / weight
            row[key + "_gap"] = row[key + "_high"] - row[key + "_low"]
        # Each simulated template rate has estimated variance p*(1-p)/(n-1)
        # conditional on n accepted repeats. Different templates are independent.
        coeff = np.zeros(len(real))
        for z in both:
            ix = cell == z["cell"]
            coeff[ix] = z["weight"] / weight * np.where(high[ix], 1 / z["n_high"], -1 / z["n_low"])
        for key, p in rates.items():
            require(abs(coeff @ p - row[key + "_gap"]) < 1.0e-10, "contrast cross-check")
            if key != "observed":
                n = simulated[key][0]
                require(n.min() > 1, "Monte Carlo variance")
                row[key + "_gap_MCse"] = np.sqrt((coeff**2) @ (p * (1 - p) / (n - 1)))
        ref = next(z for z in sensitivity if z["bin_au"] == b and z["check"] == "base")
        require(abs(ref["gap"] - row["observed_gap"]) < 1e-10, "contrast stratification")
        # The weighted contrast is (sum k_high - sum n_high*k/n)/sum weight.
        pmf = np.array([1.0])
        expected = 0.0
        for r in both:
            n1, n, k = r["n_high"], r["n_low"] + r["n_high"], r["k_low"] + r["k_high"]
            expected += n1 * k / n
            pmf = np.convolve(pmf, hypergeom.pmf(np.arange(min(n1, k) + 1), n, n1, k))
        t = row["matched_k_high"]
        require(
            abs(pmf.sum() - 1) < 1e-10
            and abs((t - expected) / weight - row["observed_gap"]) < 1e-10,
            "conditional test",
        )
        row["expected_k_high"] = expected
        row["conditional_two_sided"] = min(1.0, 2 * min(pmf[: t + 1].sum(), pmf[t:].sum()))
        contrast.append(row)
    write(out, "contrast", contrast)
    for label, (n, k) in simulated.items():
        require(n.sum() > 0, label)
    write(
        out,
        "template_rates",
        [
            dict(
                row1=x["row"][i],
                cell=cell[i],
                D_mag=D[i],
                **{
                    label + suffix: z[i]
                    for label, pair in simulated.items()
                    for suffix, z in zip(("_n", "_k12"), pair)
                },
            )
            for i in range(len(cell))
        ],
    )
    return contrast
