"""Distributions, sampling intervals and fixed-member perturbation checks.

dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0. See README.md.
"""

import numpy as np
from scipy.stats import binomtest

from catalog import (
    BINS,
    absolute,
    bin_id,
    locus,
    poisson_ref,
    require,
    rng,
    select,
    variants,
    write,
)
from physics import (
    ARCSEC,
    K,
    LIMIT,
    delta,
    diff,
    draw_errors,
    frame,
    hard_cut,
    mass,
    observed,
    remeasure,
)

LEVELS = (1.2, LIMIT)


def summary(u):
    n = len(u)
    k = (u > 1.2).sum()
    e = (u > LIMIT).sum()
    require(np.isfinite(u).all(), "non-finite u")
    return dict(
        n=n,
        median=np.median(u) if n else None,
        k12=k,
        f12=k / n if n else None,
        ksqrt2=e,
        fsqrt2=e / n if n else None,
    )


def measure(u):
    return np.stack(
        [np.median(u, axis=1), (u > 1.2).mean(axis=1), (u > LIMIT).mean(axis=1)], axis=-1
    )


def pairs_bootstrap(u, rand, nboot=5000):
    boot = []
    for start in range(0, nboot, 100):
        v = rand.choice(u, (min(100, nboot - start), len(u)))
        boot.append(measure(v))
    return np.concatenate(boot)


def sky(ra, dec):
    i = np.floor(ra % 360 / 30).astype(int)
    j = np.floor(3 * (1 + np.sin(np.deg2rad(dec)))).astype(int)
    return i + 12 * np.clip(j, 0, 5)


def block_bootstrap(u, region, rand, nboot=2000):
    groups = [u[region == i] for i in range(72)]
    boot = []
    for blocks in rand.integers(0, 72, (nboot, 72)):
        a = np.concatenate([groups[j] for j in blocks])
        if len(a):
            boot.append(measure(a[None, :])[0])
    return np.asarray(boot)


def intervals(x, out):
    rows = []
    for j, b in enumerate(BINS):
        take = x["bin"] == j
        u = x["u"][take]
        require(len(u) > 0, "no P data for " + b)
        region = sky(x["ra"][take, 0], x["dec"][take, 0])
        boot = pairs_bootstrap(u, rng(1, j, 0))
        block = block_bootstrap(u, region, rng(1, j, 1))
        row = dict(
            bin_au=b,
            **summary(u),
            npatches=len(np.unique(region)),
            pair_reps=len(boot),
            sky_reps=len(block),
        )
        for r, label in enumerate(("median", "f12", "fsqrt2")):
            for v, unit in ((boot, "pair"), (block, "sky")):
                key = label + "_" + unit
                row[key + "_se"] = np.std(v[:, r], ddof=1)
                row[key + "_lo"], row[key + "_hi"] = np.quantile(v[:, r], [0.025, 0.975])
            if r:
                ci = binomtest(int((u > LEVELS[r - 1]).sum()), len(u)).proportion_ci()
                row[label + "_exact_lo"], row[label + "_exact_hi"] = ci
        rows.append(row)
    write(out, "observed", rows)
    return rows


def perturb(x, j, reps=512):
    """Hold membership fixed. Crossing counts include both directions."""
    rand = rng(3, j)
    rot = frame(x)
    totals = dict(
        draws=0,
        invalid_MLR=0,
        leaves_MG_cut=0,
        leaves_CMD=0,
        leaves_distance=0,
        leaves_parallax_snr=0,
        leaves_bin=0,
        below=0,
        to_bin1=0,
        to_bin2=0,
        to_bin3=0,
        above=0,
    )
    stats = {
        k: []
        for k in (
            "sigma_plx",
            "sigma_d",
            "sigma_s",
            "sigma_dv",
            "sigma_mt",
            "sigma_u",
            "u_q025",
            "u_q975",
            "valid",
            "f12",
            "fsqrt2",
        )
    }
    for label in ("12", "sqrt2"):
        totals.update(
            {"up_" + label: 0, "down_" + label: 0, "above_" + label: 0, "stable95_" + label: 0}
        )
    for start in range(0, len(x["s"]), 128):
        part = slice(start, start + 128)
        z = select(x, part)
        dp, da, db, df = draw_errors(z, rand, reps)
        p = z["p"] + dp
        w = remeasure(z, p, df)
        a, b = diff((rot[0][part], rot[1][part]), z["a"] + da, z["b"] + db)
        w["dv"] = K * np.hypot(a, b) / w["plx"]
        u = w["u"] = w["dv"] / w["vc"]
        valid = np.isfinite(u)
        totals["draws"] += u.size
        totals["invalid_MLR"] += (~valid).sum()
        totals["leaves_MG_cut"] += ((w["mg"] < 6.2) | (w["mg"] > 10.8)).any(axis=2).sum()
        totals["leaves_CMD"] += (abs(w["mg"] - locus(z["color"])) > 0.6).any(axis=2).sum()
        totals["leaves_distance"] += (w["d"] > 200).sum()
        totals["leaves_parallax_snr"] += (p / z["ep"] <= 50).any(axis=2).sum()
        totals["leaves_bin"] += (w["bin"] != j).sum()
        for kk, key in enumerate(("below", "to_bin1", "to_bin2", "to_bin3", "above"), -1):
            totals[key] += (w["bin"] == kk).sum()
        for k in ("plx", "d", "s", "dv", "mt", "u"):
            stats["sigma_" + k].append(np.nanstd(w[k], axis=0, ddof=1))
        low, high = np.nanquantile(u, [0.025, 0.975], axis=0)
        stats["u_q025"].append(low)
        stats["u_q975"].append(high)
        stats["valid"].append(valid.sum(axis=0))
        for threshold, label in zip(LEVELS, ("12", "sqrt2")):
            above = u > threshold
            real = z["u"] > threshold
            frac = above.sum(axis=0) / valid.sum(axis=0)
            stats["f" + label].append(frac)
            totals["up_" + label] += (above & ~real).sum()
            totals["down_" + label] += (~above & valid & real).sum()
            totals["above_" + label] += above.sum()
            totals["stable95_" + label] += (real & (frac >= 0.95)).sum()
    require(totals["draws"] == len(x["s"]) * reps, "perturbation denominator")
    return totals, {k: np.concatenate(v) for k, v in stats.items()}


def sensitivity(x):
    u = x["u"]
    yield "P", u
    yield "local_components", np.hypot(delta(x["a"]), delta(x["b"])) * K / x["plx"] / x["vc"]
    for curve in ("upper", "lower", "Banik"):
        mt = mass(x["mg"], curve).sum(axis=1)
        yield "MLR_" + curve, u * np.sqrt(x["mt"] / mt)
    # A second interpretation of the rounded mass endpoints. Missing rows
    # are counted explicitly and deltas use the same members on both sides.
    m = mass(x["mg"], "upper")
    valid = ((m > 0.12) & (m < 0.77)).all(axis=1)
    yield "upper_mass_guard", np.where(valid, u * np.sqrt(x["mt"] / m.sum(axis=1)), np.nan)
    for factor in (0.9, 1.1):
        yield "M_times_" + str(factor), u / np.sqrt(factor)
    plx = x["p"][:, 0]
    mt = mass(absolute(x["G"], plx)).sum(axis=1)
    yield "primary_plx", u * (x["plx"] / plx) ** 1.5 * np.sqrt(x["mt"] / mt)
    # Continuous |V_r| <= 50. These are pointwise envelopes, not a global shift.
    along, normal = [x[k] * K / x["plx"] / x["vc"] for k in ("ax", "ay")]
    yield "RV_low", np.hypot(np.maximum(abs(along) - x["rv50"], 0), normal)
    yield "RV_high", np.hypot(abs(along) + x["rv50"], normal)


def describe(x, out):
    """Per-pair estimates and the diagnostics behind the tables."""
    rows, diagnostics, perturbations, tests, histogram = [], [], [], [], []
    x["rv50"] = 100 * np.sin(ARCSEC * x["theta"] / 2) / x["vc"]
    for j, b in enumerate(BINS):
        q = select(x, x["bin"] == j)
        n = len(q["s"])
        total, err = perturb(q, j)
        perturbations.append(dict(bin_au=b, pairs=n, **total))
        pp, pm, score, orbit = hard_cut(q, q["p"], q["a"], q["b"], q["G"])
        z = delta(q["p"]) / np.linalg.norm(q["ep"], axis=1)
        diagnostics.append(
            dict(
                bin_au=b,
                quantity="selection",
                n=n,
                min=None,
                q16=None,
                median=None,
                q84=None,
                q95=None,
                q99=None,
                max=None,
                parallax_fail=(~pp).sum(),
                pm_fail=(~pm).sum(),
                pm_score_gt_minus4=(score > -4).sum(),
                plx1_bin_changes=(bin_id(1000 * q["theta"] / q["p"][:, 0]) != j).sum(),
            )
        )
        quantities = dict(
            d_pc=q["d"],
            s_au=q["s"],
            theta_arcsec=q["theta"],
            p_mas=q["plx"],
            M_solar=q["mt"],
            g_over_a0=q["accel"],
            dv_kms=q["dv"],
            vc_kms=q["vc"],
            u=q["u"],
            R=q["R"],
            RV50_du=q["rv50"],
            z_parallax=z,
            abs_z_parallax=abs(z),
            score_pm=score,
            pm_orbit_over_mu_c=orbit * K / q["plx"] / q["vc"],
            **{k: v for k, v in err.items() if k.startswith("sigma_")},
        )
        for k, v in quantities.items():
            quantiles = np.quantile(v, [0, 0.16, 0.5, 0.84, 0.95, 0.99, 1])
            diagnostics.append(
                dict(
                    bin_au=b,
                    quantity=k,
                    n=n,
                    **dict(zip(("min", "q16", "median", "q84", "q95", "q99", "max"), quantiles)),
                    parallax_fail=None,
                    pm_fail=None,
                    pm_score_gt_minus4=None,
                    plx1_bin_changes=None,
                )
            )
        for label, v in sensitivity(q):
            ok = np.isfinite(v)
            u = q["u"][ok]
            w = v[ok]
            tests.append(
                dict(
                    bin_au=b,
                    mode=label,
                    input_n=n,
                    invalid=(~ok).sum(),
                    **summary(w),
                    delta_median=np.median(w) - np.median(u),
                    delta_f12=(w > 1.2).mean() - (u > 1.2).mean(),
                    new12=((w > 1.2) & (u <= 1.2)).sum(),
                    lost12=((w <= 1.2) & (u > 1.2)).sum(),
                    max_abs_du=abs(w - u).max(),
                )
            )
        # Right closed bins give exact threshold sums at 1.2 and sqrt(2).
        edges = np.r_[-np.inf, np.arange(1, 15) / 10, LIMIT, np.arange(15, 31) / 10, np.inf]
        for lo, hi in zip(edges[:-1], edges[1:]):
            k = ((q["u"] > lo) & (q["u"] <= hi)).sum()
            histogram.append(dict(bin_au=b, lo_open=lo, hi_closed=hi, k=k, n=n, fraction=k / n))
        for i, u in enumerate(q["u"]):
            rows.append(
                dict(
                    bin_au=b,
                    row1=q["row"][i],
                    source_id1=q["id"][i, 0],
                    source_id2=q["id"][i, 1],
                    theta_arcsec=q["theta"][i],
                    d_pc=q["d"][i],
                    s_au=q["s"][i],
                    MG1=q["mg"][i, 0],
                    MG2=q["mg"][i, 1],
                    m1=q["m"][i, 0],
                    m2=q["m"][i, 1],
                    v_kms=q["dv"][i],
                    vc_kms=q["vc"][i],
                    u=u,
                    above12=int(u > 1.2),
                    above_sqrt2=int(u > LIMIT),
                    R=q["R"][i],
                    PM_score=score[i],
                    RV50_du=q["rv50"][i],
                    **{k: v[i] for k, v in err.items()},
                )
            )
    write(out, "pairs", rows)
    write(out, "diagnostics", diagnostics)
    write(out, "perturb", perturbations)
    write(out, "sensitivity", tests)
    write(out, "histogram", histogram)


def analysis(c, shifted, out):
    c.update(observed(c))
    v, sv = variants(c), variants(shifted)
    sample = select(c, v["P"])
    rows = []
    for j, b in enumerate(BINS):
        for k, t in v.items():
            u = c["u"][t & (c["bin"] == j)]
            sh = (sv[k] & (shifted["bin"] == j)).sum()
            ci = binomtest(int((u > 1.2).sum()), len(u)).proportion_ci()
            rows.append(
                dict(
                    bin_au=b,
                    rule=k,
                    **summary(u),
                    f12_exact_lo=ci.low,
                    f12_exact_hi=ci.high,
                    shift=sh,
                    **poisson_ref(len(u), sh),
                )
            )
    write(out, "variants", rows)
    write(
        out,
        "R_rejected",
        [
            dict(
                bin_au=BINS[c["bin"][i]],
                row1=c["row"][i],
                source_id1=c["id"][i, 0],
                source_id2=c["id"][i, 1],
                R=c["R"][i],
                u=c["u"][i],
            )
            for i in np.flatnonzero(~v["P"])
        ],
    )
    tab = intervals(sample, out)
    describe(sample, out)
    return sample, tab
