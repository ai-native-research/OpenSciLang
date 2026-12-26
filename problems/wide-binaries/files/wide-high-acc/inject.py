"""Conditional synthetic repeats on the selected stars, with matched draws.

This does not regenerate the parent sample, the R score, colour, image
diagnostics or the sky survey. See plan.md and README.md.
dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import numpy as np

from catalog import BINS, locus, require, rng, write
from physics import (
    AU,
    K,
    YEAR,
    LIMIT,
    draw_errors,
    frame,
    hard_cut,
    mass,
    remeasure,
    rotate,
    speed,
    unrotate,
)
from projection import simulated_velocity
from observed import sky, summary

BATCHES, REPS = 16, 16
MODES = (
    "ideal",
    "formal",
    "twice",
    "logmass",
    "triple03",
    "triple10",
    "twins10",
    "dual03",
    "dual10",
    "guard03",
    "guard10",
    "uniform",
    "circular",
    "thermal_steep",
)
DEST = ("below", *BINS, "above")


def split_flux(g, q):
    """Exploratory: both inner stars must satisfy the same MLR at fixed q.

    Search in the fainter absolute magnitude. On the interval from equal
    light to just inside 13.5, m_faint/m_bright is strictly decreasing.
    """

    def host(second):
        return g - 2.5 * np.log10(1 - 10 ** (-0.4 * (second - g)))

    lo, hi = g + 2.5 * np.log10(2.0), np.full_like(g, 13.5 - 1e-9)
    require((lo < hi).all(), "empty flux bracket")
    valid = mass(hi) <= q * mass(host(hi))
    for _ in range(48):
        second = (lo + hi) * 0.5
        too_heavy = mass(second) > q * mass(host(second))
        lo, hi = np.where(too_heavy, second, lo), np.where(too_heavy, hi, second)
    first = host(second)
    require(np.max(abs(mass(second) / mass(first) - q)[valid]) < 1.0e-10, "dual masses")
    return 10 ** (-0.4 * (second - first)), valid


def inner(x, q, ell=None):
    """Split star 1 at fixed combined G. The hidden mass is q times the
    primary, not an extrapolation of the empirical relation for the secondary.
    """
    ell = q**4 if ell is None else ell
    primary_g = x["mg"][:, 0] + 2.5 * np.log10(1 + ell)
    m = mass(primary_g)
    require(np.isfinite(m).all(), "inner-host MLR")
    total = (1 + q) * m
    v = speed(total, 10.0)
    period = 2 * np.pi * 10 * AU / (v * 1000) / YEAR
    angle = np.pi * (34 / 12) / period
    response = 3 * (np.sin(angle) - angle * np.cos(angle)) / angle**3
    photo = v * abs(q / (1 + q) - ell / (1 + ell)) * response
    # The implied faint member may lie beyond the calibration. Count it.
    faint_g = primary_g - 2.5 * np.log10(ell)
    return total, photo, (faint_g >= 13.5) | (faint_g <= 6.0), q * m <= 0.12


def trial(x, rot, centre, batch, dual):
    """Common random numbers; every repeat replaces orbital motion."""
    size = REPS, len(x["s"])
    rand = rng(4, batch)
    thermal = simulated_velocity(rand, size)
    dp, da, db, df = draw_errors(x, rand, REPS)
    mult = np.exp(0.1 * rand.standard_normal(size))
    u0, z, phi = rand.random((3, *size))
    sin_i = np.sqrt(1 - (2 * z - 1) ** 2)
    px, py = sin_i * np.cos(2 * np.pi * phi), sin_i * np.sin(2 * np.pi * phi)
    for label in MODES:
        # Post-plan orbit checks use the same noise and stars. Uniform and
        # circular reuse the thermal angles. The steep law needs rejection.
        if label in ("uniform", "circular"):
            ux, uy = simulated_velocity(rng(4, batch), size, label)
        elif label == "thermal_steep":
            ux, uy = simulated_velocity(rng(4, batch, 1), size, label)
        else:
            ux, uy = thermal
        noise = 0 if label == "ideal" else (2 if label == "twice" else 1)
        requested = u0 < (0.03 if label.endswith("03") else (0.10 if label.endswith("10") else 0))
        q = 1 if label == "twins10" else 0.4
        is_dual = label.startswith(("dual", "guard"))
        active = requested & dual[1] if is_dual else requested
        mi, photo, faint, light = inner(x, q, dual[0] if is_dual else None)
        if label.startswith("guard"):
            active = active & ~light
        m1, m2 = np.where(active, mi, x["m"][:, 0]), x["m"][:, 1]
        mt = m1 + m2
        true_mass = mt * mult if label == "logmass" else mt
        conv = x["plx"] / K
        circular = speed(true_mass, x["s"]) * conv
        # Systemic motion is a proxy. The relative PM, not the arithmetic
        # mean, is the measured quantity. Use barycentric outer velocities.
        primary = -m2 / mt * circular
        secondary = m1 / mt * circular
        wobble = active * photo * conv
        across = []
        for c, axis, unit in zip(centre, (ux, uy), (px, py)):
            across.append(np.stack((c + primary * axis + wobble * unit, c + secondary * axis), -1))
        a, b = unrotate(rot, *across)
        a += noise * da
        b += noise * db
        plx = x["plx"][:, None] + noise * dp
        flx = df if noise else df * 0
        w = remeasure(x, plx, flx)
        pm1, pm2 = rotate(rot, a, b)
        u = np.hypot(pm1[..., 1] - pm1[..., 0], pm2[..., 1] - pm2[..., 0]) * w["factor"]
        if not noise:
            require(np.max(abs(u - np.hypot(ux, uy))) < 1e-10, "round-trip synthetic u")
            require(np.all(w["bin"] == x["bin"]), "noiseless bin")
        pp, pm, _, _ = hard_cut(x, plx, a, b, w["G"])
        mg, c = w["mg"], x["color"]
        # Fixed labels (incl. b,r flux S/N) already pass. Reapply all varying cuts.
        checks = dict(
            valid_MLR=np.isfinite(u),
            distance=w["d"] <= 200,
            plx_snr=(plx / x["ep"] > 50).all(axis=2),
            flux=(x["fg"] * (1 + flx) > 50).all(axis=2),
            non_WD=(mg <= 3.25 * c + 9.625).all(axis=2),
            MG=((mg >= 6.2) & (mg <= 10.8)).all(axis=2),
            CMD=(abs(mg - locus(c)) <= 0.6).all(axis=2),
            plx_match=pp,
            pm_match=pm,
        )
        yield label, w["bin"], u, requested, active, checks, faint, light


def repeats(u, mask):
    # n fluctuates slightly between the 256 simulated catalogues.
    n = mask.sum(axis=1)
    require(np.all(n > 0), "empty simulated bin")
    return np.stack(
        [
            n,
            np.nanmedian(np.where(mask, u, np.nan), axis=1),
            (mask & (u > 1.2)).sum(axis=1) / n,
            (mask & (u > LIMIT)).sum(axis=1) / n,
        ],
        -1,
    )


def summarize(x, groups, repeated):
    rows = []
    for (label, j, gate), pooled in groups.items():
        ref = summary(x["u"][x["bin"] == j])
        s = summary(np.concatenate(pooled))
        by_batch = np.array([list(summary(u).values()) for u in pooled])
        # Paired batch changes as well as the direct pooled differences.
        base = ("formal", j, gate)
        other = np.array([list(summary(u).values()) for u in groups[base]])
        diff = by_batch - other
        ref_sim = summary(np.concatenate(groups[base]))
        samples = np.concatenate(repeated[label, j, gate])
        q = dict(mode=label, bin_au=BINS[j], stage=gate, **s)
        for ix, key in enumerate(("n", "median", "f12", "fsqrt2")):
            col = ("n", "median", "k12", "f12", "ksqrt2", "fsqrt2").index(key)
            q[key + "_sim025"], q[key + "_sim975"] = np.quantile(samples[:, ix], [0.025, 0.975])
            if key == "n":
                continue
            q[key + "_MCse"] = by_batch[:, col].std(ddof=1) / np.sqrt(BATCHES)
            q[key + "_minus_formal"] = s[key] - ref_sim[key]
            q[key + "_change_MCse"] = diff[:, col].std(ddof=1) / np.sqrt(BATCHES)
            q[key + "_obs_minus_sim"] = ref[key] - s[key]
        rows.append(q)
    return rows


def sky_residuals(x, patches, groups, out):
    """Exploratory paired sky jackknife. One origin cell per template even
    when the observed and simulated final separation bins are different.
    """
    region = sky(x["ra"][:, 0], x["dec"][:, 0])

    def stats(v):
        return np.array([np.median(v), (v > 1.2).mean(), (v > LIMIT).mean()])

    records = []
    for (label, j, gate), blocks in patches.items():
        keep = x["bin"] == j
        obs, a = x["u"][keep], region[keep]
        sim = np.concatenate(groups[label, j, gate])
        b = np.concatenate(blocks)
        require(len(b) == len(sim), "region mapping")
        delta = stats(obs) - stats(sim)
        jack = np.stack([stats(obs[a != i]) - stats(sim[b != i]) for i in range(72)])
        err = np.sqrt(71 / 72 * np.sum((jack - jack.mean(axis=0)) ** 2, axis=0))
        for col, key in enumerate(("median", "f12", "fsqrt2")):
            records.append(
                dict(
                    mode=label,
                    bin_au=BINS[j],
                    stat=key,
                    n=len(obs),
                    n_sim=len(sim),
                    observed_minus_model=delta[col],
                    sky_jack_se=err[col],
                    leave_min=jack[:, col].min(),
                    leave_max=jack[:, col].max(),
                )
            )
    write(out, "residuals", records)


def inject(x, out):
    rot = frame(x)
    centre = [v.mean(axis=1) for v in rotate(rot, x["a"], x["b"])]
    counts, groups, repeated, patches = {}, {}, {}, {}
    region = sky(x["ra"][:, 0], x["dec"][:, 0]).astype(np.int8)
    simulated = {k: np.zeros((2, len(x["s"])), dtype=int) for k in MODES}
    dual = split_flux(x["mg"][:, 0], 0.4)
    light = inner(x, 0.4, dual[0])[3]
    write(
        out,
        "split",
        [
            dict(
                bin_au=b,
                templates=(x["bin"] == j).sum(),
                infeasible=((x["bin"] == j) & ~dual[1]).sum(),
                extra_guard=((x["bin"] == j) & dual[1] & light).sum(),
                median_light_ratio=np.median(dual[0][(x["bin"] == j) & dual[1]]),
            )
            for j, b in enumerate(BINS)
        ],
    )
    for batch in range(BATCHES):
        for label, dest, u, wanted, active, cuts, faint, light in trial(
            x, rot, centre, batch, dual
        ):
            ok = np.ones_like(active)
            stages = dict(
                all_draws=ok,
                requested=wanted,
                active=active,
                active_faint_beyond_MLR=active & faint,
                active_secondary_le_012=active & light,
            )
            for name, keep in cuts.items():
                if name == "pm_match":
                    before = ok
                stages["lost_" + name] = ok & ~keep
                ok = ok & keep
            stages.update(
                before_pm=before,
                active_before_pm=before & active,
                k12_before_pm=before & (u > 1.2),
                ksqrt2_before_pm=before & (u > LIMIT),
                passed=ok,
                active_passed=ok & active,
                k12_passed=ok & (u > 1.2),
                ksqrt2_passed=ok & (u > LIMIT),
            )
            in_range = ok & (dest >= 0) & (dest < 3)
            simulated[label][0] += in_range.sum(axis=0)
            simulated[label][1] += (in_range & (u > 1.2)).sum(axis=0)
            # Track origin, destination (including spill), and first losses.
            code = (x["bin"] * 5 + dest + 1).ravel()
            require(len(code) == REPS * len(x["s"]), "injection length")
            for key, mask in stages.items():
                a = counts.setdefault(label, {}).setdefault(key, np.zeros((3, 5), int))
                a += np.bincount(code[mask.ravel()], minlength=15).reshape(3, 5)
            for j in range(3):
                for name, kept in (("before_PM", before), ("after_PM", ok)):
                    keep = kept & (dest == j)
                    key = label, j, name
                    if name == "after_PM" and label in ("formal", "twice", "triple03", "triple10"):
                        patches.setdefault(key, []).append(
                            np.broadcast_to(region, keep.shape)[keep]
                        )
                    groups.setdefault(key, []).append(u[keep])
                    repeated.setdefault(key, []).append(repeats(u, keep))
    flows = []
    for label, t in counts.items():
        require(
            np.all(t["all_draws"].sum(axis=1) == np.bincount(x["bin"]) * REPS * BATCHES),
            "origin conservation",
        )
        losses = sum(v for k, v in t.items() if k.startswith("lost_"))
        require(np.array_equal(t["all_draws"], losses + t["passed"]), "injection cut flow")
        for i, b in enumerate(BINS):
            for j, d in enumerate(DEST):
                flows.append(
                    dict(mode=label, origin=b, destination=d, **{k: v[i, j] for k, v in t.items()})
                )
        for j in range(3):
            require(
                sum(map(len, groups[label, j, "after_PM"])) == t["passed"][:, j + 1].sum(),
                "final denominator",
            )
    rows = summarize(x, groups, repeated)
    sky_residuals(x, patches, groups, out)
    write(out, "injection_flow", flows)
    write(out, "injection", rows)
    for mode, (n, k) in simulated.items():
        group = [r for r in rows if r["mode"] == mode and r["stage"] == "after_PM"]
        require(
            n.sum() == sum(r["n"] for r in group) and k.sum() == sum(r["k12"] for r in group),
            "per-template totals",
        )
    return rows, simulated
