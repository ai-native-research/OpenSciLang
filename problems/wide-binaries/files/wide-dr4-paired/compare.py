"""Paired comparison on the fixed P sample. Python 3.12 and NumPy.
Run with directories for the locally fetched tables and a new output.
CC BY 4.0, dainuofei and OpenAI Codex (GPT-6).
"""

import argparse
import math
from collections import Counter
from pathlib import Path

import numpy as np
from match import BINS, CAPS, require, write
from pairdata import make

# The first two are logically identical after the reverse lookup checks.
MODELS = (
    "primary",
    "reverse",
    "reliable",
    "strict",
    "distance",
    "fill_only",
    "repair",
    "repair_distance",
    "agis",
    "agis_direct",
    "filled_only",
    "propagated_only",
    "omitted",
    "nss_used",
    "agis_no_nss",
)
TARGETS = ("all", *BINS)
SEED = 20261226


def select(r, model):
    stage = r["stage"]
    if model in ("primary", "reverse", "distance", "agis_direct"):
        return stage == "direct"
    if model in ("reliable", "strict"):
        return stage == "direct" and r["good" if model == "reliable" else "strict"]
    if model == "fill_only":
        return stage != "propagated"
    if model == "filled_only":
        return stage == "filled"
    if model == "propagated_only":
        return stage == "propagated"
    if model == "omitted":
        return stage != "direct"
    if model in ("repair", "repair_distance", "agis"):
        return True
    if model in ("nss_used", "agis_no_nss"):
        return r["tags"]["used_nss"] == (model == "nss_used")
    raise KeyError(model)


def which_u(model):
    if model in ("distance", "repair_distance"):
        return "u_revised_distance"
    if model in ("agis", "agis_direct"):
        return "u_agis"
    return "u_new"


def pvalue(k, m):
    """Twice the smaller exact Binomial(n,1/2) tail, capped at 1."""
    n = k + m
    return min(1.0, (2 * sum(math.comb(n, i) for i in range(min(k, m) + 1))) / (1 << n))


def transitions(a, b, cut):
    h = a > cut
    j = b > cut
    n = len(a)
    old = int(h.sum())
    new = int(j.sum())
    stay = int((h & j).sum())
    down, up = old - stay, new - stay
    return {
        "n": n,
        "old": old,
        "new": new,
        "low_both": n - stay - down - up,
        "up": up,
        "down": down,
        "high_both": stay,
        "retention": stay / old if old else None,
        "net": new - old,
        "net_pp": 100 * (new - old) / n if n else None,
    }


def center(x):
    if not len(x):
        return None
    return float(np.median(x))


def summary(work, out):
    stats = []
    tables = []
    scatter = []
    flow = []
    for target in TARGETS:
        base = [r for r in work if target == "all" or target == r["bin_au"]]
        all_old = np.array([r["u_old"] for r in base])
        for model in MODELS:
            rows = [r for r in base if select(r, model)]
            n = len(rows)
            x = np.array([r["u_old"] for r in rows])
            y = np.array([r[which_u(model)] for r in rows])
            med0, med1 = center(x), center(y)
            stats.append(
                {
                    "model": model,
                    "bin_au": target,
                    "n": n,
                    "old_median": med0,
                    "new_median": med1,
                    "medians_subtracted": None if not n else med1 - med0,
                    "median_change": center(y - x),
                    "median_abs_change": center(np.abs(y - x)),
                }
            )
            for label, cut in CAPS:
                v = transitions(x, y, cut)
                p = pvalue(v["down"], v["up"]) if model in ("primary", "repair") else None
                old_h = int((all_old > cut).sum())
                lost = len(base) - n
                floor = v["new"] - old_h
                tables.append(
                    dict(
                        model=model,
                        bin_au=target,
                        cut=label,
                        **v,
                        p=p,
                        p8=None if p is None else min(1.0, 8 * p),
                        full_n=len(base),
                        missing=lost,
                        old_full=old_h,
                        old_missing=old_h - v["old"],
                        net_min=floor,
                        net_max=floor + lost,
                    )
                )
            if model in ("primary", "repair"):
                for k, count in sorted(Counter(r["bin_new"] for r in rows).items()):
                    scatter.append({"model": model, "bin_au": target, "revised_bin": k, "n": count})
        last = len(base)
        for stage, rows in [
            ("P", base),
            ("matched", [r for r in base if select(r, "fill_only")]),
            ("measured", [r for r in base if select(r, "primary")]),
            ("reliable", [r for r in base if select(r, "reliable")]),
            ("strict", [r for r in base if select(r, "strict")]),
        ]:
            count = len(rows)
            flow.append(
                {
                    "bin_au": target,
                    "step": stage,
                    "n": count,
                    "lost": last - count,
                    "old12": sum(r["u_old"] > 1.2 for r in rows),
                    "old_sqrt2": sum(r["u_old"] > math.sqrt(2) for r in rows),
                    "n_excluded35": sum(r["excluded35"] for r in rows),
                }
            )
            last = count
    write(out, "flow", flow)
    write(out, "central", stats)
    write(out, "transitions", tables)
    write(out, "migration", scatter)


def bootstrap_median(values, sectors, weights, totals):
    # A repeated region gives equal integer weight to all of its original pairs.
    order = np.argsort(values, kind="stable")
    a = values[order]
    z = sectors[order]
    chunks = []
    for start in range(0, len(totals), 160):
        w = weights[start : start + 160, :]
        count = np.cumsum(w[:, z], axis=1, dtype=np.int32)
        n = totals[start : start + 160]
        require(np.array_equal(count[:, -1], n) and np.all(n > 0), "empty region sample")
        lo = (count > ((n - 1) // 2)[:, None]).argmax(axis=1)
        hi = (count > (n // 2)[:, None]).argmax(axis=1)
        chunks.append((a[lo] + a[hi]) * 0.5)
    result = np.concatenate(chunks)
    for i in (0, 1719, 4999):
        require(np.median(np.repeat(values, weights[i, sectors])) == result[i], "weighted median")
    return result


def blocks(work, out):
    rng = np.random.default_rng(SEED)
    sample = rng.integers(0, 72, (5000, 72))
    weights = np.stack([np.bincount(r, minlength=72) for r in sample])
    require(np.all(weights.sum(axis=1) == 72), "draws")
    report = []
    for model in ("primary", "repair"):
        for target in TARGETS:
            rows = [
                r for r in work if (target == "all" or r["bin_au"] == target) and select(r, model)
            ]
            sectors = np.array([r["sector"] for r in rows])
            x = np.array([r["u_old"] for r in rows])
            y = np.array([r["u_new"] for r in rows])
            totals = weights @ np.bincount(sectors, minlength=72)
            old, new, diff = [bootstrap_median(a, sectors, weights, totals) for a in (x, y, y - x)]
            vectors = {
                "old_median": old,
                "new_median": new,
                "medians_subtracted": new - old,
                "median_change": diff,
            }
            for label, cut in CAPS:
                h = x > cut
                j = y > cut
                prev, both, now = [
                    weights @ np.bincount(sectors[test], minlength=72) for test in (h, h & j, j)
                ]
                vectors["old_pct_" + label] = 100 * prev / totals
                vectors["new_pct_" + label] = 100 * now / totals
                vectors["net_pp_" + label] = 100 * (now - prev) / totals
                vectors["retention_" + label] = np.divide(
                    both, prev, out=np.full(5000, np.nan), where=prev > 0
                )
            for metric, v in vectors.items():
                count = np.isfinite(v).sum()
                a, b = np.nanquantile(v, [0.025, 0.975])
                report.append(
                    {
                        "model": model,
                        "bin_au": target,
                        "metric": metric,
                        "n_blocks": len(set(sectors)),
                        "n_draws": int(count),
                        "low": float(a),
                        "high": float(b),
                    }
                )
    write(out, "blocks", report)


def subgroups(work, out):
    names = tuple(work[0]["tags"])
    results = []
    for cohort in ("primary", "repair"):
        inc = [r for r in work if select(r, cohort)]
        flags = {k: [r for r in inc if r["tags"][k]] for k in names}
        for kind in sorted({r["resolved_type"] for r in work}):
            flags["resolved_" + kind] = [r for r in inc if r["resolved_type"] == kind]
        for key, rows in flags.items():
            for label, cut in CAPS:
                x, y, z = (np.array([r[k] for r in rows]) for k in ("u_old", "u_new", "u_agis"))
                results.append(
                    dict(
                        sample=cohort,
                        tag=key,
                        cut=label,
                        **transitions(x, y, cut),
                        agis=int(sum(z > cut)),
                        from_agis_down=int(sum((z > cut) & (y <= cut))),
                        from_agis_up=int(sum((z <= cut) & (y > cut))),
                    )
                )
    write(out, "subgroups", results)
    attribution = []
    for k in (
        "all",
        "used_nss",
        "used_acc",
        "used_orbit",
        "used_multiple",
        "agis_origin",
        "no_trajectory",
        "excluded35",
    ):
        a = [r for r in work if k == "all" or r["tags"][k]]
        for label, cut in CAPS:
            cells = Counter(tuple(int(r[t] > cut) for t in ("u_old", "u_agis", "u_new")) for r in a)
            for i in range(8):
                triplet = ((i >> 2) & 1, (i >> 1) & 1, i & 1)
                attribution.append(
                    {
                        "tag": k,
                        "cut": label,
                        "old": triplet[0],
                        "agis": triplet[1],
                        "consolidated": triplet[2],
                        "n": cells[triplet],
                    }
                )
    write(out, "three_way", attribution)


def sensitivities(work, out):
    # Sharp bounds on the number of high pairs as a function of the threshold.
    table = []
    for g in ("primary", "repair", "agis"):
        s = [r for r in work if select(r, g)]
        a = np.array([z["u_old"] for z in s])
        b = np.array([z[which_u(g)] for z in s])
        thresholds = np.unique(np.r_[1.0, 1.2, math.sqrt(2), 2.0, a, b])
        h = len(s) - np.searchsorted(np.sort(a), thresholds, side="right")
        j = len(s) - np.searchsorted(np.sort(b), thresholds, side="right")
        for lo, hi in ((1, 1.2), (1.2, math.sqrt(2)), (math.sqrt(2), 2)):
            u = (thresholds >= lo) & (thresholds <= hi)
            x = thresholds[u]
            d = (j - h)[u]
            table.append(
                {
                    "sample": g,
                    "low": lo,
                    "high": hi,
                    "n": len(s),
                    "min_net": int(d.min()),
                    "max_net": int(d.max()),
                    "first_min": float(x[d.argmin()]),
                    "first_max": float(x[d.argmax()]),
                }
            )
    write(out, "cutoffs", table)


def main(data, out):
    out.mkdir(exist_ok=False, parents=True)
    work = make(data, out)
    summary(work, out)
    subgroups(work, out)
    blocks(work, out)
    sensitivities(work, out)
    print("Complete", len(work), "pairs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    a = parser.parse_args()
    main(a.data, a.out)
