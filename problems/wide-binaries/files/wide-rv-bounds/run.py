"""Offline, deterministic RV feasibility study. Run after obtain.py. See README.md.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import argparse
import csv
from collections import Counter
from pathlib import Path

from catalogue import load, update
from model import (
    A,
    Evaluate,
    difference,
    limits,
    m,
    need,
    search,
    stars,
)

NO = set("FMDS")
ORDER = (
    "main",
    "left",
    "right",
    "delta",
    "rho0",
    "rho1",
    "point",
    "e1",
    "e3",
    "e5",
    "e5b",
    "b1",
    "single",
    "centre",
    "error",
    "drop_bad",
    "all_gamma",
)
IDX = ("x", "y", "b1", "c1", "b2", "c2", "f1", "f2")


def coordinates(t):
    ans = {k: float(x).hex() for k, x in zip(IDX, t, strict=True)}
    need(all(A(float.fromhex(ans[k])) == x for k, x in zip(IDX, t)), "round-trip")
    return ans


def write(out, name, rows):
    with (out / (name + ".csv")).open("x", encoding="ascii", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            need(row.keys() == rows[0].keys(), ("format", name))
            w.writerow(
                {
                    k: (format(float(v), ".10g") if isinstance(v, (float, A)) else v)
                    for k, v in row.items()
                }
            )


def sure(x):
    need(x > 0 or x <= 0, "undecided sign")
    return int(x > 0)


def components(p):
    (v, s), (w, t) = p
    return w - v, s + t


def free_systems(z):
    # All NSS gamma candidates, even if not adopted. Only LIA passing ESA's test.
    return tuple(t.nss or (t.lia if t.valid_lia else None) or t.single for t in z)


def regions(z):
    p = tuple(t.main for t in z)
    q = tuple(t.single for t in z)
    swapped = lambda i: tuple(
        None if s is None else (s[0], t[1]) if i == 0 else (t[0], s[1]) for s, t in zip(q, p)
    )
    return {
        "main": stars(p),
        "left": stars((p[0], None)),
        "right": stars((None, p[1])),
        "delta": difference(p),
        "rho0": difference(p, 0),
        "rho1": difference(p, 1),
        "point": stars(p, 0, 0),
        "e1": stars(p, 1, 0),
        "e3": stars(p, 3, 0),
        "e5": stars(p, 5, 0),
        "e5b": stars(p, 5),
        "b1": stars(p, 3, 1),
        "single": stars(q),
        "centre": stars(swapped(0)),
        "error": stars(swapped(1)),
        "drop_bad": stars(tuple(None if t.tag == "LIA" and not t.valid_lia else t.main for t in z)),
        "all_gamma": stars(free_systems(z)),
    }


SHORT = ("main", "left", "right", "delta", "single", "point")


def depth_case(E, state, lim):
    a = E.a
    x, y = state.point[:2]
    p, q, _, _ = a.parameters(x, y)
    d = 2 * a.yfac * y / (p + q)
    dist = m.D0 * a.sh * (1 / p + 1 / q) * (1 + d * d).sqrt()
    cap = next((v for v in (50, 100, 500, 1000) if lim and min(lim) < v), None)
    smin = m.D0 * a.sh * sum(1 / (t.p + 5 * t.e) for t in (a.l, a.r))
    within = int(float(648000 / m.PI / smin)) + 1
    need(smin * within > 648000 / m.PI, "pc test")

    def impossible(k):
        return int(search.Decision(a, 5, 11, cap=cap, depth=k).run() is None)

    return {
        "n4": len(lim),
        "limit": cap,
        "signed_depth": d,
        "r_au": dist,
        "exclude0": impossible(0),
        "exclude14": impossible(14),
        "pc_test": within,
        "exclude_pc": impossible(within) if dist > 648000 / m.PI else 0,
    }


def classify(j, E, z, witnesses, era, depth):
    ans = {}
    variants = regions(z)
    need(tuple(variants) == ORDER, "order")
    if era == "AGIS":
        variants = {k: variants[k] for k in SHORT}
    elif all(t.old for t in z):
        variants["dr3"] = stars(tuple(t.old for t in z))
    for cap, t in E.before.items():
        if t is not None and t != search.ZERO:
            name = "free" if cap is None else "cap50"
            witnesses.append(dict(era=era, row1=j, model=name, **coordinates(t)))
    for name, r in variants.items():
        label, state = E.run(r)
        ans[name] = label
        if name == "main":
            lim = [max(abs(v).upper() for v in pair) + E.dmax / 2 for pair in (r.left, r.right) if pair]
            if lim:
                need(min(lim) < 1000, "mean diagnostic cap")
                ans["cap1000_rv"] = int(label in NO)
            else:
                ans["cap1000_rv"] = int(search.Decision(E.a, 5, 11, cap=1000).run() is None)
            if state and state.point[1] != 0:
                info = depth_case(E, state, lim)
                depth.append(dict(era=era, row1=j, **info))
        if label == "W":
            witnesses.append(dict(era=era, row1=j, model=name, **coordinates(state.point)))
    if era != "AGIS":
        ans.setdefault("dr3", "")
    no = {k: int(v in NO) for k, v in ans.items() if k != "cap1000_rv"}
    if era != "AGIS":
        need(no["e5b"] <= no["e5"] <= no["e3"] <= no["e1"] <= no["point"], "width ordering")
        need(no["e5b"] <= no["main"] <= no["e3"] and no["b1"] <= no["main"], "bias ordering")
        need(no["delta"] <= no["rho0"] <= no["rho1"], "correlation ordering")
    a, b, c = (no[k] for k in ("left", "right", "delta"))
    need(max(a, b, c) <= no["main"], "subset")
    if E.no[None]:
        reason = "free"
    elif max(a, b):
        reason = "one"
    elif no["main"]:
        reason = "two"
    else:
        reason = "possible"
    ans["reason"] = reason
    return ans


def provenance(j, z, ans):
    p = tuple(t.main for t in z)
    report = []
    for i, t in enumerate(z):
        if t.nss is None and t.lia is None:
            continue
        for name, c in (("NSS", t.nss), ("LIA", t.lia)):
            if c is None:
                continue
            change = abs(c[0] - t.single[0])
            report.append(
                {
                    "row1": j,
                    "star": i + 1,
                    "source": name,
                    "type": t.nss_type if name == "NSS" else "",
                    "adopted": int(name == t.tag),
                    "pass_lia": int(t.valid_lia) if name == "LIA" else "",
                    "shift_kms": change,
                    "shift_over_K": change / t.amp if name == "NSS" else "",
                    "overlap_gap": change - 3 * (c[1] + t.single[1]) - 1,
                    "both": int(None not in p),
                    "main": ans["main"],
                    "single": ans["single"],
                    "centre": ans["centre"],
                    "error": ans["error"],
                    "drop_bad": ans["drop_bad"],
                    "all_gamma": ans["all_gamma"],
                }
            )
    return report


def details(j, z, ans, E):
    p = tuple(t.main for t in z)
    single = tuple(t.single for t in z)
    v, s = components(p)
    v4, s4 = components(single)
    wide, accel, proj = limits(E.a, 8, 20, True, True)
    motion = accel + sum(proj)
    hi = E.dmax
    method = "".join(t.method for t in z)
    score = max(t.score for t in z) if all(t.score is not None for t in z) else None
    var = (
        "yes"
        if any(t.variable for t in z)
        else ("no" if all(t.variable is not None for t in z) else "incomplete")
    )
    extra = abs(v) - hi - 3 * s - 1
    if ans["reason"] == "two":
        need(extra > 0, "global proof")
    flags = {
        "faint": int(max(t.mag for t in z) > 14),
        "score": ("missing" if score is None else "low" if score <= 0.1 else "high"),
        "deblend": int(max(t.deblend for t in z) >= 0.5),
        "variable": var,
        "methods": method,
        "astro_nss": int(any(t.astro_nss for t in z)),
        "both_single": int(all(t.tag == "single" for t in z)),
        "errors_lt3": int(max(t.main[1] for t in z) < 3),
    }
    detail = dict(
        row1=j,
        **flags,
        Dmax=hi,
        wide_max=wide,
        orbital=accel,
        perspective=sum(proj),
        delta4=v,
        half4=3 * s + 1,
        delta4single=v4,
        half4single=3 * s4 + 1,
        excess_kms=extra,
        k_lower=(abs(v) - hi - 1) / s,
        beyond3=sure(extra),
        beyond5=sure(abs(v) - hi - 5 * s - 1),
        wide3=sure(abs(v) - wide - motion - 3 * s - 1),
        wide5=sure(abs(v) - wide - motion - 5 * s - 1),
        wide5big=sure(abs(v) - wide - motion - 5 * s - 10),
    )
    return detail, motion, tuple(accel + t for t in proj)


def repeat(j, z, ans, motion, one_motion):
    """For an outer pair, grant each release its own arbitrary common zero point."""
    individual = []
    for h, t in enumerate(z):
        if not t.old:
            continue
        x, s = t.old
        y, e = t.single
        individual.append(
            {
                "row1": j,
                "star": h + 1,
                "same": int(t.method == t.old_method),
                "both_ccf": int(t.method == t.old_method == "2"),
                "residual3": abs(y - x) - 3 * (s + e) - 1,
                "residual5": abs(y - x) - 5 * (s + e) - 1,
                "motion": one_motion[h],
            }
        )
    if len(individual) < 2:
        return individual, None
    p = tuple(t.old for t in z)
    q = tuple(t.single for t in z)
    v, s = components(p)
    w, e = components(q)
    b = abs(v - w)

    def mismatch(k, bias):
        return b - k * (s + e) - 4 * bias

    nominal = mismatch(3, 0.5)
    rs = {
        "row1": j,
        "matched_methods": int(all(t.method == t.old_method for t in z)),
        "both_ccf": int(all(t.method == t.old_method == "2" for t in z)),
        "delta3": v,
        "half3": 3 * s + 1,
        "delta4single": w,
        "half4single": 3 * e + 1,
        "residual3": nominal,
        "residual5": mismatch(5, 0.5),
        "motion": motion,
        "conflict3": sure(nominal - motion),
        "conflict5": sure(mismatch(5, 0.5) - motion),
        "big3": sure(mismatch(3, 5) - motion),
        "big5": sure(mismatch(5, 5) - motion),
        "sign_flip": int(v * w < 0),
        "same_star": int(any(a["residual3"] > 0 for a in individual)),
        "dr3": ans["dr3"],
        "single": ans["single"],
        "main": ans["main"],
    }
    return individual, rs


def collect(path, out, bits):
    m.constants(bits)
    data, past, stages, counts, basic = load(path)
    updated, depth = [], []
    labels, witnesses, detail, alternatives, same, common = ([] for _ in range(6))
    stats = Counter()
    for r, old in m.data():
        j = r["row1"]
        E = Evaluate(r, old, past[j], stats)
        z = tuple(data[r["source_id" + i]] for i in "12")
        n = sum(t.main is not None for t in z)
        ans = classify(j, E, z, witnesses, "EDR3", depth)
        newer = Evaluate(update(r, basic), None, None, stats, agis=True)
        change = classify(j, newer, z, witnesses, "AGIS", depth)
        updated.append(
            dict(
                row1=j,
                bin_au=r["bin_au"],
                n4=n,
                free=int(newer.no[None]),
                cap50=int(newer.no[50]),
                **change,
            )
        )
        row = dict(
            row1=j,
            bin_au=r["bin_au"],
            old_fast=old["above12"],
            free=int(E.no[None]),
            cap50=int(E.no[50]),
            stage=stages[j]["stage"],
            n4=n,
            n3=sum(t.old is not None for t in z) if n == 2 else "",
            **ans,
        )
        labels.append(row)
        alternatives.extend(provenance(j, z, ans))
        if n == 2:
            d, motion, one = details(j, z, ans, E)
            detail.append(d)
            a, b = repeat(j, z, ans, motion, one)
            same.extend(a)
            if b is not None:
                common.append(b)
    need(len(labels) == 4762, "denominator")
    for name, rows in (
        ("decisions", labels),
        ("agis_rv", updated),
        ("depth", depth),
        ("witnesses", witnesses),
        ("differential", detail),
        ("alternatives", alternatives),
        ("same_star", same),
        ("both_releases", common),
    ):
        write(out, name, rows)
    counts.update(stats)
    write(out, "checks", [{"item": k, "value": v} for k, v in sorted(counts.items())])
    print(len(labels), "fixed pairs,", len(common), "with both velocities in both releases")
    print(dict(stats))
    print(dict(Counter(r["reason"] for r in labels)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--bits", type=int, default=192)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    collect(args.data, args.out, args.bits)
