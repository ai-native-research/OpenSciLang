"""Paired imagery audit. Run from this folder with python run.py."""
import csv
from math import isclose
from statistics import mean, median
from pathlib import Path

source = Path("split_pairs.csv")
anchors = (2, 5, 8, 14, 17, 20, 23, 26, 29)
channels = ("YY", "DY", "YD", "DD")
modes = ("horizontal", "identity")
leaves = [i for a in anchors for i in (a-1, a, a+1)]
if len(set(leaves)) != len(leaves):
    raise ValueError("Shared leaf across triples")

scores = {}
with source.open(newline="", encoding="utf-8-sig") as f:
    for r in csv.DictReader(f):
        a = int(r["recto"])
        if r["threshold"] != "180" or a not in anchors:
            continue
        key = a, r["green"] + r["brightness"], r["mode"], r["direction"]
        delta = float(r["previous"]) - float(r["following"])
        if key in scores or not isclose(delta, float(r["delta"]), abs_tol=1e-12, rel_tol=0):
            raise ValueError(key)
        scores[key] = delta

def contrast(a, c, m):
    both, rv, vr = (scores[a,c,m,d] for d in ("both", "rv", "vr"))
    if not isclose(both, (rv + vr)/2, abs_tol=1e-12, rel_tol=0):
        raise ValueError((a,c,m))
    return both

rows = []
for a in anchors:
    row = {"anchor": a, "leaves": f"{a-1}-{a+1}"}
    for c in channels:
        mirrored, direct = (contrast(a,c,m) for m in modes)
        row[c+"_mirrored"] = mirrored
        row[c+"_direct"] = direct
        row[c+"_gain"] = mirrored - direct
    row["YY_minus_DD_gain"] = row["YY_gain"] - row["DD_gain"]
    rows.append(row)

with open("audit.csv", "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=rows[0])
    writer.writeheader()
    writer.writerows(rows)

def column(name):
    return [r[name] for r in rows]

paired = column("YY_minus_DD_gain")
def positives(values):
    return sum(v > 0 for v in values)

report = [
    "# Physical imagery audit at threshold 180",
    "",
    f"Mean paired YY gain minus DD gain was **{mean(paired):+.6f}** "
    f"(median {median(paired):+.6f}). YY exceeded DD at {positives(paired)}/9 anchors.",
    "",
    "| Green + brightness | Mean mirrored | Mean direct | Mean gain | Positive gains |",
    "|---|---:|---:|---:|---:|",
]
for c in channels:
    values = [mean(column(c+"_"+k)) for k in ("mirrored","direct","gain")]
    report.append(f"| {c} | " + " | ".join(f"{v:+.6f}" for v in values)
                  + f" | {positives(column(c+'_gain'))}/9 |")
report += [
    "",
    "Each contrast is facing (previous) minus following. Gain is mirrored "
    "(horizontal) minus direct (identity). Each anchor has equal weight. "
    "The paired difference was calculated within each anchor before averaging.",
    "",
    "All nine triples are disjoint by leaf number (27 distinct leaves). "
    "Each spans the anchor and its two immediate neighbors. "
    "The four channel combinations reuse the same triples.",
    "",
    "Source: `split_pairs.csv`. All 72 combined contrasts "
    "matched the mean of rv and vr within 1e-12. Only the combined scores "
    "enter the comparison. See `audit.csv` for individual triples.",
]
Path("audit_result.md").write_text("\n".join(report)+"\n", encoding="utf-8")
