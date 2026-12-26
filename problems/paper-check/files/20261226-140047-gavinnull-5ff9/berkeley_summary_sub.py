"""Sensitivity: replace the Berkeley Earth value computed from its 1-degree grid (AR6/S7 method) by
Berkeley's own published global series (Land_and_Ocean_summary.txt, two sea-ice treatments), and
recompute the four-dataset mean. Also prints the raw (vs 1951-1980) grid-vs-summary comparison.

Usage: python berkeley_summary_sub.py OUT_JSON BERKELEY_SUMMARY_TXT
"""
import json
import sys

import numpy as np

r = json.load(open(sys.argv[1]))
years = np.array(r["years"])
base = (years >= 1850) & (years <= 1900)
raw = {k: np.array(a, float) for k, a in r["annual_cos_hemi_raw"].items()}

rows = [l.split() for l in open(sys.argv[2], encoding="latin-1") if l.strip() and not l.startswith("%")]
a = np.array([[float(x) for x in q[:6]] for q in rows])
sy = a[:, 0].astype(int)
assert np.array_equal(sy[(sy >= 1850) & (sy <= 2024)], years)
sel = (sy >= 1850) & (sy <= 2024)
summ = {"summary-air-over-ice": a[sel, 1], "summary-water-under-ice": a[sel, 5]}

print("Berkeley raw anomaly vs 1951-1980:  grid / air-over-ice / water-under-ice")
for lab, s in (("1850-1900", base), ("2015-2024", (years >= 2015) & (years <= 2024)), ("2024", years == 2024)):
    print("  %-10s %.4f  %.4f  %.4f" % (lab, raw["Berkeley"][s].mean(), summ["summary-air-over-ice"][s].mean(),
                                       summ["summary-water-under-ice"][s].mean()))

others = [k for k in raw if k != "Berkeley"]
for lab, bser in [("grid (S7 method)", raw["Berkeley"])] + list(summ.items()):
    sets = [raw[k] - raw[k][base].mean() for k in others] + [bser - bser[base].mean()]
    m = np.mean(sets, axis=0)
    dec = lambda lo, hi: m[(years >= lo) & (years <= hi)].mean()
    v24 = [s[years == 2024][0] for s in sets]
    print("Berkeley=%-24s Berkeley 2024 %.4f | MEAN4 2015-2024 %.4f  2024 %.4f  range2024 %.3f-%.3f  decade diff %.4f"
          % (lab, v24[-1], dec(2015, 2024), m[years == 2024][0], min(v24), max(v24), dec(2015, 2024) - dec(2005, 2014)))
