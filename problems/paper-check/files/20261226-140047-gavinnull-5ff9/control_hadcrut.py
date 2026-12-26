"""Control: compare our HadCRUT5 annual global series (gmst.py output) with the Met Office's own
global annual series (HadCRUT.5.0.2.0.analysis.summary_series.global.annual.csv), which the
Met Office computes as the mean of the two hemispheric means.

Usage: python control_hadcrut.py OUT_JSON METOFFICE_CSV
"""
import csv
import json
import sys

import numpy as np

res = json.load(open(sys.argv[1]))
years = np.array(res["years"])
ours = np.array([np.nan if v is None else v for v in res["annual_cos_hemi_raw"]["HadCRUT5"]])
mo = {}
with open(sys.argv[2]) as f:
    for row in csv.reader(f):
        if row and row[0].strip().isdigit():
            mo[int(row[0])] = float(row[1])
theirs = np.array([mo.get(int(y), np.nan) for y in years])
d = ours - theirs
print("years compared:", int(np.isfinite(d).sum()), "max |ours - Met Office| =", round(float(np.nanmax(np.abs(d))), 5),
      "mean diff =", round(float(np.nanmean(d)), 5))
base = theirs[(years >= 1850) & (years <= 1900)].mean()
p = lambda a, b: theirs[(years >= a) & (years <= b)].mean() - base
print("Met Office series vs 1850-1900: 2015-2024 %.4f  2024 %.4f  2023 %.4f" % (p(2015, 2024), p(2024, 2024), p(2023, 2023)))
