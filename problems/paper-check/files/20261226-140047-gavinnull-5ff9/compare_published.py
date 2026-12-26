"""Compare our four-dataset GMST (gmst.py output) with the authors' published series
ClimateIndicator/data v2025.06.11 data/global_mean_temperatures/{annual,decadal}_averages.csv.
Run only after gmst.py had been completed independently.

Usage: python compare_published.py OUT_JSON ANNUAL_CSV DECADAL_CSV
"""
import csv
import json
import sys

import numpy as np

r = json.load(open(sys.argv[1]))
years = np.array(r["years"])
base = (years >= 1850) & (years <= 1900)
reb = {}
for k, a in r["annual_cos_hemi_raw"].items():
    a = np.array(a, float)
    reb[k] = a - a[base].mean()
ours = np.mean([reb[k] for k in reb], axis=0)

pub = {}
with open(sys.argv[2]) as f:
    for row in csv.DictReader(f):
        pub[int(row["timebound_lower"])] = float(row["GMST"])
p = np.array([pub[y] for y in years])
d = ours - p
print("annual GMST, %d years: max |ours - published| = %.4f in %d; mean diff = %+.4f; RMS = %.4f"
      % (len(years), np.abs(d).max(), years[np.abs(d).argmax()], d.mean(), np.sqrt((d ** 2).mean())))
for lo, hi in ((1850, 1900), (1901, 1950), (1951, 2000), (2001, 2024)):
    s = (years >= lo) & (years <= hi)
    print("  %d-%d mean diff %+.4f  max |diff| %.4f" % (lo, hi, d[s].mean(), np.abs(d[s]).max()))
for y in (2016, 2023, 2024):
    print("  %d ours %.4f published %.3f" % (y, ours[years == y][0], pub[y]))

with open(sys.argv[3]) as f:
    dec = {(int(row["timebound_lower"]), int(row["timebound_upper"])): float(row["GMST"]) for row in csv.DictReader(f)}
for lo, hi in ((2005, 2014), (2011, 2020), (2015, 2024)):
    s = (years >= lo) & (years <= hi)
    print("  decade %d-%d ours %.4f published %.3f" % (lo, hi, ours[s].mean(), dec[(lo, hi + 1)]))
print("  published 2015-2024 minus 2005-2014 = %.3f" % (dec[(2015, 2025)] - dec[(2005, 2015)]))
