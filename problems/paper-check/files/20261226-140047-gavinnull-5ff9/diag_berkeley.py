"""Diagnostics: grid coverage of each dataset, and where the Berkeley Earth gridded field is missing.
Explains why the Berkeley gridded hemispheric mean differs from Berkeley's own summary series.

Usage: python diag_berkeley.py OUT_JSON BERKELEY_NC
"""
import json
import sys

import numpy as np
import netCDF4

r = json.load(open(sys.argv[1]))
for k, v in r["datasets"].items():
    print(k, "area coverage 1850 = %.3f, 2024 = %.3f" % (v["coverage_1850"], v["coverage_2024"]), "last month", v["last"])

ds = netCDF4.Dataset(sys.argv[2])
print("Berkeley global attrs:", {a: str(getattr(ds, a))[:120] for a in ds.ncattrs()})
for name in ds.variables:
    v = ds.variables[name]
    print(" var", name, v.dimensions, {a: str(getattr(v, a))[:80] for a in v.ncattrs()})
lat = ds.variables["latitude"][:]
t = ds.variables["time"][:]
T = ds.variables["temperature"]
i24 = np.where((t >= 2024) & (t < 2025))[0]
x = np.ma.filled(T[i24, :, :].astype(float), np.nan)
miss = ~np.isfinite(x)
print("2024 missing fraction by latitude band (|lat|>=60 shown):")
for j, la in enumerate(lat):
    if abs(la) >= 60 and j % 3 == 0:
        print("  lat %6.1f  missing %.2f" % (la, miss[:, j, :].mean()))
lm = ds.variables.get("land_mask")
if lm is not None:
    print("land_mask present, mean", float(np.ma.mean(lm[:])))
ds.close()
