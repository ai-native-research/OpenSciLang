"""Effect of weighting months by their length when forming annual means.

HadCRUT5, NOAAv6, Kadow: delta = variant cos-hemi-daysw minus cos-hemi from gmst.py (same input files
as gmst_result.json, SHA-256 identical). Berkeley: the gridded file could not be re-downloaded, so its
delta is estimated from Berkeley's published monthly global series (Land_and_Ocean_complete.txt, both
sea-ice variants). The four-dataset delta is the mean of the four deltas, added to gmst_result.json.

Usage: python daysw_check.py gmst_result.json out_3datasets.json Land_and_Ocean_complete.txt
"""
import calendar
import json
import sys

import numpy as np

KEYS = ["2015-2024", "2005-2014", "decade_diff", "2005-2024", "2011-2020", "2016", "2023", "2024"]


def berkeley_monthly(path):
    """Two (year, month, anomaly) arrays: air-over-ice and water-under-ice sections."""
    secs, cur = [], None
    for line in open(path, encoding="latin-1"):
        if line.startswith("% Global Average Temperature Anomaly"):
            cur = []
            secs.append(cur)
        elif cur is not None and line.strip() and not line.startswith("%"):
            p = line.split()
            cur.append((int(p[0]), int(p[1]), float(p[2])))
    return [np.array(s) for s in secs]


def stats(years, ann):
    def per(a, b):
        return ann[(years >= a) & (years <= b)].mean()

    base = per(1850, 1900)
    r = {k: per(*map(int, k.split("-"))) - base for k in KEYS if "-" in k and k[0] == "2"}
    for y in (2016, 2023, 2024):
        r[str(y)] = ann[years == y][0] - base
    r["decade_diff"] = r["2015-2024"] - r["2005-2014"]
    return r


def annual(arr, days):
    years = np.arange(1850, 2025)
    out = []
    for y in years:
        s = arr[arr[:, 0] == y]
        w = [calendar.monthrange(y, int(m))[1] for m in s[:, 1]] if days else None
        out.append(np.average(s[:, 2], weights=w))
    return years, np.array(out)


def main():
    orig = json.load(open(sys.argv[1]))["variants"]["cos-hemi"]
    v3 = json.load(open(sys.argv[2]))["variants"]
    delta = {}
    for k in ("HadCRUT5", "NOAAv6", "Kadow"):
        assert abs(v3["cos-hemi"][k]["2024"] - orig[k]["2024"]) < 1e-12  # same inputs as gmst_result.json
        delta[k] = {s: v3["cos-hemi-daysw"][k][s] - v3["cos-hemi"][k][s] for s in KEYS}
    for name, arr in zip(("Berkeley(air-over-ice series)", "Berkeley(water-under-ice series)"), berkeley_monthly(sys.argv[3])):
        a, b = stats(*annual(arr, False)), stats(*annual(arr, True))
        delta[name] = {s: b[s] - a[s] for s in KEYS}
    print("delta = month-length-weighted minus equal-weighted annual means (degC)")
    print("dataset                           " + " ".join(f"{c:>10s}" for c in KEYS))
    for k, d in delta.items():
        print(f"{k:33s} " + " ".join(f"{d[c]:+10.5f}" for c in KEYS))
    for bk in ("Berkeley(air-over-ice series)", "Berkeley(water-under-ice series)"):
        ks = ["HadCRUT5", "NOAAv6", "Kadow", bk]
        print(f"MEAN4 with {bk}:")
        for s in KEYS:
            d = np.mean([delta[k][s] for k in ks])
            print(f"  {s:10s} equal {orig['MEAN4'][s]:.5f}  delta {d:+.5f}  month-weighted {orig['MEAN4'][s] + d:.5f}")
        e = orig["MEAN4"]["2023"] - orig["MEAN4"]["2016"]
        d = np.mean([delta[k]["2023"] - delta[k]["2016"] for k in ks])
        print(f"  2023-2016  equal {e:.5f}  delta {d:+.5f}  month-weighted {e + d:.5f}")


if __name__ == "__main__":
    main()
