"""Recompute GMST change from 1850-1900 for IGCC 2024 (Forster et al. 2025, ESSD 17, 2641) Sect. 7.

Method (Supplement S7): for each gridded dataset, monthly mean anomaly of each hemisphere as a
latitude-weighted mean of available grid points; global = mean of the two hemispheres. Annual mean =
mean of 12 monthly values (variant cos-hemi-daysw: weighted by month length). Each dataset is re-baselined to 1850-1900; the headline is the mean of the
four datasets (HadCRUT5, Berkeley Earth, NOAAGlobalTemp v6.0.0, Kadow et al. 2025).

Usage: python gmst.py DATA_DIR OUT_JSON [DATASET,DATASET,...]
"""
import calendar
import json
import sys

import numpy as np
import netCDF4

FILES = {
    "HadCRUT5": "hadcrut5_mean.nc",
    "Berkeley": "berkeley_latlong1.nc",
    "NOAAv6": "noaa_v6.nc",
    "Kadow": "kadow_mean.nc",
}
LAST_YEAR = 2024


def load(path):
    ds = netCDF4.Dataset(path)
    ds.set_auto_mask(True)
    names = {v.lower(): v for v in ds.variables}
    latname = names.get("latitude") or names.get("lat")
    lat = np.asarray(ds.variables[latname][:], dtype=float)
    tv = ds.variables[names["time"]]
    # main field: largest float variable with a time and a latitude dimension
    best = None
    for name, v in ds.variables.items():
        dims = [d.lower() for d in v.dimensions]
        if "time" in dims and latname.lower() in dims and v.ndim >= 3 and v.dtype.kind == "f":
            if best is None or v.size > best.size:
                best = v
    data = np.ma.filled(best[:].astype(float), np.nan)
    data = np.squeeze(data)  # NOAA has a singleton z axis
    units = getattr(tv, "units", "")
    t = np.asarray(tv[:], dtype=float)
    if "year" in units.lower():  # Berkeley: decimal year A.D.
        yr = np.floor(t + 1e-6).astype(int)
        mo = np.floor((t - yr) * 12 + 1e-6).astype(int) + 1
    else:
        dates = netCDF4.num2date(t, units, getattr(tv, "calendar", "standard"))
        yr = np.array([d.year for d in dates])
        mo = np.array([d.month for d in dates])
    var = best.name
    ds.close()
    return var, lat, yr, mo, data, units


def hemi_means(lat, data, weights="cos"):
    """Return (NH, SH, direct global) monthly area-weighted means over valid cells."""
    if weights == "cos":
        w = np.cos(np.deg2rad(lat))
    else:  # exact band area from cell edges (regular grid assumed)
        d = np.abs(np.median(np.diff(lat)))
        w = np.sin(np.deg2rad(np.clip(lat + d / 2, -90, 90))) - np.sin(np.deg2rad(np.clip(lat - d / 2, -90, 90)))
    W = np.broadcast_to(w[None, :, None], data.shape)
    valid = np.isfinite(data)
    x = np.where(valid, data, 0.0)
    out = []
    for sel in (lat > 0, lat < 0, np.ones_like(lat, bool)):
        num = (x[:, sel, :] * W[:, sel, :]).sum(axis=(1, 2))
        den = (valid[:, sel, :] * W[:, sel, :]).sum(axis=(1, 2))
        out.append(np.where(den > 0, num / np.where(den > 0, den, 1), np.nan))
    cover = (valid * W).sum(axis=(1, 2)) / W.sum(axis=(1, 2))
    return out[0], out[1], out[2], cover


def annual(yr, mo, monthly, days=False):
    """Mean of 12 monthly values; days=True weights each month by its length (Gregorian)."""
    years = np.arange(1850, LAST_YEAR + 1)
    ann = np.full(len(years), np.nan)
    for i, y in enumerate(years):
        m = monthly[yr == y]
        if len(m) == 12 and np.all(np.isfinite(m)):
            w = [calendar.monthrange(int(y), int(k))[1] for k in mo[yr == y]] if days else None
            ann[i] = np.average(m, weights=w)
    return years, ann


def stats(years, ann):
    def per(a, b):
        s = (years >= a) & (years <= b)
        assert np.all(np.isfinite(ann[s])), (a, b)
        return ann[s].mean()

    base = per(1850, 1900)
    r = {
        "2015-2024": per(2015, 2024) - base,
        "2005-2014": per(2005, 2014) - base,
        "2011-2020": per(2011, 2020) - base,
        "2001-2020": per(2001, 2020) - base,
        "2005-2024": per(2005, 2024) - base,
        "2013-2022": per(2013, 2022) - base,
        "2016": ann[years == 2016][0] - base,
        "2023": ann[years == 2023][0] - base,
        "2024": ann[years == 2024][0] - base,
    }
    r["decade_diff"] = r["2015-2024"] - r["2005-2014"]
    return r


def main():
    ddir, out = sys.argv[1], sys.argv[2]
    if len(sys.argv) > 3:  # optional subset, e.g. HadCRUT5,NOAAv6
        for k in set(FILES) - set(sys.argv[3].split(",")):
            del FILES[k]
    res = {"variants": {}, "datasets": {}}
    series = {}
    for key, fn in FILES.items():
        var, lat, yr, mo, data, units = load(f"{ddir}/{fn}")
        print(f"{key}: var={var} shape={data.shape} time {yr[0]}-{mo[0]:02d}..{yr[-1]}-{mo[-1]:02d} units='{units}'")
        info = {"var": var, "shape": list(data.shape), "first": f"{yr[0]}-{mo[0]:02d}", "last": f"{yr[-1]}-{mo[-1]:02d}"}
        for wname in ("cos", "band"):
            nh, sh, glob, cover = hemi_means(lat, data, wname)
            for method, monthly in (("hemi", (nh + sh) / 2), ("direct", glob)):
                years, ann = annual(yr, mo, monthly)
                vk = f"{wname}-{method}"
                res["variants"].setdefault(vk, {})[key] = stats(years, ann)
                if vk == "cos-hemi":
                    series[key] = ann
                    # sensitivity: annual mean with months weighted by their length
                    res["variants"].setdefault("cos-hemi-daysw", {})[key] = stats(*annual(yr, mo, monthly, days=True))
                    info["coverage_1850"] = float(cover[(yr == 1850)].mean())
                    info["coverage_2024"] = float(cover[(yr == 2024)].mean())
        res["datasets"][key] = info
        del data
    years = np.arange(1850, LAST_YEAR + 1)
    res["annual_cos_hemi_raw"] = {k: [None if not np.isfinite(v) else round(float(v), 4) for v in a] for k, a in series.items()}
    res["years"] = years.tolist()
    for vk, d in res["variants"].items():
        keys = list(d[next(iter(d))].keys())
        d["MEAN4"] = {s: float(np.mean([d[k][s] for k in FILES])) for s in keys}
        d["MEAN4"]["range_2024"] = [float(min(d[k]["2024"] for k in FILES)), float(max(d[k]["2024"] for k in FILES))]
    with open(out, "w") as f:
        json.dump(res, f, indent=1)
    d = res["variants"]["cos-hemi"]
    cols = ["2015-2024", "2005-2014", "decade_diff", "2005-2024", "2011-2020", "2016", "2023", "2024"]
    print("cos-weighted, global = mean of hemispheres; anomalies vs 1850-1900 (degC)")
    print("dataset   " + " ".join(f"{c:>10s}" for c in cols))
    for k in list(FILES) + ["MEAN4"]:
        print(f"{k:9s} " + " ".join(f"{d[k][c]:10.4f}" for c in cols))
    for vk in res["variants"]:
        m = res["variants"][vk]["MEAN4"]
        print(f"[{vk}] MEAN4 2015-2024={m['2015-2024']:.4f} 2024={m['2024']:.4f} diff={m['decade_diff']:.4f}")


if __name__ == "__main__":
    main()
