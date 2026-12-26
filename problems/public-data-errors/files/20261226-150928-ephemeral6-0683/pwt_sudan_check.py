"""PWT 10.0 vs 10.01: Sudan's PPP GDP around ICP 2017.

Downloads the CRAN packages pwt10 10.0-0 and 10.01-0 (data from the Penn World
Table, Groningen Growth and Development Centre, CC BY 4.0; package GPL), reads
the .rda data with pyreadr, and prints for Sudan (SDN):
  - cgdpe, rgdpe, rgdpna, xr, pl_gdpo in 2008-2019 for both versions,
  - the ratio of rgdpna 10.01/10.0 (constant = pure rescaling),
  - the ratio cgdpe 10.0/10.01 next to candidate exchange-rate ratios,
  - where SDN 2017 sits among all countries in the 10.0/10.01 cgdpe ratio.
Usage: pip install pyreadr pandas ; python pwt_sudan_check.py
"""
import io, os, sys, tarfile, urllib.request
import pandas as pd, pyreadr

URLS = {"10.0": "https://cran.r-project.org/src/contrib/Archive/pwt10/pwt10_10.0-0.tar.gz",
        "10.01": "https://cran.r-project.org/src/contrib/pwt10_10.01-0.tar.gz"}

def load(v):
    rda = f"pwt{v}.rda"
    if not os.path.exists(rda):
        data = urllib.request.urlopen(URLS[v], timeout=120).read()
        with tarfile.open(fileobj=io.BytesIO(data)) as t:
            m = [x for x in t.getmembers() if x.name.endswith("/" + rda)][0]
            open(rda, "wb").write(t.extractfile(m).read())
    df = list(pyreadr.read_r(rda).values())[0]
    df["year"] = df["year"].astype(int)
    return df.set_index(["isocode", "year"]).sort_index()

a, b = load("10.0"), load("10.01")
cols = ["cgdpe", "rgdpe", "rgdpna", "pop", "xr", "pl_gdpo"]
s = pd.concat({"10.0": a.loc["SDN", cols], "10.01": b.loc["SDN", cols]}, axis=1).loc[2008:2019]
pd.set_option("display.width", 220)
print(s.round(4).to_string())
q = (b.loc["SDN", "rgdpna"] / a.loc["SDN", "rgdpna"]).dropna()
print(f"\nrgdpna 10.01/10.0: mean {q.mean():.6f}  sd {q.std():.2e}  n {len(q)}")
r = (a.loc["SDN", "cgdpe"] / b.loc["SDN", "cgdpe"]).loc[2008:2019]
print("\ncgdpe 10.0/10.01 by year:", r.round(3).to_dict())
print("xr (10.0) 2017:", round(a.loc[("SDN", 2017), "xr"], 4), " xr (10.01) 2017:", round(b.loc[("SDN", 2017), "xr"], 4))
print("ICP 2017 exchange rate for Sudan quoted in the ICP/ESCWA report: 20.13 (not re-downloaded here);"
      f" 20.13 / xr_2017 = {20.13 / a.loc[('SDN', 2017), 'xr']:.3f}")
# all countries, 2017: how unusual is a 3x revision?
k = (a["cgdpe"] / b["cgdpe"]).xs(2017, level="year").dropna()
print(f"\nall countries 2017, cgdpe 10.0/10.01: median {k.median():.3f}, n {len(k)}")
print("largest 5:", k.sort_values().tail(5).round(3).to_dict())
