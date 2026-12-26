"""PWT 9.1 vs 10.01: merchandise export share (csh_x) collapses for a few countries.

Downloads the CRAN packages pwt9 9.1-0 and pwt10 10.01-0 (data from the Penn
World Table, GGDC, CC BY 4.0), reads them with pyreadr and
  1. prints IRQ csh_x, csh_m and xr in 1985-2007 in both versions and
     log10(csh_x 9.1 / csh_x 10.01) next to log10(xr / 0.311),
  2. scans every country-year in 10.01 for |log10 csh_x| relative to the
     country's own median >= 2.5 (a 300x drop), and lists the countries,
  3. prints ZWE 1954-1965 and GEO 1992-1996 in both versions.
Usage: pip install pyreadr pandas numpy ; python pwt_trade_share_check.py
"""
import io, os, tarfile, urllib.request
import numpy as np, pandas as pd, pyreadr

SRC = {"9.1": ("https://cran.r-project.org/src/contrib/pwt9_9.1-0.tar.gz", "pwt9.1.rda"),
       "10.01": ("https://cran.r-project.org/src/contrib/pwt10_10.01-0.tar.gz", "pwt10.01.rda")}

def load(v):
    url, rda = SRC[v]
    if not os.path.exists(rda):
        data = urllib.request.urlopen(url, timeout=120).read()
        with tarfile.open(fileobj=io.BytesIO(data)) as t:
            m = [x for x in t.getmembers() if x.name.endswith("/" + rda)][0]
            open(rda, "wb").write(t.extractfile(m).read())
    df = list(pyreadr.read_r(rda).values())[0]
    df["year"] = df["year"].astype(int)
    return df.set_index(["isocode", "year"]).sort_index()

o, n = load("9.1"), load("10.01")
pd.set_option("display.width", 220)
t = pd.DataFrame({"csh_x_9.1": o.loc["IRQ", "csh_x"], "csh_x_10.01": n.loc["IRQ", "csh_x"],
                  "csh_m_9.1": o.loc["IRQ", "csh_m"], "csh_m_10.01": n.loc["IRQ", "csh_m"],
                  "xr_10.01": n.loc["IRQ", "xr"]}).loc[1985:2007]
t["log10_ratio_x"] = np.log10(t["csh_x_9.1"] / t["csh_x_10.01"])
t["log10_xr_over_0.311"] = np.log10(t["xr_10.01"] / 0.311)
print("IRQ\n", t.to_string(float_format=lambda x: f"{x:.4g}"))

def scan(d, name):
    x = d["csh_x"].where(d["csh_x"] > 0).dropna()
    med = x.groupby(level=0).transform("median")
    dev = np.log10(x / med)
    big = dev[dev <= -2.5]
    print(f"\n{name}: country-years with csh_x >= 10^2.5 below the country median: {len(big)}")
    if len(big):
        g = big.reset_index().groupby("isocode")["year"].agg(["min", "max", "count"])
        print(g.to_string())
scan(o, "9.1"); scan(n, "10.01")

for c, ys in (("ZWE", range(1954, 1966)), ("GEO", range(1992, 1997))):
    z = pd.DataFrame({"9.1": o["csh_x"].reindex([(c, y) for y in ys]).values,
                      "10.01": n["csh_x"].reindex([(c, y) for y in ys]).values}, index=list(ys))
    print(f"\n{c} csh_x\n", z.to_string(float_format=lambda x: f"{x:.4g}"))
