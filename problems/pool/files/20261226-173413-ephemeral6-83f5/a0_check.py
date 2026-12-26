"""Compare Fig. 5a A0 curve (digitized) with Rayleigh-Lamb A0 from Table 1, and
compute SH cutoff numbers. Usage: python -I a0_check.py g005.png"""
import sys
from fractions import Fraction as Fr
import numpy as np
from PIL import Image
from scipy.optimize import brentq

def groups(idx):
    out, cur = [], []
    for v in idx:
        if cur and v == cur[-1] + 1: cur.append(v)
        else:
            if cur: out.append(float(np.mean(cur)))
            cur = [v]
    if cur: out.append(float(np.mean(cur)))
    return out

def a0_speed(f, d, cT, cL):
    """phase speed of A0 in free plate of total thickness d (subsonic branch c<cT)."""
    h = d / 2; w = 2 * np.pi * f
    def F(c):
        k = w / c
        pp = k * np.sqrt(1 - (c / cL) ** 2); qq = k * np.sqrt(1 - (c / cT) ** 2)
        return (k * k + qq * qq) ** 2 * np.tanh(pp * h) - 4 * k * k * pp * qq * np.tanh(qq * h)
    cs = np.linspace(1.0, cT * 0.999999, 20000)
    v = [F(c) for c in cs]
    for i in range(len(cs) - 1):
        if v[i] == 0 or v[i] * v[i + 1] < 0:
            return brentq(F, cs[i], cs[i + 1], xtol=1e-10)
    return float('nan')

def speeds(E, nu, rho, misprint=False):
    G = E / (2 * (1 + nu)); lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    cT = np.sqrt(G / rho)
    cL = np.sqrt(((lam + G) if misprint else (lam + 2 * G)) / rho)
    return cT, cL

# ---- exact SH cutoff with Table 1 centre values, d = 4 mm ----
E, nu, rho, d = Fr(74, 10) * 10**9, Fr(33, 100), Fr(1230), Fr(4, 1000)
cT2 = E / (2 * (1 + nu) * rho)
print("cT^2 =", cT2, "=", float(cT2), "m^2/s^2; cT =", float(cT2) ** 0.5)
print("n=1 cutoff f1 = cT/(2d) =", float(cT2) ** 0.5 / (2 * float(d)), "Hz")
print("negative control (half-thickness 2 mm used as d):", float(cT2) ** 0.5 / (2 * 0.002), "Hz")
print("negative control (E used instead of G):", (float(E / rho)) ** 0.5 / (2 * float(d)), "Hz")
# rectangle bounds
best = []
for Ei in (6.3e9, 8.5e9):
    for ni in (0.29, 0.37):
        for ri in (1188, 1272):
            c = (Ei / (2 * (1 + ni) * ri)) ** 0.5; best.append((c, c / (2 * 0.004), Ei, ni, ri))
best.sort()
print("Table-1 rectangle: cT range %.3f-%.3f m/s, f1 range %.3f-%.3f kHz" % (best[0][0], best[-1][0], best[0][1]/1e3, best[-1][1]/1e3))
cmid = float(cT2) ** 0.5
for f in (10e3, 15e3, 30e3, 65e3, 100e3):
    print(f"SS0 lambda at {f/1e3:.0f} kHz (cT centre) = {cmid/f*1000:.3f} mm")
# alternative closed forms tried for the 1.941 km/s line
alts = {
 "sqrt(E/rho)": (7.4e9/1230)**0.5,
 "sqrt(E/((1+nu)rho))": (7.4e9/(1.33*1230))**0.5,
 "sqrt(E/(2rho))": (7.4e9/(2*1230))**0.5,
 "sqrt(E/(rho(1-nu^2))) (plate S0)": (7.4e9/(1230*(1-0.33**2)))**0.5,
 "sqrt(E/(2(1-nu)rho))": (7.4e9/(2*0.67*1230))**0.5,
 "sqrt(lambda/rho)": ((7.4e9*0.33/(1.33*0.34))/1230)**0.5,
 "sqrt(E/(1.2(1+nu)rho)) [numerical coincidence]": (7.4e9/(1.2*1.33*1230))**0.5,
}
for k, v in alts.items():
    print(f"  {k:48s} {v:9.1f} m/s")
print("needed rho for cT=1941 m/s with E,nu centre:", 7.4e9/(2*1.33*1941**2))
print("needed G for cT=1941 m/s with rho centre:", 1230*1941**2/1e9, "GPa; implied nu =", 7.4e9/(2*1230*1941**2)-1)

# ---- Fig 5a digitization ----
a = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
r, g, b = a[..., 0], a[..., 1], a[..., 2]
green = (g - r > 60) & (g > 140) & (b > 100) & (b - r > 40) & (g - b > 0)
yc = np.polyfit([321, 534, 742, 955, 1167], [1.0, 0.8, 0.6, 0.4, 0.2], 1)
xc = np.polyfit([304, 470, 632, 798, 964, 1126, 1292, 1458, 1620.5], [10, 20, 30, 40, 50, 60, 70, 80, 90], 1)
print("\nf_kHz  fig5a_km/s  A0(Table1)  A0(Table1, cL misprint)  A0(cT=1941 scaled E)")
cT, cL = speeds(7.4e9, 0.33, 1230); cTm, cLm = speeds(7.4e9, 0.33, 1230, True)
# variant: keep nu, rho; choose E so that cT = 1941
Ealt = 1941**2 * 2 * 1.33 * 1230; cTa, cLa = speeds(Ealt, 0.33, 1230)
rows = []
for fk in (12, 15, 25, 35, 45, 55, 65, 75, 85, 95):
    x = int(round((fk - xc[1]) / xc[0]))
    ys = groups(np.where(green[115:1320, x])[0] + 115)  # centre of the line stroke
    fig = np.polyval(yc, ys[0]) if ys else float('nan')
    t = a0_speed(fk * 1e3, 0.004, cT, cL); m = a0_speed(fk * 1e3, 0.004, cTm, cLm); s = a0_speed(fk * 1e3, 0.004, cTa, cLa)
    rows.append((fk, fig, t, m, s))
    print(f"{fk:5d}  {fig:9.3f}  {t/1e3:9.3f}  {m/1e3:9.3f}  {s/1e3:9.3f}")
rel = [abs(f - t / 1e3) / f for _, f, t, _, _ in rows]
rels = [abs(f - s / 1e3) / f for _, f, _, _, s in rows]
print("max rel dev fig vs Table1 A0: %.3f ; vs cT=1941 variant: %.3f" % (max(rel), max(rels)))
# positive control for the A0 solver: thin-plate (Kirchhoff) limit c = sqrt(w) (D/rho h)^(1/4)
D = 7.4e9 * 0.004**3 / (12 * (1 - 0.33**2)); f = 1e3
ck = np.sqrt(2*np.pi*f) * (D / (1230 * 0.004))**0.25
print("solver control at 1 kHz: Rayleigh-Lamb %.3f m/s vs Kirchhoff %.3f m/s" % (a0_speed(f, 0.004, cT, cL), ck))
# Rayleigh limit control at high frequency
print("solver control at 2 MHz: A0 %.2f m/s (should approach Rayleigh speed ~0.93 cT = %.1f)" % (a0_speed(2e6, 0.004, cT, cL), 0.93*cT))

# variant: keep E and rho at Table-1 centre, choose nu so that cT = 1941 m/s (nu ~ -0.20)
nu_alt = 7.4e9 / (2 * 1230 * 1941**2) - 1
cTv, cLv = speeds(7.4e9, nu_alt, 1230)
print("\nvariant E=7.4 GPa, rho=1230, nu=%.4f -> cT=%.1f, cL=%.1f" % (nu_alt, cTv, cLv))
dev = []
for fk, fig, t, m, s in rows:
    v = a0_speed(fk * 1e3, 0.004, cTv, cLv); dev.append(abs(fig - v / 1e3) / fig)
    print(f"{fk:5d}  fig {fig:.3f}  A0(variant) {v/1e3:.3f}")
print("max rel dev fig vs nu-variant A0: %.3f" % max(dev))
