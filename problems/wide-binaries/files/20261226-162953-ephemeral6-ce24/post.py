"""Scaling test, 5%/10% boundaries, and correction tests. Reads sweep.csv. Seed 20261228."""
import csv
import sys
import numpy as np
from perspective import measures, pair, iso_unit, theta_rad, bensby_velocities, unit

out = sys.argv[1]
log = open(f"{out}/output_post.txt", "w", encoding="utf-8")


def p(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.write(s + "\n")


rows = list(csv.DictReader(open(f"{out}/sweep.csv", encoding="utf-8")))
p("== 5. scaling: ratio * d * sqrt(M) / (s/1e4 au)^1.5 should be constant per case/measure ==")
K = {}
for case in ["a_iso40", "b_thin", "b_mix"]:
    for col in ["D1_med", "D1_p90", "D2_med", "D2_p90", "D3_med", "D3_p90"]:
        k = np.array([float(r[col]) * float(r["d_pc"]) * np.sqrt(float(r["M_sun"]))
                      / (float(r["s_au"]) / 1e4) ** 1.5 for r in rows if r["case"] == case])
        K[case, col] = np.median(k)
        p(f"{case:8s} {col}: k = {np.median(k):.3f} pc  (min {k.min():.3f}, max {k.max():.3f}, spread {k.std()/k.mean()*100:.2f}%)")

p("\n== 6. distance below which the MEDIAN ratio exceeds 5% / 10%: d* = k (s/10 kau)^1.5 / (f sqrt(M)) ==")
for case in ["a_iso40", "b_mix"]:
    for col in ["D1_med", "D2_med", "D3_med"]:
        p(f"{case} {col}:  s/kau -> d*(5%), d*(10%) in pc for M = 0.5 | 1 | 2")
        for s in [2, 5, 10, 20, 30, 50]:
            cells = []
            for M in [0.5, 1.0, 2.0]:
                base = K[case, col] * (s / 10) ** 1.5 / np.sqrt(M)
                cells.append(f"{base/0.05:8.1f},{base/0.10:7.1f}")
            p(f"   {s:3d}  " + " | ".join(cells))

p("\n== 7. corrections (b_mix velocities, s=30 kau, d=50 pc, 10^5 draws) ==")
rng = np.random.default_rng(20261228)
N = 100000
n1 = iso_unit(rng, N)
psi = rng.uniform(0, 2 * np.pi, N)
th = np.full(N, theta_rad(3e4, 50))
n2 = pair(n1, psi, th)
V = bensby_velocities(rng, N, ["thin", "thick", "halo"])
D1, D2, D3, A1, A2 = measures(n1, n2, V)


def vt(n):
    return V - np.sum(V * n, -1, keepdims=True) * n


nm = unit(n1 + n2)
e = unit(n2 - n1 - np.sum((n2 - n1) * nm, -1, keepdims=True) * nm)
dv = vt(n1) - vt(n2)
dvm = dv - np.sum(dv * nm, -1, keepdims=True) * nm
for label, Vr in [("exact V.n_m", np.sum(V * nm, -1)),
                  ("RV of star 1 only (V.n1)", np.sum(V * n1, -1)),
                  ("RV of star 1 with 1 km/s error", np.sum(V * n1, -1) + rng.normal(0, 1, N)),
                  ("no RV: V_r = 0", np.zeros(N)),
                  ("no RV: V_r = population mean along n_m", None)]:
    if Vr is None:
        # mean heliocentric velocity of the mixture projected on n_m (no per-star RV)
        meanV = bensby_velocities(np.random.default_rng(1), 400000, ["thin", "thick", "halo"]).mean(0)
        Vr = nm @ meanV
    corr = th[:, None] * Vr[:, None] * e   # first-order model: vt1 - vt2 ~ theta V_r e (sky part)
    res = np.linalg.norm(dvm - corr, axis=1)
    p(f"{label:42s}: residual median {np.median(res):.5f} km/s, p90 {np.quantile(res, .9):.5f}"
      f"  (uncorrected D2 median {np.median(D2):.5f}, p90 {np.quantile(D2, .9):.5f})")
p(f"naive component difference D3: median {np.median(D3):.5f}, p90 {np.quantile(D3, .9):.5f} km/s;"
  f" D3/D2 median {np.median(D3/D2):.3f}")
log.close()
