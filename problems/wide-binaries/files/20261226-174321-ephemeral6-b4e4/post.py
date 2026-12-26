"""Distance thresholds d* (pc) below which the median ratio exceeds 5% / 10%, M=1. Usage: python post.py OUTDIR"""
import sys, os, csv
import numpy as np
out = sys.argv[1]
rows = list(csv.DictReader(open(os.path.join(out, "sweep.csv"))))
lines = []
for model in ["iso40", "gauss25"]:
    for beta in ["1.0", "1.6"]:
        R = [r for r in rows if r["model"] == model and r["beta"] == beta]
        k = {q: np.mean([float(r[q]) for r in R]) for q in ["kE_med", "kZ_med", "kT_med"]}
        lines.append(f"{model} beta={beta}: kE={k['kE_med']:.3f} kZ={k['kZ_med']:.3f} kT={k['kT_med']:.3f} kZ/kE={k['kZ_med']/k['kE_med']:.3f}")
        for s in [5, 10, 20, 30, 50]:
            f = (s / 10) ** 1.5
            lines.append("   s=%2d kau  E: %6.1f %6.1f | Z: %6.1f %6.1f | T: %6.1f %6.1f" % (
                s, k["kE_med"] * f / .05, k["kE_med"] * f / .10, k["kZ_med"] * f / .05, k["kZ_med"] * f / .10,
                k["kT_med"] * f / .05, k["kT_med"] * f / .10))
# parallax-noise alternative (own distances): derived estimate, not simulated
lines.append("own-distance alternative: noise/Z ~ sqrt(2)*sig_plx[mas]*d^2/1000*206264.8/(x_med*s[au]), x_med=0.484 (beta=1.6)")
for sig in [0.02, 0.05]:
    for d, s in [(50, 2e4), (100, 2e4), (100, 1e4)]:
        lines.append("   sig=%.2f mas d=%d pc s=%d kau: %.1f" % (sig, d, s / 1e3, np.sqrt(2) * sig * d ** 2 / 1000 * 206264.8 / (0.484 * s)))
open(os.path.join(out, "output_post.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
