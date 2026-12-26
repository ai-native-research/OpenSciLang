"""Sensitivity of kZ to the 3D separation cap r_max. Usage: python cap_check.py OUTDIR"""
import sys, os
import numpy as np
from depth import *
rng = np.random.default_rng(20261228)
N = 200_000; s = 2e4; d = 100.0
vc = vcirc(1.0, s); kf = d / (s / 1e4) ** 1.5
lines = ["s=20 kau, d=100 pc, M=1, gauss25; kZ median / 90% for cap r_max (pc):"]
for beta in [1.0, 1.6]:
    for rmax_pc in [0.15, 0.25, 0.5, 1.0, 10.0]:
        xm = np.sqrt((rmax_pc * AU_PER_PC / s) ** 2 - 1)
        n1 = iso(rng, N); e = tangent_basis(n1, rng)
        z = s * x_samples(rng, N, beta, xm); V = velocities(rng, N, "gauss25")
        T, _, _ = spurious(n1, e, s, z, d, V); E, _, _ = spurious(n1, e, s, 0.0, d, V)
        k = np.linalg.norm(T - E, axis=1) / vc * kf
        lines.append("  beta=%.1f r_max=%5.2f  kZ med %.3f  q90 %.3f" % (beta, rmax_pc, np.median(k), np.quantile(k, .9)))
open(os.path.join(sys.argv[1], "output_cap.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
