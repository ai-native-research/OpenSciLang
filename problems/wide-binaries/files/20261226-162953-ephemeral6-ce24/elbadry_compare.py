"""Order-of-magnitude comparison with El-Badry 2019 Sec. 2.1 inputs: 3D Gaussian V, sigma_1D=25 km/s.
Distance 34 pc is implied by his statement s~0.1 pc <-> theta~10 arcmin (0.1 pc / 10 arcmin = 34.4 pc).
Reports the median |per-component| naive difference (his Eq. 1 is per component). Seed 20261229."""
import sys
import numpy as np
from perspective import measures, pair, iso_unit, east_north, unit
rng = np.random.default_rng(20261229)
N = 200000
out = open(sys.argv[1] + "/output_elbadry.txt", "w", encoding="utf-8")
for d in [34.4, 100.0]:
    for s_pc in [0.1, 1.0, 10.0]:
        th = np.full(N, s_pc / d)  # exact angle s/d rad
        n1 = iso_unit(rng, N); ps = rng.uniform(0, 2*np.pi, N)
        n2 = pair(n1, ps, th)
        V = rng.normal(0, 25, (N, 3))
        vt = lambda n: V - np.sum(V*n, -1, keepdims=True)*n
        E1, N1 = east_north(n1); E2, N2 = east_north(n2)
        dE = np.sum(vt(n1)*E1, -1) - np.sum(vt(n2)*E2, -1)
        dN = np.sum(vt(n1)*N1, -1) - np.sum(vt(n2)*N2, -1)
        comp = np.abs(np.r_[dE, dN])
        D1, D2, D3, _, _ = measures(n1, n2, V)
        line = (f"d={d} pc s={s_pc} pc theta={np.degrees(s_pc/d)*60:.2f} arcmin: median |dv_component| (naive) = "
                f"{np.median(comp):.3f} km/s; median D2 = {np.median(D2):.3f}; median D3 = {np.median(D3):.3f}")
        print(line); out.write(line + "\n")
