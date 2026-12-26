"""Negative control: a hard cutoff at r = 6 without tail, at the full-potential optimal scale, puts FCC below HCP.
A search scored this way would report a false counterexample."""
import math, numpy as np
from six import energy_grad, pack, reduce_cell
from ewald import best
c = 1.632763304937709
hcpL = np.array([[1, 0, 0], [0.5, math.sqrt(3) / 2, 0], [0, 0, c]]); hcpf = np.array([[0, 0, 0], [1 / 3, 1 / 3, 0.5]])
fccL, fccf = reduce_cell(np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float), np.zeros((1, 3)))
for name, L, f in (("hcp", hcpL, hcpf), ("fcc", fccL, fccf)):
    E, s = best(L, f)
    x = pack(L * s, f)
    rc = 6.0
    Ecut, _ = energy_grad(x, len(f), rc, False)
    rho = len(f) / abs(np.linalg.det(L * s))
    tail = 2 * math.pi * rho * (rc ** -9 / 9 - 2 * rc ** -3 / 3)
    for rc2 in (4.0, 8.0):
        Ert, _ = energy_grad(x, len(f), rc2, False)
        print(f"{name}: search energy with cutoff {rc2} plus continuum tail {Ert:.8f}")
    print(f"{name}: Ewald {E:.10f}; hard cutoff 6 without tail {Ecut - tail:.8f}")
