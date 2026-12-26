import math, numpy as np, sys
from ewald import best
c = 1.632763304937709
hcpL = np.array([[1, 0, 0], [0.5, math.sqrt(3) / 2, 0], [0, 0, c]]); hcpf = np.array([[0, 0, 0], [1 / 3, 1 / 3, 0.5]])
fccL = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float); fccf = np.zeros((1, 3))
for name, L, f in (("hcp(c/a=1.632763305)", hcpL, hcpf), ("hcp-ideal", np.array([[1,0,0],[0.5,math.sqrt(3)/2,0],[0,0,math.sqrt(8/3)]]), hcpf), ("fcc", fccL, fccf), ("bcc", np.array([[-1,1,1],[1,-1,1],[1,1,-1]],float), fccf)):
    e, s = best(L, f); print(f"{name}: {e:.12f} scale {s:.9f}")
# supercell invariance: hcp as 6 atom cell (1x1x3? use 3 x along a1)
L6 = hcpL.copy(); L6[0] *= 3
f6 = np.array([[ (i + fx) / 3, fy, fz] for i in range(3) for fx, fy, fz in hcpf])
e, s = best(L6, f6); print(f"hcp 6-atom supercell: {e:.12f}")
