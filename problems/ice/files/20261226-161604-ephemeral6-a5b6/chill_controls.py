"""Positive/negative controls for the CHILL+ implementation in tipcheck.py."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tipcheck as T

d = 2.76
def ball(pts, R):
    c = pts.mean(0)
    pts = pts[np.linalg.norm(pts - c, axis=1) < R]
    return np.repeat(pts[:, None], 3, axis=1)

# ice Ic: diamond lattice
a = d * 4 / np.sqrt(3)
basis = np.array([[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]])
basis = np.vstack([basis, basis + .25])
P = np.array([(np.array(ijk) + b) * a for ijk in np.ndindex(5,5,5) for b in basis])
ic = ball(P, 10.0)
# ice Ih: wurtzite lattice, ideal c/a
ah = d * np.sqrt(8 / 3)
ch = ah * np.sqrt(8 / 3)
A1, A2, A3 = np.array([ah,0,0]), np.array([-ah/2, ah*np.sqrt(3)/2, 0]), np.array([0,0,ch])
fb = [(1/3,2/3,0),(2/3,1/3,.5),(1/3,2/3,3/8),(2/3,1/3,7/8)]
P = np.array([(i+f[0])*A1+(j+f[1])*A2+(k+f[2])*A3 for i,j,k in np.ndindex(8,8,5) for f in fb])
ih = ball(P, 10.0)
# negative: random close-packed-ish points, min distance 2.5, radius 9 A
rng = np.random.default_rng(1)
pts = []
while len(pts) < 120:
    x = rng.uniform(-9, 9, 3)
    if np.linalg.norm(x) < 9 and all(np.linalg.norm(x - p) > 2.5 for p in pts):
        pts.append(x)
rnd = np.repeat(np.array(pts)[:, None], 3, axis=1)
# perturbed Ih (thermal-like noise 0.15 A)
ihn = ih + rng.normal(0, 0.15, (len(ih), 1, 3))

for name, m in [("Ic ball", ic), ("Ih ball", ih), ("Ih + 0.15 A noise", ihn), ("random", rnd)]:
    for mode in ["nearest4", "exact4"]:
        lab, nbs, D = T.chill(m, 3.5, mode)
        core = T.largest_ice(m, mode)[0]
        u, c = np.unique(lab.astype(str), return_counts=True)
        print(f"{name:18s} N={len(m):3d} {mode:8s} largest ice={core:3d}  labels={dict(zip(u, c))}")
