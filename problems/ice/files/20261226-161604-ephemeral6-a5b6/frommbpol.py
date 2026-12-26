"""Extra starting points: rigidify each MB-pol structure of ice-baseline to the
TIP4P geometry (O-H 0.9572 A, 104.52 deg, O and bisector kept) and relax it
rigidly in each TIP4P-class model. Compare with the lowest values known so far."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tipcheck as T
base, out = sys.argv[1:3]
os.makedirs(out, exist_ok=True)
def rigidify(m):
    o = m[:, 0]; u = m[:, 1] - o; v = m[:, 2] - o
    u /= np.linalg.norm(u, axis=1)[:, None]; v /= np.linalg.norm(v, axis=1)[:, None]
    z = u + v; z /= np.linalg.norm(z, axis=1)[:, None]
    x = u - v; x /= np.linalg.norm(x, axis=1)[:, None]
    a = np.radians(104.52) / 2; r = 0.9572
    h1 = o + r * np.cos(a) * z + r * np.sin(a) * x
    h2 = o + r * np.cos(a) * z - r * np.sin(a) * x
    return np.stack([o, h1, h2], 1)
for mod in T.MODELS:
    for n in [90, 123, 150, 175, 200, 293]:
        for tag in ["", "-ice"]:
            m, _ = T.read(f"{base}/mb-pol-n{n}{tag}.xyz")
            r = rigidify(m)
            m2, E, mf, mt = T.relax(r, mod)
            core = T.largest_ice(m2, "nearest4")[0], T.largest_ice(m2, "exact4")[0]
            T.write(f"{out}/{mod}-n{n}{tag}-from-mb-pol.xyz", m2, f"model={mod} n={n} E={E:.6f} kJ/mol rigidified mb-pol-n{n}{tag}.xyz, rigid-body relaxed")
            print(f"{mod:10s} n={n:3d}{tag:4s} E={E:12.4f} maxF={mf:.0e} maxT={mt:.0e} core(n4/ex4)={core}", flush=True)
