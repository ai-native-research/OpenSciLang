"""Describe a close-packed endpoint: find the common close-packed plane, layer heights and stacking letters."""
import sys, json, itertools
from fractions import Fraction
import numpy as np
for fn in sys.argv[1:]:
    d = json.load(open(fn)); L = np.array([[float(Fraction(x)) for x in v] for v in d["cell"]]); f = np.array([[float(Fraction(x)) for x in v] for v in d["atoms"]])
    n = len(f); pos = f @ L
    sh = np.array(list(itertools.product(range(-3, 4), repeat=3)), float) @ L
    # neighbour vectors of atom 0
    v = (pos[None, :, :] - pos[0] + sh[:, None, :]).reshape(-1, 3); r = np.linalg.norm(v, axis=1)
    nb = v[(r > 1e-9) & (r < 1.15 * r[r > 1e-9].min())]
    # plane normal: cross product of a pair of neighbours whose plane holds 6 neighbours, valid for all atoms
    best = None
    for a, b in itertools.combinations(nb, 2):
        nrm = np.cross(a, b)
        if np.linalg.norm(nrm) < 1e-6: continue
        nrm /= np.linalg.norm(nrm)
        k = np.sum(np.abs(nb @ nrm) < 0.05)
        if k == 6: best = nrm; break
    h = pos @ best; order = np.argsort(h)
    # lateral letter: project onto plane, express in triangular basis of in-plane neighbours
    inpl = nb[np.abs(nb @ best) < 0.05]
    e1 = inpl[0]; e2 = [w for w in inpl if abs(np.dot(w, e1) / np.dot(e1, e1) - 0.5) < 0.05][0]
    M = np.array([e1, e2, best]).T
    letters = []
    for i in order:
        c = np.linalg.solve(M, pos[i] - pos[order[0]])
        k = round((c[0] + c[1]) * 3) % 3   # A/B/C sublattice index of the in-plane offset
        letters.append("ABC"[k])
    gaps = np.diff(np.sort(h))
    print(f"{fn}: n={n}, period along normal {abs(np.dot(L[np.argmax(np.abs(L @ best))], best)):.6f}, layers {''.join(letters)}, spacings/a = {np.round(gaps / np.linalg.norm(e1), 6)}, a = {np.linalg.norm(e1):.9f}")
