"""Negative controls for the evaluator (A15 sites from the catalog file)."""
import sys, json
import numpy as np
import flatpd as fp
e = {x["name"]: x for x in json.load(open(sys.argv[1], encoding="utf-8"))}["n20:Phys27"]
s = np.array(e["F"], float) % 1.0; H = np.array(e["H"], float)
P = fp.Problem(s, H)
L = P.L0; p = s @ L
# (a) plain Voronoi (all weights 0): volumes must be unequal
X = P.foam.vertices(p, np.zeros(P.n), L)
far, vol = P.foam.measures(X, p)
print("(a) Voronoi A15 volumes (period scaled to 4):", sorted(set(np.round(vol * 64 / np.linalg.det(L), 6))))
# (b) wrong combinatorics: move one Z12 site far enough that the Voronoi changes;
#     the fixed-combinatorics evaluator must reject the point
x = P.x0()
for shift in (0.002, 0.02, 0.08, 0.15):
    y = x.copy(); y[0:3] += shift          # site 1 moves along (1,1,1)
    S, d = P.evaluate(y)
    Sun, _ = P.evaluate(y, check=False)
    print("(b) shift %.3f: checked S = %s, unchecked S = %s" % (shift, S, Sun))
# (c) one-sided area counting gives half of S
S, d = P.evaluate(x)
print("(c) S = %.13f, one-sided = %.13f" % (S, S / 2))
# (d) stretch by diag(1,1,1.1) without re-optimising: S must rise above A15
y = x.copy(); y[-1] = 1.1
print("(d) A15 stretched 1.1 along z: S = %.13f" % P.evaluate(y)[0])
