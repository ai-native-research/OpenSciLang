"""Random moves inside the stretched-power-diagram family around each optimum.
Every trial point is again flat and equal-volume (weights re-solved)."""
import json, sys
import numpy as np
import flatpd as fp
cat = {e["name"]: e for e in json.load(open(sys.argv[1], encoding="utf-8"))}
for path in sys.argv[2:]:
    R = json.load(open(path, encoding="utf-8"))
    s = np.array(R["frac_sites"]); Lr = np.array(R["lattice_ref"]); G = np.array(R["G"])
    P = fp.Problem(s, Lr)              # topology rebuilt at the optimum itself
    P.w = np.array(R["weights"])
    x = P.x0()
    x[-5:] = [G[1, 0] / G[0, 0], G[1, 1] / G[0, 0], G[2, 0] / G[0, 0], G[2, 1] / G[0, 0], G[2, 2] / G[0, 0]]
    S0 = P.f(x)
    rng = np.random.default_rng(0)
    d = []
    for k in range(20):
        u = rng.normal(size=x.shape); u /= np.linalg.norm(u)
        P.w = np.array(R["weights"])
        d.append(P.f(x + 1e-3 * u) - S0)
    d = np.array(d)
    print("%s: S %.13f (stored %.13f); 20 random moves of size 1e-3: min dS %.2e, max dS %.2e, all > 0: %s"
          % (R["name"], S0, R["S"], d.min(), d.max(), bool((d > 0).all())), flush=True)
