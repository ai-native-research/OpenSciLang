"""Check which catalog entries reproduce their TCP topology as a Voronoi diagram."""
import sys, json, time
import numpy as np
import flatpd as fp
data = {e["name"]: e for e in json.load(open(sys.argv[1], encoding="utf-8"))}
for name in sys.argv[2:]:
    e = data[name]; s = np.array(e["F"], float) % 1.0; H = np.array(e["H"], float)
    t = time.time()
    try:
        P = fp.Problem(s, H)
        nf = P.foam.nfaces
        # neighbour sets vs catalog list S
        ok = sorted(nf) == sorted(e["Z"]) and all(nf[i] == e["Z"][i] for i in range(len(nf)))
        S0 = P.f(P.x0())
        print(name, e["group"], "n", P.n, "Voronoi faces == coordination:", ok, "equal-volume power diagram S0 %.10f" % S0, "%.1fs" % (time.time() - t), flush=True)
    except Exception as ex:
        print(name, "FAILED", ex, flush=True)
