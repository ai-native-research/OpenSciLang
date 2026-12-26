"""Usage: python run.py TCP_ALL_JSON NAME [nostretch] [fixsites] [jitter=SEED]
NAME = kelvin (BCC, built here) or an entry name of tcp_all.json (data only).
Writes NAME-tag.json with the optimised geometry and prints a log."""
import json, sys, time
import numpy as np
import flatpd as fp


def load(path, name):
    if name == "kelvin":
        return np.array([[0, 0, 0], [.5, .5, .5]]), np.eye(3), [14, 14]
    for e in json.load(open(path, encoding="utf-8")):
        if e["name"] == name:
            return np.array(e["F"], float) % 1.0, np.array(e["H"], float), list(e["Z"])
    raise KeyError(name)


def main():
    path, name = sys.argv[1], sys.argv[2]
    opts = sys.argv[3:]
    stretch = "nostretch" not in opts
    move = "fixsites" not in opts
    seed = None
    for o in opts:
        if o.startswith("jitter="):
            seed = int(o.split("=")[1])
    s, H, Z = load(path, name)
    t0 = time.time()
    if seed is not None:
        rng = np.random.default_rng(seed)
        s = (s + rng.normal(0, 0.01, s.shape)) % 1.0
    P = fp.Problem(s, H, stretch=stretch, move_sites=move)
    nf = P.foam.nfaces
    print(name, "n =", P.n, "faces per cell match coordination:", sorted(nf) == sorted(Z),
          "face histogram", {k: nf.count(k) for k in sorted(set(nf))})
    tag = "-".join(opts) if opts else "free"
    res, f0 = P.optimise(log=print)
    S, d = P.evaluate(res.x)
    # full recomputation of the power diagram at the optimum (independent of the
    # fixed-combinatorics evaluator)
    topo2 = fp.topology(d["p"], d["w"], d["L"])
    same = sorted(len(c["faces"]) for c in topo2) == sorted(nf) and \
        all(sorted(a[0] for a in c["faces"]) == sorted(b[0] for b in c0["faces"])
            for c, c0 in zip(topo2, P.topo))
    F2 = fp.Foam(topo2, P.n)
    X2 = F2.vertices(d["p"], d["w"], d["L"])
    far2, vol2 = F2.measures(X2, d["p"], d["G"])
    S2 = fp.S_value(far2, P.n, d["L"], d["G"])
    Vt = np.linalg.det(d["L"]) / P.n
    # Monte Carlo covering test in the reference frame: each random point has
    # exactly one minimal-power site (ties have measure zero)
    rng = np.random.default_rng(1)
    U = rng.random((20000, 3)) @ d["L"]
    T = fp.IMG @ d["L"]
    Q = (d["p"][:, None, :] + T[None]).reshape(-1, 3)
    pw = ((U[:, None, :] - Q[None]) ** 2).sum(-1) - np.repeat(d["w"], 27)[None]
    owner = pw.argmin(1) // 27
    frac = np.bincount(owner, minlength=P.n) / len(U)
    Gs = d["G"]
    sv = np.linalg.svd(Gs, compute_uv=False)
    print("start S %.13f  final S %.13f  (BFGS %s, nit %d, |g| %.2e, %d evals)" %
          (f0, S, res.success, res.nit, np.abs(res.jac).max(), P.nfev))
    print("recomputed power diagram: same faces %s, S %.13f, max |V/Vbar-1| %.2e" %
          (same, S2, np.abs(vol2 / Vt - 1).max()))
    print("MC volume fractions: min %.4f max %.4f (expected %.4f)" % (frac.min(), frac.max(), 1 / P.n))
    print("stretch G singular values ratio:", np.round(sv / sv.max(), 9))
    print("time %.1f s" % (time.time() - t0))
    out = dict(name=name, opts=opts, n=P.n, S=S, S_recomputed=S2, start_S=f0,
               lattice_ref=d["L"].tolist(), G=d["G"].tolist(),
               final_lattice=(d["L"] @ d["G"]).tolist(),
               frac_sites=d["s"].tolist(), weights=d["w"].tolist(),
               note="power diagram of sites frac_sites@lattice_ref with weights, Euclidean, then x->x@G")
    json.dump(out, open("%s-%s.json" % (name.replace(":", "_"), tag), "w"), indent=1)


if __name__ == "__main__":
    main()
