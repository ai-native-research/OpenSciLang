"""Small independent basin hopping (single/double molecule reorientation about O + relax).
usage: python bh.py start.xyz want_ice(0/1) seconds seed out.xyz"""
import sys, time, numpy as np, myharm as h
sys.path.insert(0, sys.argv[6]); import water
p, want, secs, seed, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(seed); model = "tip4p"; kT = 2.5
X = h.readxyz(p); c, R, B, m = h.init(X, model, h.MH)
c, R, E, _ = h.relax(c, R, B, model, rounds=2)
def atoms(c, R): return h.sites(c, R, B)[:, :3]
def core(c, R): return len(water.ice([[list(map(float, a)) for a in mol] for mol in atoms(c, R)])[1])
E0 = E; best = (E, c.copy(), R.copy(), core(c, R)); cur = (E, c, R)
t0 = time.time(); steps = acc = rej = 0
while time.time() - t0 < secs:
    steps += 1
    Ec, cc, RR = cur[0], cur[1].copy(), cur[2].copy()
    k = rng.integers(1, 3)
    for i in rng.choice(len(cc), k, replace=False):
        ax = rng.normal(size=3); ax /= np.linalg.norm(ax); ang = rng.uniform(np.pi/3, np.pi)
        Rot = h.rot(ax*ang); O = (RR[i] @ B[0]) + cc[i]
        RR[i] = Rot @ RR[i]; cc[i] = O - RR[i] @ B[0]   # rotate about O
    cn, Rn, En, _ = h.relax(cc, RR, B, model, rounds=1)
    if En < Ec or rng.random() < np.exp(-(En - Ec) / kT):
        co = core(cn, Rn)
        if (co >= 10) != bool(want): rej += 1; continue
        cur = (En, cn, Rn); acc += 1
        if En < best[0] - 1e-6:
            best = (En, cn.copy(), Rn.copy(), co)
cb, Rb, Eb, gm = h.relax(best[1], best[2], B, model, rounds=3)
A = atoms(cb, Rb)
with open(out, "w") as f:
    f.write(f"{3*len(A)}\nmodel=tip4p E={Eb:.4f} verification basin hopping seed={seed}\n")
    for mol in A:
        for nm, a in zip("OHH", mol): f.write(f"{nm} {a[0]:.10f} {a[1]:.10f} {a[2]:.10f}\n")
print(f"{p.split('/')[-1]} want_ice={want} seed={seed} secs={secs:.0f} steps={steps} accepted={acc} rejected_core={rej} start={E0:.4f} best={Eb:.4f} improvement={E0-Eb:.4f} core={best[3]} maxg={gm:.1e}")
