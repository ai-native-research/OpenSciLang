"""Cross-relax every TIP4P-class ice-baseline structure in the other two models
and compare endpoints with the target model's own structures and with the
record's 13 attached structures. Also: perturbation controls."""
import sys, os, time, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tipcheck as T

base, check, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
models = ["tip4p", "tip4p-2005", "tip4p-ice"]
sizes = [90, 123, 150, 175, 200, 293]

def doo(m):
    o = m[:, 0]
    D = np.linalg.norm(o[:, None] - o[None], axis=2)
    return np.sort(D[np.triu_indices(len(o), 1)])

# reference structures: own model originals + record's attachments
refs = {}
for mod in models:
    for n in sizes:
        for tag in ["", "-ice"]:
            m, _ = T.read(f"{base}/{mod}-n{n}{tag}.xyz")
            refs[(mod, n, f"orig{tag}")] = (T.com_torque(m, mod)[0], doo(m))
for f in sorted(os.listdir(check)):
    if f.endswith(".xyz"):
        m, c = T.read(f"{check}/{f}")
        mod = c.split("model=")[1].split()[0]
        n = len(m)
        refs[(mod, n, "rec:" + f)] = (T.com_torque(m, mod)[0], doo(m))

def same(E, d, key):
    E2, d2 = refs[key]
    return abs(E - E2) < 0.01 and len(d) == len(d2) and np.abs(d - d2).max() < 0.01

t0 = time.time()
rows = []
for src in models:
    for tgt in models:
        if src == tgt:
            continue
        for n in sizes:
            for tag in ["", "-ice"]:
                m, _ = T.read(f"{base}/{src}-n{n}{tag}.xyz")
                m2, E, mf, mt = T.relax(m, tgt)
                d = doo(m2)
                match = [k[2] for k in refs if k[0] == tgt and k[1] == n and same(E, d, k)]
                Eorig = refs[(tgt, n, f"orig{tag}")][0]
                lab = T.largest_ice(m2, "nearest4")[0], T.largest_ice(m2, "exact4")[0]
                rows.append((src, tgt, n, tag, E, E - Eorig, mf, mt, match, lab))
                print(f"{src:10s}->{tgt:10s} n={n:3d}{tag:4s} E={E:12.4f} E-orig={E-Eorig:+9.3f} maxF={mf:.0e} maxT={mt:.0e} core(n4/ex4)={lab} match={match}", flush=True)
                if not any(x.startswith("orig") for x in match):
                    T.write(f"{out}/{tgt}-n{n}{tag}-from-{src}.xyz", m2,
                            f"model={tgt} n={n} E={E:.6f} kJ/mol relaxed from {src}-n{n}{tag}.xyz (independent re-run)")
print(f"total time {time.time()-t0:.0f}s")
