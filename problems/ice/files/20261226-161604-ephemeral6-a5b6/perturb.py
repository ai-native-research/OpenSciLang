"""Negative/robustness controls: (1) wrong-model energies; (2) random rigid-body
kicks (0.05 A, 0.05 rad) of each of the record's 13 structures, then re-relax."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tipcheck as T
d = sys.argv[1]
rng = np.random.default_rng(7)
for f in sorted(os.listdir(d)):
    if not f.endswith(".xyz"): continue
    m, c = T.read(f"{d}/{f}")
    mod = c.split("model=")[1].split()[0]
    E0 = T.com_torque(m, mod)[0]
    wrong = {k: T.com_torque(m, k)[0] - E0 for k in T.MODELS if k != mod}
    res = []
    for k in range(3):
        x = np.concatenate([rng.normal(0, .05, (len(m), 1, 3)), rng.normal(0, .05, (len(m), 1, 3))], axis=1)
        kick = T.place(m, x.ravel())
        Ek = T.com_torque(kick, mod)[0]
        m2, E, mf, mt = T.relax(kick, mod)
        res.append((Ek - E0, E - E0))
    print(f"{f:42s} E0={E0:.4f} other-model shifts={ {k: round(v,1) for k,v in wrong.items()} } kicks(dE_kick, dE_relaxed)={[(round(a,1), round(b,4)) for a,b in res]}", flush=True)
