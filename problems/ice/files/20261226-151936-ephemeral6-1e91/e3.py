import sys, numpy as np, myharm as h
for p in sys.argv[1:]:
    L=open(p,encoding='utf-8').read().split('\n'); mdl=[w[6:] for w in L[1].split() if w.startswith('model=')][0]
    X=h.readxyz(p); c,R,B,m=h.init(X,mdl,h.MH)
    E0,g0=h.gen(c,R,B,mdl)
    c2,R2,E,gm=h.relax(c,R,B,mdl,rounds=3)
    O=X[:,0]; d=np.sqrt(((O[:,None]-O[None])**2).sum(-1)); np.fill_diagonal(d,9e9)
    print(f"{p.split('/')[-1]:45s} {mdl:10s} n={len(X)} E={E0:.4f} maxg={np.abs(g0).max():.1e} relaxed={E:.4f} drop={E0-E:.4f} minOO={d.min():.3f} max_nn={d.min(1).max():.3f}",flush=True)
