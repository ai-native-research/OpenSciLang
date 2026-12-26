"""Batch SE of the relative change of P(u>1.2) under sharp truncation (thermal), two seeds."""
import numpy as np
from u_mc import orbits
for seed in [20261227, 777]:
    rng=np.random.default_rng(seed)
    for g in [-1.0,-1.5]:
        beta=-(1+g)
        res={x:[] for x in [0.1,0.2,0.55,0.56,0.6]}
        for b in range(16):
            s,u,*_=orbits(rng,250000,1.0)
            w=s**beta; f0=w[u>1.2].sum()/w.sum()
            for x in res:
                ww=w*(s>=x); res[x].append(ww[u>1.2].sum()/ww.sum()/f0-1)
        for x,v in res.items():
            v=np.array(v)*100
            print("seed=%d gamma=%g sharp x=%.2f  df12 mean of batches=%+.2f%%  batchSE=%.2f%%  max batch=%+.2f%%"%(seed,g,x,v.mean(),v.std(ddof=1)/4,v.max()))
