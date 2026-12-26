"""Larger sample (3.2e7, seed 99) for the tail change, thermal, sharp cut, gamma=-1 and -1.5."""
import numpy as np
from u_mc import orbits
rng=np.random.default_rng(99)
X=[0.1,0.2,0.3,0.5]; G=[-1.0,-1.5]
acc={(g,x):[] for g in G for x in X}; base={g:[] for g in G}
for b in range(128):
    s,u,*_=orbits(rng,250000,1.0)
    for g in G:
        w=s**(-(1+g)); t=u>1.2
        base[g].append((w[t].sum(),w.sum()))
        for x in X:
            m=s>=x; acc[(g,x)].append((w[t&m].sum(),w[m].sum()))
for g in G:
    B=np.array(base[g]); f0=B[:,0].sum()/B[:,1].sum()
    print("gamma=%g baseline f12=%.6f"%(g,f0))
    for x in X:
        A=np.array(acc[(g,x)])
        tot=(A[:,0].sum()/A[:,1].sum())/f0-1
        # jackknife over 128 batches
        jk=[]
        for i in range(128):
            a=np.delete(A,i,0); bb=np.delete(B,i,0)
            jk.append((a[:,0].sum()/a[:,1].sum())/(bb[:,0].sum()/bb[:,1].sum())-1)
        jk=np.array(jk); se=np.sqrt(127/128*((jk-jk.mean())**2).sum())
        print("  sharp x=%.1f df12=%+.2f%% +- %.2f%% (jackknife)"%(x,100*tot,100*se))
