"""Direct simulation (sample a, then bin in s) to test the reweighting reduction used in 02e1."""
import sys, numpy as np
from u_mc import orbits, MODELS
rng=np.random.default_rng(20261228)
CASES=[("thermal",-1.0,"sharp",0.3),("thermal",-1.0,"exp",0.1),("thermal",-1.5,"sharp",0.2),("thermal",-1.0,"sharp",0.03)]
HW=0.01  # half-width of s bin in dex
print("model,gamma,cut,x,n_in_bin,f12_w,f12_se,median_w")
for m,g,cut,x in CASES:
    lo,hi=(-1.5,0.0) if cut=="sharp" else (-1.5,1.5)
    if x<0.05: lo=-2.5
    us=[];ws=[]
    for _ in range(40):
        n=1_000_000
        s,u,*_=orbits(rng,n,MODELS[m])
        la=rng.uniform(lo,hi,n); a=10**la
        w=a**(g+1)*(np.exp(-a) if cut=="exp" else 1.0)  # dN/dlog a ∝ a^(gamma+1) phi(a/a2), a2=1
        S=a*s
        sel=np.abs(np.log10(S/x))<HW
        us.append(u[sel]); ws.append(w[sel])
    u=np.concatenate(us); w=np.concatenate(ws)
    f=w[u>1.2].sum()/w.sum()
    # effective-sample binomial SE
    neff=w.sum()**2/(w**2).sum(); se=np.sqrt(f*(1-f)/neff)
    o=np.argsort(u); c=np.cumsum(w[o]); med=u[o][np.searchsorted(c,c[-1]/2)]
    print("%s,%g,%s,%g,%d,%.6g,%.2g,%.5f"%(m,g,cut,x,len(u),f,se,med),flush=True)
