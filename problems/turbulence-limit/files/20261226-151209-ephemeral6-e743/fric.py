# q=0, K=0: only per-case friction-velocity factor f_i in [1-eta,1+eta]; Re->Re f, peak->P/f^2
import numpy as np
from scipy.optimize import minimize_scalar
P=np.load('P.npy',allow_pickle=True).item()
Re=dict(C=1132.2,D=1972.0,E=3026.8,F=6006.4,G=12054.5)
Yc={998:7.96943,2001:8.52247,5197:9.11501}
series=[[(Re[k],P[k]) for k in 'CDEFG'],[(r,p) for r,p in Yc.items()]]
def gap(beta,eta,X):
    worst=-np.inf
    for s in series:
        lo=max(p/(1+eta)**2-beta*X(r*(1+eta)) for r,p in s)
        hi=min(p/(1-eta)**2-beta*X(r*(1-eta)) for r,p in s)
        worst=max(worst,lo-hi)
    return worst
for law,X,br in [('log',np.log,(0.01,3)),('inv4',lambda r:-r**-0.25,(0.1,80))]:
    def feas(eta):
        bs=np.linspace(*br,4001); g=np.array([gap(b,eta,X) for b in bs]); i=np.argmin(g)
        r=minimize_scalar(lambda b:gap(b,eta,X),bounds=(bs[max(i-1,0)],bs[min(i+1,len(bs)-1)]),method='bounded')
        return min(g[i],r.fun)<=0
    lo,hi=0,0.02
    for _ in range(30):
        m=(lo+hi)/2
        if feas(m): hi=m
        else: lo=m
    print(law,'min eta for K=0,q=0: %.4f%%'%(100*hi))
