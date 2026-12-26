"""Heuristic search for 10 unit vectors with all pairwise dots in [A,B] U [-1,C]. Not a proof."""
import numpy as np, sys
from scipy.optimize import minimize
sys.path.insert(0,'.')
import importlib.util
A,B,C=0.469,0.530,-0.104
iu=np.triu_indices(10,1)
def pen(x):
    X=x.reshape(10,3); n=np.linalg.norm(X,axis=1); U=X/n[:,None]
    T=(U@U.T)[iu]
    v=np.where(T>B,T-B,np.where(T>=A,0.0,np.where(T>C,np.minimum(T-C,A-T),0.0)))
    return np.sum(v*v)
spec=importlib.util.spec_from_file_location('nc','ninecheck.py')
src=open('ninecheck.py',encoding='utf8').read()
ns={}
exec(src.split('for name, vs in (("A10"')[0].split('nine = [')[0].replace('mp.mp.dps = 50',''),ns)  # only defs
exec('nine = ['+src.split('nine = [')[1].split('n, f, b, an, af')[0],ns)
exec(src.split('def expand')[0].split('ok(min(an)')[0][:0],ns)
exec('def expand'+src.split('def expand')[1].split('for name, vs in (("A10"')[0],ns)
starts=[np.array(ns[k],float) for k in ('A10','B10','C10','D10','E10')]
rng=np.random.default_rng(20261226)
best=1e9
for k,S in enumerate(starts):
    for rep in range(40):
        X=S/np.linalg.norm(S,axis=1)[:,None]+rng.normal(0,0.02*(rep>0),S.shape)
        r=minimize(pen,X.ravel(),method='L-BFGS-B',options={'maxiter':3000,'ftol':1e-20,'gtol':1e-14})
        best=min(best,r.fun)
    print('start',k,'best penalty so far',best,flush=True)
nine=np.array(ns['nine'],float); nine/=np.linalg.norm(nine,axis=1)[:,None]
for rep in range(600):
    x10=rng.normal(size=3)
    X=np.vstack([nine,x10])+rng.normal(0,0.03,(10,3))
    r=minimize(pen,X.ravel(),method='L-BFGS-B',options={'maxiter':3000,'ftol':1e-20,'gtol':1e-14})
    best=min(best,r.fun)
print('nine+1 starts best',best,flush=True)
for rep in range(1500):
    r=minimize(pen,rng.normal(size=30),method='L-BFGS-B',options={'maxiter':3000,'ftol':1e-20,'gtol':1e-14})
    best=min(best,r.fun)
print('random starts best',best)
