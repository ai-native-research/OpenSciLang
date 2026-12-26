import numpy as np, sys
sys.argv=['x','../data','../zen/ex']
exec(open('drift.py',encoding='utf-8').read().split('allk=list')[0])
from scipy.optimize import linprog
keys=list('CDEFG')+['Y998','Y2001','Y5197']
I={k:interval(cases[k][1],cases[k][2],cases[k][3],2) for k in keys}
def rng(law,K,Rn):
    X=lambda r: np.log(r) if law=='log' else -r**-0.25
    n=len(keys); N=2*n+2  # z,b,beta,(znew,bnew)
    A_eq=[];b_eq=[];A_ub=[];b_ub=[]
    def row(): return np.zeros(N+2)
    for i,k in enumerate(keys):
        r=row(); r[i]=1; r[n+i]=-1; r[2*n]=-X(cases[k][0]); A_eq.append(r); b_eq.append(0)
    r=row(); r[N]=1; r[N+1]=-1; r[2*n]=-X(Rn); A_eq.append(r); b_eq.append(0)
    for ser in (0,1):
        ks=sorted([k for k in keys if cases[k][4]==ser],key=lambda k:cases[k][0])
        pairs=[(keys.index(a),keys.index(b),np.log2(cases[b][0]/cases[a][0])) for a,b in zip(ks[:-1],ks[1:])]
        if ser==0: pairs.append((keys.index('G'),'new',np.log2(Rn/Re['G'])))
        for ia,ib,dt in pairs:
            for s in (1,-1):
                r=row(); 
                if ib=='new': r[N+1]=s
                else: r[n+ib]=s
                r[n+ia]=-s; A_ub.append(r); b_ub.append(K*dt)
    bounds=[I[k][:2] for k in keys]+[(None,None)]*n+[(0,None),(0,None),(None,None),(None,None)]
    bounds[2*n+1]=(0,0)
    out=[]
    for sg in (1,-1):
        c=np.zeros(N+2); c[N]=sg
        r=linprog(c,A_ub=np.array(A_ub),b_ub=b_ub,A_eq=np.array(A_eq),b_eq=b_eq,bounds=bounds,method='highs'); out.append(r.x[N] if r.success else np.nan)
    return out
for Rn in (20000,24000):
    for K in (0,0.01):
        lg=rng('log',K,Rn); pw=rng('inv4',K,Rn)
        print(Rn,K,'log [%.5f,%.5f] inv4 [%.5f,%.5f] gap %+.5f'%(lg[0],lg[1],pw[0],pw[1],lg[0]-pw[1]))
