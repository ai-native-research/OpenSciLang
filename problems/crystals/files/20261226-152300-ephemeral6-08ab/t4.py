import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stack import *
from scipy.optimize import minimize
l0 = 0.5618072330542515
random.seed(7)
res=[]
pats=set()
for N in range(1,7):
    for s in itertools.product([1,-1],repeat=N):
        if s[0]!=1: continue
        alt = (N%2==0 and all(s[i]!=s[(i+1)%N] for i in range(N)))
        if alt: continue
        pats.add(s)
pats=sorted(pats,key=len)
worst=(1e9,None)
for s in pats:
    N=len(s)
    best=(1e9,None)
    for st in range(3):
        x0=[l0+random.choice([0,0.001,0.05,0.3])*random.random() for _ in range(N)]+[random.uniform(0.96,0.99)]
        f=lambda x: 1e4*delta(list(s),list(x[:N]),x[N],K=24)
        r=minimize(f,x0,method='L-BFGS-B',bounds=[(l0,2.5)]*N+[(0.96,0.99)],options={'maxiter':200})
        if r.fun<best[0]: best=(r.fun/1e4,r.x)
    res.append((s,best[0]))
    if best[0]<worst[0]: worst=(best[0],s,best[1])
for s,v in res: print(''.join('+' if c>0 else '-' for c in s), '%.3e'%v)
print('worst', worst)
