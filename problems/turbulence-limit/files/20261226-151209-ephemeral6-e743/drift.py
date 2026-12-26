import numpy as np, os, sys, itertools
from scipy.optimize import linprog
D=sys.argv[1]; EX=sys.argv[2]
def load(fn):
    rows=[]
    for line in open(os.path.join(D,fn),encoding='utf-8',errors='replace'):
        try: rows.append([float(x) for x in line.split()])
        except: pass
    return np.array([r for r in rows if len(r)>=4])
Re=dict(B=495.6,C=1132.2,D=1972.0,E=3026.8,F=6006.4,G=12054.5)
fr=dict(B=500,C=1140,D=2000,E=3000,F=6000,G=12000)
cases={}
for k in 'BCDEFG':
    a=load(f'stat_new_Pipe_profiles_Retau{fr[k]}.dat'); y=a[:,0]; v=a[:,3]; cases[k]=(Re[k],y,v,0.006*v,0)
for tag,re in [('550',549),('1K',998),('2K',2001),('5K',5197)]:
    a=np.loadtxt(os.path.join(EX,f'PIPE_Re{tag}_RMS.dat'),comments='#'); sd=np.loadtxt(os.path.join(EX,f'PIPE_Re{tag}_RMS_stdev.dat'),comments='#')
    cases['Y%d'%re]=(re,a[:,2],a[:,5],sd[:,5],1)
def vertex(x,z):
    # z: (...,3)
    x0,x1,x2=x; 
    d01=(z[...,1]-z[...,0])/(x1-x0); d12=(z[...,2]-z[...,1])/(x2-x1)
    a=(d12-d01)/(x2-x0); b=d01-a*(x0+x1); c=z[...,0]-a*x0**2-b*x0
    xv=-b/(2*a); return c-b**2/(4*a)
def interval(y,v,s,q,ng=41):
    m=(y>=5)&(y<=40); idx=np.where(m)[0]
    lo=v-q*s; hi=v+q*s
    Lmin=np.inf; Umax=-np.inf; ncand=0
    for i in idx:
        others=[j for j in idx if j!=i]
        floor=max(lo[j] for j in others)
        if hi[i]<floor: continue
        ncand+=1
        g=[np.linspace(lo[j],hi[j],ng) for j in (i-1,i,i+1)]
        Z=np.stack(np.meshgrid(*g,indexing='ij'),-1).reshape(-1,3)
        ok=(Z[:,1]>=Z[:,0])&(Z[:,1]>=Z[:,2])&(Z[:,1]>=max([lo[j] for j in others if j not in (i-1,i+1)]+[-np.inf]))
        Z=Z[ok]
        if len(Z)==0: continue
        h=vertex(y[i-1:i+2],Z)
        Lmin=min(Lmin,h.min()); Umax=max(Umax,h.max())
    return Lmin,Umax,ncand
def minK(keys,law,q,ret_int=False):
    I={k:interval(cases[k][1],cases[k][2],cases[k][3],q) for k in keys}
    n=len(keys); # vars: z(n), b(n), beta, K
    X=lambda r: np.log(r) if law=='log' else -r**-0.25
    A_eq=[];b_eq=[];A_ub=[];b_ub=[]
    for i,k in enumerate(keys):
        row=np.zeros(2*n+2); row[i]=1; row[n+i]=-1; row[2*n]=-X(cases[k][0]); A_eq.append(row); b_eq.append(0)
    for ser in (0,1):
        ks=sorted([k for k in keys if cases[k][4]==ser],key=lambda k:cases[k][0])
        for a_,b_ in zip(ks[:-1],ks[1:]):
            ia,ib=keys.index(a_),keys.index(b_); dt=np.log2(cases[b_][0]/cases[a_][0])
            for sgn in (1,-1):
                row=np.zeros(2*n+2); row[n+ib]=sgn; row[n+ia]=-sgn; row[2*n+1]=-dt; A_ub.append(row); b_ub.append(0)
    bounds=[(I[k][0],I[k][1]) for k in keys]+[(None,None)]*n+[(0,None),(0,None)]
    c=np.zeros(2*n+2); c[-1]=1
    r=linprog(c,A_ub=np.array(A_ub),b_ub=b_ub,A_eq=np.array(A_eq),b_eq=b_eq,bounds=bounds,method='highs')
    return (r.x[-1] if r.success else np.nan), I
allk=list('BCDEFG')+['Y549','Y998','Y2001','Y5197']
_,I1=minK(allk,'log',1)
for k in allk: print(k,'q=1 interval %.5f %.5f'%I1[k][:2],'ncand',I1[k][2])
for name,keys in [('B-G+Yall',allk),('C-G+Y998..',list('CDEFG')+['Y998','Y2001','Y5197']),('D-G+Y2001..',list('DEFG')+['Y2001','Y5197'])]:
    out=[]
    for q in (1,2):
        for law in ('log','inv4'):
            out.append('q%d %s K=%.5f'%(q,law,minK(keys,law,q)[0]))
    print(name,' | '.join(out))
# analytic bound check
yl=I1['Y2001'][0]; yu=I1['Y998'][1]; a1=(yl-yu)/np.log2(2001/998)
gu=I1['G'][1]; el=I1['E'][0]; a2=(gu-el)/np.log2(12054.5/3026.8)
print('Y998->Y2001 min per-doubling %.5f, E->G max %.5f, half diff %.5f'%(a1,a2,(a1-a2)/2))
# min q for K=0
for name,keys in [('B-G+Yall',allk),('C-G+Y998..',list('CDEFG')+['Y998','Y2001','Y5197']),('D-G+Y2001..',list('DEFG')+['Y2001','Y5197'])]:
    res=[]
    for law in ('log','inv4'):
        lo,hi=0.0,4.0
        for _ in range(16):
            mid=(lo+hi)/2; K=minK(keys,law,mid)[0]
            if K<=1e-9: hi=mid
            else: lo=mid
        res.append('%s qmin~%.3f'%(law,hi))
    print(name,'K=0 :',' '.join(res))
