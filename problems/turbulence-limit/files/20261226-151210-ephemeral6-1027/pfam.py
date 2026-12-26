import numpy as np, os, sys
from scipy import stats
P=np.load('P.npy',allow_pickle=True).item()
EX=sys.argv[1]
Re=dict(B=495.6,C=1132.2,D=1972.0,E=3026.8,F=6006.4,G=12054.5)
T=dict(B=192.9,C=50.4,D=45.1,E=26.9,F=18.2,G=6.99)
s1,s2=0.0625,0.1246
def rpeak(y,v):
    m=(y>=5)&(y<=40); idx=np.where(m)[0]; i=idx[np.argmax(v[idx])]
    c=np.polyfit(y[i-1:i+2],v[i-1:i+2],2); xv=-c[1]/(2*c[0]); return i,np.polyval(c,xv)
Y={}
for tag,re in [('550',549),('1K',998),('2K',2001),('5K',5197)]:
    fn=os.path.join(EX,f'PIPE_Re{tag}_RMS.dat')
    if not os.path.exists(fn): continue
    a=np.loadtxt(fn,comments='#'); sd=np.loadtxt(os.path.join(EX,f'PIPE_Re{tag}_RMS_stdev.dat'),comments='#')
    y=a[:,2]; v=a[:,5]; i,p=rpeak(y,v); Y['Y%d'%re]=(re,p,sd[i,5])
    print('Y%d peak3 %.5f grid %.5f s_file %.5f y+ %.3f'%(re,p,v[i],sd[i,5],y[i]))
def g(R,p,R0=1000.):
    x=R/R0
    return np.log(x) if abs(p)<1e-12 else (1-x**-p)/p
def setup(keys_r,keys_y,S):
    s,e={'S1':(s1,0),'S2':(s2,0),'S2b':(s2,.025),'S3':(s2,.077)}[S]
    R=[];y=[];sg=[];ser=[]
    for k in keys_r: R.append(Re[k]);y.append(P[k]);sg.append(np.sqrt(s**2/T[k]+.004**2+e**2));ser.append(0)
    for k in keys_y:
        re,p,sf=Y[k]; R.append(re);y.append(p);sg.append(np.sqrt(sf**2+.004**2+e**2));ser.append(1)
    return np.array(R),np.array(y),np.array(sg),np.array(ser)
def chi2(p,R,y,sg,ser):
    cols=[(ser==0).astype(float)]
    if ser.max()==1: cols.append((ser==1).astype(float))
    X=np.c_[tuple(cols)+(g(R,p),)]
    w=1/sg; b,*_=np.linalg.lstsq(X*w[:,None],y*w,rcond=None); r=(y-X@b)*w
    return r@r,b
ps=np.round(np.arange(-1,2.0005,0.001),3)
def prof(keys_r,keys_y,S,label):
    R,y,sg,ser=setup(keys_r,keys_y,S)
    c=np.array([chi2(p,R,y,sg,ser)[0] for p in ps]); i=np.argmin(c); cm=c[i]
    dof=len(y)-(3+ser.max())
    ok=ps[c-cm<=3.841]
    c0=c[ps==0][0]; c4=c[ps==0.25][0]
    print(f'{label:18s} {S:4s} pbest {ps[i]:+.3f} chi2min {cm:6.2f}/{dof} chi2(0) {c0:6.2f} chi2(1/4) {c4:6.2f} CI [{ok.min():+.3f},{ok.max():+.3f}] dchi0 {c0-cm:.2f} dchi4 {c4-cm:.2f}')
for S in ['S1','S2','S2b','S3']:
    prof(list('BCDEFG'),[], S,'B-G')
    prof(list('CDEFG'),[], S,'C-G')
    prof(list('DEFG'),[], S,'D-G')
    if len(Y)==4:
        prof(list('CDEFG'),['Y998','Y2001','Y5197'],S,'C-G+Y998..')
        prof(list('BCDEFG'),list(Y),S,'B-G+Yall')
if len(Y)==4:
    R=np.array([Y[k][0] for k in Y]); y=np.array([Y[k][1] for k in Y]); sg=np.sqrt(np.array([Y[k][2] for k in Y])**2+.004**2)
    ser=np.zeros(4,int); c=np.array([chi2(p,R,y,sg,ser)[0] for p in ps]); i=np.argmin(c); ok=ps[c-c[i]<=3.841]
    print('Y only pbest',ps[i],'chi2min',c[i],'chi0',c[ps==0][0],'chi4',c[ps==.25][0],'CI',ok.min(),ok.max())
# local exponents
from scipy.optimize import brentq
def locp(R3,P3):
    f=lambda p:(g(R3[2],p)-g(R3[1],p))/(g(R3[1],p)-g(R3[0],p))-(P3[2]-P3[1])/(P3[1]-P3[0])
    try: return brentq(f,-3,5)
    except: return np.nan
ks=list('BCDEFG')
for j in range(4):
    t=ks[j:j+3]; print('local',t,round(locp([Re[k] for k in t],[P[k] for k in t]),3))
if len(Y)==4:
    yk=list(Y)
    for j in range(2):
        t=yk[j:j+3]; print('local',t,round(locp([Y[k][0] for k in t],[Y[k][1] for k in t]),3))
# B-E removed checks: S2 drop G
for S in ['S1','S2']:
    prof(list('CDEF'),[],S,'C-F'); prof(list('BCDE'),[],S,'B-E')
