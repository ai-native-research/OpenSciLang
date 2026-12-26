import numpy as np
from scipy import stats
P=np.load('P.npy',allow_pickle=True).item()
Re=dict(B=495.6,C=1132.2,D=1972.0,E=3026.8,F=6006.4,G=12054.5)
T=dict(B=192.9,C=50.4,D=45.1,E=26.9,F=18.2,G=6.99)
# time-averaging s estimates
TKE=dict(D=10.60784,E=11.06388,F=11.59199)  # from peaks.py
PROF2K=dict(D=10.59580,E=11.03557,F=11.61041)
sub=dict(D=10.6,E=10.7,F=3.7)
ss=[]
for k in 'DEF':
    f=sub[k]/T[k]; d=TKE[k]-PROF2K[k]; s=abs(d)*np.sqrt(f/(1-f))*np.sqrt(T[k]); ss.append(s); print(k,'f=%.3f d=%+.4f s=%.4f'%(f,d,s))
TL=52.8*2; TLL=45.3*3
for k,TT in [('C-L',TL),('C-LL',TLL)]:
    s=abs(P[k]-P['C'])/np.sqrt(1/T['C']+1/TT); ss.append(s); print(k,'s=%.4f'%s)
sG=0.034  # from 793e (spectra, not recomputed here)
ss.append(sG)
ss=np.array(ss); S=np.sum(ss**2)
rho=1/np.sqrt((1+T['C']/TL)*(1+T['C']/TLL)); print('rho',rho)
rng=np.random.default_rng(1); n=2_000_000
q=rng.chisquare(4,n)+(1+rho)*rng.chisquare(1,n)+(1-rho)*rng.chisquare(1,n)
q05=np.quantile(q,0.05); print('q05',q05,'chi2_6 q05',stats.chi2.ppf(.05,6))
s1=np.sqrt(S/6); s2=np.sqrt(S/q05); print('s pooled %.4f  95%% up %.4f'%(s1,s2))
# also without G-spectral estimate
S5=np.sum(ss[:5]**2)
ks=list('BCDEFG')
def sig(s,e):
    return np.array([np.sqrt(s**2/T[k]+0.004**2+e**2) for k in ks])
h={'log':lambda r:np.log(r),'inv4':lambda r:-r**-0.25}
y=np.array([P[k] for k in ks]); R=np.array([Re[k] for k in ks])
def wls(X,y,w):
    W=np.diag(w); A=X.T@W@X; cov=np.linalg.inv(A); b=cov@X.T@W@y; return b,cov
for name,(s,e) in dict(S1=(s1,0),S2=(s2,0),S2b=(s2,.025),S3=(s2,.077)).items():
    sg=sig(s,e); print('==',name,'sigma',np.round(sg,3))
    for law,f in h.items():
        X=np.c_[np.ones(6),f(R)]
        # B-E fit, predict F,G
        b,cov=wls(X[:4],y[:4],1/sg[:4]**2)
        zs=[]
        for j in (4,5):
            pr=X[j]@b; vp=X[j]@cov@X[j]; zs.append((y[j]-pr)/np.sqrt(sg[j]**2+vp))
        bA,covA=wls(X,y,1/sg**2); chi=np.sum(((y-X@bA)/sg)**2)
        # increment G-F
        dx=X[5]-X[4]; obs=y[5]-y[4]
        out=[]
        for tag,(bb,cc,inc) in dict(BE=(b,cov,False),BG=(bA,covA,True)).items():
            pred=dx@bb
            # var of obs-pred: obs = y5-y4; pred = dx@ (cov X^T W y)
            if inc:
                L=cc@X.T@np.diag(1/sg**2)  # b = L y
                c=np.zeros(6); c[5]+=1; c[4]-=1; c=c-dx@L
                v=np.sum(c**2*sg**2)
            else:
                v=sg[5]**2+sg[4]**2+dx@cc@dx
            out.append('%s pred %.3f z %+.2f'%(tag,pred,(obs-pred)/np.sqrt(v)))
        print(f'{law:5s} zF {zs[0]:+.2f} zG {zs[1]:+.2f} chi2(B-G) {chi:.2f} | incr obs {obs:.3f}+-{np.sqrt(sg[4]**2+sg[5]**2):.3f} |',' ; '.join(out))
