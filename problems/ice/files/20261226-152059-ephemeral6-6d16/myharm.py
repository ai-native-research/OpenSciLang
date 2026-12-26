"""Independent rigid-water harmonic free energy (written for verification; does not use harmonic.py).
usage: python myharm.py model file.xyz [...]"""
import sys, numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh, expm

OH, ANG, KC = 0.9572, np.radians(104.52), 1389.3526
RGAS = 0.00831446262
def fs(q,d,K,s):
    e=4*K*RGAS; return q,d,e*s**12,e*s**6
MODELS={"tip4p":(0.52,0.15,2510400.0,2552.24),"tip4p-2005":fs(0.5564,0.1546,93.2,3.1589),"tip4p-ice":fs(0.5897,0.1577,106.1,3.1668)}
MO, MH, MD = 15.9994, 1.00794, 2.01410

def readxyz(p):
    L=open(p,encoding='utf-8').read().split('\n'); n=int(L[0]); X=np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2+n]])
    return X.reshape(-1,3,3)

def body(model, mh):
    q,d,_,_=MODELS[model]
    c,s=OH*np.cos(ANG/2),OH*np.sin(ANG/2)
    pts=np.array([[0,0,0],[s,0,c],[-s,0,c],[0,0,d]],float)  # O,H1,H2,M ; z = bisector
    m=np.array([MO,mh,mh])
    com=(m[:,None]*pts[:3]).sum(0)/m.sum()
    return pts-com, m

def init(X, model, mh):
    B,m=body(model,mh)
    Rs=[];cs=[]
    for mol in X:
        o=mol[0]; u=(mol[1]-o)/np.linalg.norm(mol[1]-o); v=(mol[2]-o)/np.linalg.norm(mol[2]-o)
        z=(u+v)/np.linalg.norm(u+v); x=(u-v)/np.linalg.norm(u-v); y=np.cross(z,x)
        R=np.stack([x,y,z],1)  # body->space
        Rs.append(R); cs.append(o - R@B[0])
    return np.array(cs),np.array(Rs),B,m

def sites(c,R,B): return c[:,None,:]+np.einsum('nij,aj->nai',R,B)

def ef(S, model):
    q,d,A,C=MODELS[model]; N=len(S)
    ch=np.array([0,q,q,-2*q])
    F=np.zeros_like(S); iu=np.triu_indices(N,1)
    O=S[:,0]; dO=O[:,None]-O[None]; r2=(dO**2).sum(-1); np.fill_diagonal(r2,1.0)
    r6=1/r2**3; e=(A*r6*r6-C*r6); E=e[iu].sum()
    g=(12*A*r6*r6-6*C*r6)/r2; np.fill_diagonal(g,0); F[:,0]+= (g[:,:,None]*dO).sum(1)
    for a in range(1,4):
        for b in range(1,4):
            dd=S[:,a][:,None]-S[:,b][None]; rr=(dd**2).sum(-1); np.fill_diagonal(rr,1.0); r=np.sqrt(rr)
            ee=KC*ch[a]*ch[b]/r; np.fill_diagonal(ee,0)
            E+=0.5*ee.sum()
            F[:,a]+=((ee/rr)[:,:,None]*dd).sum(1)
    return E,F

def gen(c,R,B,model):
    S=sites(c,R,B); E,F=ef(S,model)
    gt=-F.sum(1); arm=S-c[:,None]; gr=-np.cross(arm,F).sum(1)
    return E,np.hstack([gt,gr]).ravel()

def rot(w):
    th=np.linalg.norm(w)
    if th<1e-15: return np.eye(3)
    k=w/th; K=np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]])
    return np.eye(3)+np.sin(th)*K+(1-np.cos(th))*K@K
def hat(w): return np.array([[0,-w[2],w[1]],[w[2],0,-w[0]],[-w[1],w[0],0]])
def Jl(w):
    th=np.linalg.norm(w); W=hat(w)
    if th<1e-8: return np.eye(3)+0.5*W
    return np.eye(3)+(1-np.cos(th))/th**2*W+(th-np.sin(th))/th**3*W@W

def relax(c,R,B,model,rounds=6):
    N=len(c)
    for _ in range(rounds):
        c0,R0=c.copy(),R.copy()
        def f(x):
            x=x.reshape(N,6); cc=c0+x[:,:3]; RR=np.array([rot(w)@r for w,r in zip(x[:,3:],R0)])
            E,g=gen(cc,RR,B,model); g=g.reshape(N,6)
            gr=np.array([Jl(w).T@gg for w,gg in zip(x[:,3:],g[:,3:])])
            return E,np.hstack([g[:,:3],gr]).ravel()
        res=minimize(f,np.zeros(6*N),jac=True,method='L-BFGS-B',options=dict(maxiter=20000,gtol=1e-9,ftol=1e-16,maxcor=30))
        x=res.x.reshape(N,6); c=c0+x[:,:3]; R=np.array([rot(w)@r for w,r in zip(x[:,3:],R0)])
    E,g=gen(c,R,B,model)
    return c,R,E,np.abs(g).max()

def hessian(c,R,B,model,h=1e-4):
    N=len(c); H=np.zeros((6*N,6*N))
    for i in range(N):
        for k in range(6):
            gs=[]
            for s in (1,-1):
                cc=c.copy(); RR=R.copy()
                if k<3: cc[i,k]+=s*h
                else:
                    w=np.zeros(3); w[k-3]=s*h; RR[i]=rot(w)@R[i]
                gs.append(gen(cc,RR,B,model)[1])
            H[:,6*i+k]=(gs[0]-gs[1])/(2*h)
    return 0.5*(H+H.T)

def massmat(R,B,m):
    N=len(R); M=np.zeros((6*N,6*N)); arms=[]
    for i in range(N):
        M[6*i:6*i+3,6*i:6*i+3]=np.eye(3)*m.sum()
        r=(R[i]@B[:3].T).T
        I=sum(mm*(np.dot(v,v)*np.eye(3)-np.outer(v,v)) for mm,v in zip(m,r))
        M[6*i+3:6*i+6,6*i+3:6*i+6]=I
    return M

CM=0.0119626566  # kJ/mol per cm^-1
def freqs(H,M):
    lam=eigh(H,M,eigvals_only=True)
    nu=np.sign(lam)*np.sqrt(np.abs(lam)*1e26)/(2*np.pi*2.99792458e10)
    return nu

def Fvib(nu,T):
    e=nu*CM
    if T==0: return 0.5*e.sum()
    RT=RGAS*T
    return (0.5*e+RT*np.log(1-np.exp(-e/RT))).sum()

def Frot(c,R,B,m,T):
    # classical rigid rotor, sigma=1
    P=np.concatenate([(R[i]@B[:3].T).T+c[i] for i in range(len(c))]); mm=np.tile(m,len(c))
    P=P-(mm[:,None]*P).sum(0)/mm.sum()
    I=sum(w*(np.dot(v,v)*np.eye(3)-np.outer(v,v)) for w,v in zip(mm,P))
    Iev=np.linalg.eigvalsh(I)*1.66053907e-27*1e-20  # kg m^2
    kB,hP=1.380649e-23,6.62607015e-34
    q=np.sqrt(np.pi)*np.prod(np.sqrt(8*np.pi**2*Iev*kB*T/hP**2))
    return -RGAS*T*np.log(q)

if __name__=="__main__":
    import time
    model=sys.argv[1]; mhs=[("H",MH),("D",MD)]
    print("file model n E_in E_relax maxg nimag nu_removed_max nu_min nu_max ZPE F50 F100 F150 ZPE_D F150_D  (F = Fvib+Frot, kJ/mol)")
    for p in sys.argv[2:]:
        t=time.time(); X=readxyz(p)
        c,R,B,m=init(X,model,MH)
        E0=gen(c,R,B,model)[0]
        c,R,E,gm=relax(c,R,B,model)
        H=hessian(c,R,B,model)
        out=[]
        for lab,mh in mhs:
            B2,m2=body(model,mh)
            # same O,H positions; recompute COM frame for D: shift c so atoms are unchanged
            S=sites(c,R,B); c2=np.array([ (m2[:,None]*S[i,:3]).sum(0)/m2.sum() for i in range(len(c))])
            # Hessian wrt COM coords differs for D; recompute
            H2=H if mh==MH else hessian(c2,R,B2,model)
            nu=freqs(H2,massmat(R,B2,m2)); idx=np.argsort(np.abs(nu)); rem=nu[idx[:6]]; keep=np.sort(nu[idx[6:]])
            out.append((nu,rem,keep,c2,B2,m2))
        nu,rem,keep,c2,B2,m2=out[0]
        Fs=[Fvib(keep,T)+Frot(c,R,B,m,T) for T in (50,100,150)]
        _,_,keepD,cD,BD,mD=out[1]
        print(f"{p.split('/')[-1]} {model} {len(c)} {E0:.4f} {E:.4f} {gm:.1e} {(keep<0).sum()} {np.abs(rem).max():.3f} {keep.min():.2f} {keep.max():.1f} {Fvib(keep,0):.3f} {Fs[0]:.3f} {Fs[1]:.3f} {Fs[2]:.3f} {Fvib(keepD,0):.3f} {Fvib(keepD,150)+Frot(cD,R,BD,mD,150):.3f}  [{time.time()-t:.0f}s]",flush=True)
