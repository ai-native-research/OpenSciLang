# Verifier's own radial FE spheroidal-mode solver: isotropic PREM (no ocean), no-gravity or Cowling.
import sys, numpy as np, scipy.linalg as sl
from numpy.polynomial.legendre import leggauss
G=6.6723e-11; RE=6371e3
# PREM isotropic: (rtop_km, rho, vp, vs, Qmu) polys in x=r/RE
REG=[(1221.5,[13.0885,0,-8.8381],[11.2622,0,-6.3640],[3.6678,0,-4.4475],84.6),
 (3480.0,[12.5815,-1.2638,-3.6426,-5.5281],[11.0487,-4.0362,4.8023,-13.5732],[0],1e12),
 (3630.0,[7.9565,-6.4761,5.5283,-3.0807],[15.3891,-5.3181,5.5242,-2.5514],[6.9254,1.4672,-2.0834,0.9783],312),
 (5600.0,[7.9565,-6.4761,5.5283,-3.0807],[24.9520,-40.4673,51.4832,-26.6419],[11.1671,-13.7818,17.4575,-9.2777],312),
 (5701.0,[7.9565,-6.4761,5.5283,-3.0807],[29.2766,-23.6027,5.5242,-2.5514],[22.3459,-17.2473,-2.0834,0.9783],312),
 (5771.0,[5.3197,-1.4836],[19.0957,-9.8672],[9.9839,-4.9324],143),
 (5971.0,[11.2494,-8.0298],[39.7027,-32.6166],[22.3512,-18.5856],143),
 (6151.0,[7.1089,-3.8045],[20.3926,-12.2569],[8.9496,-4.4597],143),
 (6291.0,[2.6910,0.6924],[4.1875,3.9382],[2.1519,2.3481],80),
 (6346.6,[2.6910,0.6924],[4.1875,3.9382],[2.1519,2.3481],600),
 (6356.0,[2.900],[6.800],[3.900],600),
 (6371.0,[2.600],[5.800],[3.200],600)]  # ocean replaced by upper crust
def pv(c,x): return sum(ci*x**i for i,ci in enumerate(c))
def make_mesh(fine=10.0, coarse=40.0, extra=(3380.,3530.,3580.,3680.,3871.)):
    br=[0.0]+[r[0] for r in REG]
    pts=sorted(set(br)|set(extra))
    elems=[]
    for a,b in zip(pts[:-1],pts[1:]):
        mid=(a+b)/2; h=fine if 3380<=mid<=3871 else coarse
        n=max(1,int(np.ceil((b-a)/h)))
        e=np.linspace(a,b,n+1)
        for i in range(n): elems.append((e[i],e[i+1]))
    return elems
def region(rmid_km):
    for k,R in enumerate(REG):
        if rmid_km<R[0]: return k
    return len(REG)-1
P=5; NQ=P+3
gl=np.polynomial.legendre.Legendre.basis(P).deriv().roots(); nodes=np.concatenate([[-1],np.sort(np.real(gl)),[1]])
qx,qw=leggauss(NQ)
def lag(xq):
    n=len(nodes); L=np.ones((len(xq),n)); D=np.zeros((len(xq),n))
    for j in range(n):
        for m in range(n):
            if m==j: continue
            L[:,j]*= (xq-nodes[m])/(nodes[j]-nodes[m])
        # derivative
        s=np.zeros(len(xq))
        for m in range(n):
            if m==j: continue
            t=np.ones(len(xq))/(nodes[j]-nodes[m])
            for q in range(n):
                if q in (j,m): continue
                t*= (xq-nodes[q])/(nodes[j]-nodes[q])
            s+=t
        D[:,j]=s
    return L,D
LQ,DQ=lag(qx)
class Model:
    def __init__(s, elems, pert=None):
        # pert: (r1_km,r2_km,eps) scale rho,kappa,mu by (1+eps)
        s.elems=elems; R=[];W=[];RHO=[];K=[];MU=[];Q=[];REGI=[]
        for (a,b) in elems:
            k=region((a+b)/2); reg=REG[k]
            r=(a+b)/2+(b-a)/2*qx; w=(b-a)/2*qw
            x=r/6371.0
            rho=pv(reg[1],x)*1e3; vp=pv(reg[2],x)*1e3; vs=pv(reg[3],x)*1e3
            mu=rho*vs**2; kap=rho*vp**2-4/3*mu
            if pert and pert[0]<= (a+b)/2 <=pert[1]:
                rho=rho*(1+pert[2]); mu=mu*(1+pert[2]); kap=kap*(1+pert[2])
            R.append(r*1e3);W.append(w*1e3);RHO.append(rho);K.append(kap);MU.append(mu);Q.append(np.full(NQ,reg[4]));REGI.append(k)
        s.r=np.array(R);s.w=np.array(W);s.rho=np.array(RHO);s.kap=np.array(K);s.mu0=np.array(MU);s.Q=np.array(Q);s.reg=REGI
        # gravity g(r): integrate mass
        m=np.cumsum((4*np.pi*s.rho*s.r**2*s.w).sum(1))  # mass at element tops
        Mb=np.concatenate([[0],m[:-1]])
        g=np.zeros_like(s.r)
        for e in range(len(elems)):
            # mass within quadrature point radius: Mb + partial integral (approx by quadrature of polynomial via cumulative on fine)
            a,b=elems[e]
            for q in range(NQ):
                rq=s.r[e,q]; rr=a*1e3+(rq-a*1e3)*(qx+1)/2; ww=(rq-a*1e3)/2*qw
                x=rr/RE; reg=REG[s.reg[e]]; rh=pv(reg[1],x)*1e3
                if pert and pert[0]<=(a+b)/2<=pert[1]: rh=rh*(1+pert[2])
                g[e,q]=G*(Mb[e]+np.sum(4*np.pi*rh*rr**2*ww))/rq**2
        s.g=g
def assemble(M, l, omega, grav=True):
    k=np.sqrt(l*(l+1.0)); E=len(M.elems); n=P+1
    fluid=[M.mu0[e].max()==0 for e in range(E)]
    # dof numbering: U continuous; V continuous except at fluid-solid interfaces
    Ui=np.zeros((E,n),int); Vi=np.zeros((E,n),int); c=0
    for e in range(E):
        Ui[e,0]= Ui[e-1,-1] if e>0 else c
        if e==0: c+=1
        for j in range(1,n): Ui[e,j]=c; c+=1
    for e in range(E):
        if e>0 and fluid[e]==fluid[e-1]: Vi[e,0]=Vi[e-1,-1]
        else: Vi[e,0]=c; c+=1
        for j in range(1,n): Vi[e,j]=c; c+=1
    N=c; A=np.zeros((N,N)); B=np.zeros((N,N))
    w0=2*np.pi*1.0
    for e in range(E):
        a,b=M.elems[e]; J=(b-a)*1e3/2
        r=M.r[e]; w=M.w[e]; rho=M.rho[e]; kap=M.kap[e]
        mu=M.mu0[e]*(1+np.log(omega/w0)/(np.pi*M.Q[e]))**2
        g=M.g[e]
        L=LQ; D=DQ/J
        # build operator rows: for each quad point, linear forms in local [U(n),V(n)]
        Z=np.zeros_like(L)
        Uq=np.hstack([L,Z]); Vq=np.hstack([Z,L]); dU=np.hstack([D,Z]); dV=np.hstack([Z,D])
        X=(2*Uq-k*Vq)/r[:,None]
        div=dU+X
        f1=2*dU-X
        f2=dV-Vq/r[:,None]+k*Uq/r[:,None]
        wr=w*r**2
        Ae=(div.T*(wr*kap))@div + (f1.T*(wr*mu/3))@f1 + (f2.T*(wr*mu))@f2 + (Vq.T*(wr*(k*k-2)*mu/r**2))@Vq
        if grav:
            # rho[4 pi G rho U^2 - 2 g U (2U - kV)/r]  (symmetrized)
            Ae+= (Uq.T*(wr*4*np.pi*G*rho**2))@Uq
            Cg=(Uq.T*(wr*rho*g))@X; Ae-= (Cg+Cg.T)
        Be=(Uq.T*(wr*rho))@Uq+(Vq.T*(wr*rho))@Vq
        idx=np.concatenate([Ui[e],Vi[e]])
        A[np.ix_(idx,idx)]+=Ae; B[np.ix_(idx,idx)]+=Be
    return A,B,Ui,Vi
def find_mode(M,l,f_target,grav=True,iters=3):
    om=2*np.pi*f_target*1e-6
    for it in range(iters):
        A,B,Ui,Vi=assemble(M,l,om,grav)
        lo=(2*np.pi*f_target*0.97e-6)**2; hi=(2*np.pi*f_target*1.03e-6)**2
        w,v=sl.eigh(A,B,subset_by_value=(lo,hi))
        best=None
        for j in range(len(w)):
            x=v[:,j]; # kinetic energy within 3080-3880 km
            ke_tot=x@B@x
            # local KE
            ke=0
            for e,(a,b) in enumerate(M.elems):
                if 3080<= (a+b)/2 <=3880:
                    idx=np.concatenate([Ui[e],Vi[e]]); 
                    U=LQ@x[Ui[e]]; V=LQ@x[Vi[e]]
                    ke+=np.sum(M.w[e]*M.r[e]**2*M.rho[e]*(U**2+V**2))
            frac=ke/ke_tot
            if best is None or frac>best[1]: best=(w[j],frac,j)
        om=np.sqrt(best[0])
    return om/(2*np.pi)*1e6, best[1], [np.sqrt(x)/(2*np.pi)*1e6 for x in w]
