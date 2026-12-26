import numpy as np, time
from scipy import integrate, optimize
from lswt import f_ratio, f_omega, avg_duffy, avg_mid

def avg_adapt(fun, g):
    # Method 3: scipy adaptive dblquad on the Duffy-mapped triangle (independent quadrature rule)
    h = lambda v, u: fun(np.pi*u*(1-v), np.pi*u*v, g)*u
    val, err = integrate.dblquad(h, 0, 1, 0, 1, epsabs=1e-12, epsrel=1e-12)
    return 2*val, 2*err

S = 0.5
gs = [0.0,0.05,0.10,0.15,0.20,0.25,0.30,0.35,0.40,0.45,0.48,0.49,0.495,0.499]
print("g | m_duffy(n=40,80,160 graded nsub=6) | m_adapt(err) | m_mid(N=1000,2000,4000) Richardson | E/N")
rows=[]
for g in gs:
    d = [avg_duffy(f_ratio, g, n, nsub=6) for n in (40, 80, 160)]
    ad, ae = avg_adapt(f_ratio, g)
    mids = [avg_mid(f_ratio, g, N) for N in (1000, 2000, 4000)]
    rich = 2*mids[2]-mids[1]
    e = -2*S*S*(1-g) + 2*S*avg_duffy(f_omega, g, 160, nsub=6)
    m = lambda x: S - 0.5*(x-1)
    rows.append((g, m(d[2]), abs(m(d[2])-m(d[1])), m(ad), ae/2, [m(x) for x in mids], m(rich), e))
    print(f"{g:.3f} | {m(d[0]):.10f} {m(d[1]):.10f} {m(d[2]):.10f} | {m(ad):.10f} ({ae/2:.1e}) | "
          + " ".join(f"{m(x):.7f}" for x in mids) + f" R={m(rich):.7f} | E={e:.8f}", flush=True)

def mfun(g, n=160):
    return S - 0.5*(avg_duffy(f_ratio, g, n, nsub=6) - 1)
gc = optimize.brentq(mfun, 0.3, 0.45, xtol=1e-13)
gc80 = optimize.brentq(lambda g: mfun(g, 80), 0.3, 0.45, xtol=1e-13)
gca = optimize.brentq(lambda g: S-0.5*(avg_adapt(f_ratio,g)[0]-1), 0.3, 0.45, xtol=1e-11)
print("gc (duffy160)", repr(gc), "duffy80", repr(gc80), "adaptive", repr(gca))
print("slope dm/dg at gc", (mfun(gc+1e-5)-mfun(gc-1e-5))/2e-5)
# general S: delta(g) = S at zero
for Sx in (1.0, 1.5, 2.0):
    try:
        r = optimize.brentq(lambda g: Sx-0.5*(avg_duffy(f_ratio,g,160,nsub=8)-1), 0.3, 0.4999999, xtol=1e-12)
        print("S=",Sx,"gc=",r)
    except Exception as ex: print("S=",Sx,ex)
# divergence near 1/2
for eps in (1e-2,1e-3,1e-4,1e-5):
    dv = [0.5*(avg_duffy(f_ratio,0.5-eps,n,nsub=12)-1) for n in (80,160)]
    print("eps",eps,"delta",dv, "delta/log(1/eps)^2", dv[1]/np.log(1/eps)**2)
