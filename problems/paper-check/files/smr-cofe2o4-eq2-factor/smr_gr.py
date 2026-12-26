"""Independent re-derivation of G_r in Tainosho et al., AIP Adv. 7, 055936 (2017), Eq. (2).
Model: r = rho1/rho0 = A*G/(1+k*B*G), A = th^2 * 2 lam^2/(sig t) * tanh^2(t/2lam), B = (lam/sig) coth(t/lam).
k = 2 : Chen et al. PRB 87,144411 (2013) Eq. (Drho_1), arXiv:1302.1352v1.
k = 1 : Eq. (2) as printed in the AIP Advances paper.
Inversion: G = r/(A - k*B*r); no positive solution when r >= A/(k*B) (ceiling).
Pure Python 3, no dependencies.
"""
import math

def coef(th, lam, t, sig):
    A = th**2 * 2*lam**2/(sig*t) * math.tanh(t/(2*lam))**2
    B = lam/sig/math.tanh(t/lam)
    return A, B

def forward(G, th, lam, t, sig, k=2):
    A, B = coef(th, lam, t, sig)
    return A*G/(1+k*B*G)

def invert(r, th, lam, t, sig, k=2):
    A, B = coef(th, lam, t, sig)
    d = A - k*B*r
    return r/d if d > 0 else float('nan')

def ceiling(th, lam, t, sig, k=2):
    A, B = coef(th, lam, t, sig)
    return A/(k*B)

def sig_for(G, r, th, lam, t, k=2, lo=1e5, hi=1e8):
    f = lambda s: forward(G, th, lam, t, s, k) - r   # r decreases with sigma
    for _ in range(200):
        m = math.sqrt(lo*hi)
        if f(m) > 0: lo = m
        else: hi = m
    return m

th, lam, t = 0.056, 3.4e-9, 7e-9          # p.055936-3 and Hall bar p.055936-2
samples = {"MgO": (0.074e-2, 20.8e14), "MAO": (0.073e-2, 21.1e14)}
U = 1e14

print("== 1. Invert reported SMR ratios, sigma = 2.8e6 and 3.2e6 S/m (units 1e14 S/m^2)")
for name, (r, Grep) in samples.items():
    for sig in (2.8e6, 3.0e6, 3.2e6):
        print(f"{name} sig={sig:.1e}  Chen(k=2) G={invert(r,th,lam,t,sig,2)/U:7.2f}   printed(k=1) G={invert(r,th,lam,t,sig,1)/U:7.2f}   reported {Grep/U}")

print("== 2. sigma needed to reproduce reported G (k=2 vs k=1)")
for name, (r, Grep) in samples.items():
    print(f"{name}: k=2 sigma={sig_for(Grep,r,th,lam,t,2):.4e}   k=1 sigma={sig_for(Grep,r,th,lam,t,1):.4e}")

print("== 3. sigma from the paper's own resistance: MAO R_L0 = 145.068 ohm (Fig.3 caption), l=1000um w=300um t=7nm")
sig_mao = 1e-3/(145.068*7e-9*300e-6)
print(f"sigma_MAO = {sig_mao:.4e} S/m ; G(k=2) = {invert(0.073e-2,th,lam,t,sig_mao,2)/U:.2f}")

print("== 4. Positive control: forward model with reported G and back-solved sigma returns the ratio")
for name, (r, Grep) in samples.items():
    s = sig_for(Grep, r, th, lam, t, 2)
    print(f"{name}: forward r = {forward(Grep,th,lam,t,s,2)*100:.5f} %  (target {r*100:.3f} %)")
print("   Synthetic round trip: G=5e14, sig=3e6 -> r -> G' :",
      invert(forward(5e14,th,lam,t,3e6,2),th,lam,t,3e6,2)/U)

print("== 5. Error injection (negative controls): each should break agreement with 20.8")
r, sig = 0.074e-2, 2.814e6
cases = {"baseline k=2": dict(), "drop factor 2 (printed Eq.2)": dict(k=1),
         "t=7nm -> 10nm": dict(t=10e-9), "lam 3.4 -> 1.4 nm": dict(lam=1.4e-9),
         "theta 0.056 -> 0.08": dict(th=0.08), "ratio entered as 0.074 (not %)": dict(r=0.074),
         "sigma 5.7e6 (Rojas-Sanchez Pt)": dict(sig=5.7e6)}
for lab, kw in cases.items():
    p = dict(r=r, th=th, lam=lam, t=t, sig=sig, k=2); p.update(kw)
    print(f"{lab:34s} G = {invert(p['r'],p['th'],p['lam'],p['t'],p['sig'],p['k'])/U:8.2f}")

print("== 6. Conditioning (MgO, sigma=2.814e6)")
c = ceiling(th, lam, t, sig, 2)
print(f"ceiling r(G->inf) = {c*100:.4f} %, measured/ceiling = {r/c:.3f}")
for rr in (0.0735e-2, 0.0745e-2):
    print(f"  r={rr*100:.4f}%  G={invert(rr,th,lam,t,sig,2)/U:.2f}")
for tt in (0.046, 0.066):
    print(f"  theta={tt}  ceiling={ceiling(tt,lam,t,sig,2)*100:.4f}%  G={invert(r,tt,lam,t,sig,2)/U:.2f}")
for ll in (3.0e-9, 3.8e-9):
    print(f"  lam={ll*1e9:.1f}nm  G={invert(r,th,ll,t,sig,2)/U:.2f}")
print("== 7. Gi/Gr: 3.9/20.8 =", round(3.9/20.8,4), "; Gr/Gi =", round(20.8/3.9,2))

print("== 8. External positive control: Isasa et al. arXiv:1307.1267v3 Table I (same theta, lam; Eq.3 has the factor 2)")
isasa = [("(001)EX-1(7)",7,29.6,2.7e-4,2.4e14),("(111)EX-1(7)",7,19.5,0.2e-4,1.4e13),("(001)EX-2(7)",7,29.7,1.2e-4,7.4e13),
         ("(111)EX-2(7)",7,66.8,0.9e-4,2.4e13),("(001)IN(7)",6.5,21.4,2.5e-4,2.4e14),("(111)IN(7)",6.5,18.2,1.8e-4,1.9e14),
         ("(001)IN(4)",4,20.2,3.4e-4,2.6e14),("(111)IN(4)",4,23.3,2.5e-4,1.4e14),("(001)IN(2)",2,36.0,6.0e-4,2.4e14),("(111)IN(2)",2,34.5,4.3e-4,1.1e14)]
for lab,tt,rho_uOcm,r,Grep in isasa:
    s = 1/(rho_uOcm*1e-8)
    print(f"{lab:13s} k=2 G={invert(r,th,lam,tt*1e-9,s,2):.2e}  k=1 G={invert(r,th,lam,tt*1e-9,s,1):.2e}  table {Grep:.1e}")
print("Ratio of this paper's G_r to Isasa (001) 7-nm values 2.4e14 / 7.4e13:", round(20.8/2.4,2), round(20.8/0.74,1))
