import csv, math, numpy as np
from scipy import special, integrate
import eps_exact as X
rows={(r['model'],float(r['gamma']),float(r['x'])):r for r in csv.DictReader(open('eps_exact.csv'))}
print("Route B (Gauss-Legendre in mean anomaly, step function in g) vs route A:")
for m,g,x in [('thermal',-1.0,0.1),('thermal',-1.0,0.3),('uniform',-1.0,0.5),('a1.32',-1.5,0.3),('thermal',-2.0,0.5),('circ',-1.0,0.3)]:
    b=X.eps_B(m,g,x); a=float(rows[(m,g,x)]['eps']); print(" %s g=%g x=%g A=%.6e B=%.6e rel=%.2e"%(m,g,x,a,b,b/a-1))
print("Negative control 1: circular orbit, t wrongly uniform on [0,1], gamma=-1, x=0.3:")
print("  wrong eps = x = 0.3 vs correct 1-sqrt(1-x^2) = %.6f"%(1-math.sqrt(0.91)))
print("Negative control 2: circular upper constant (=1) applied to eccentric models:")
n=0;tot=0
for k,r in rows.items():
    if k[0]!='circ':
        tot+=1
        if float(r['eps'])>k[2]**(1-k[1])*1.0: n+=1
print("  eps > x^k * 1 in %d of %d eccentric cases (bound fails without the (1-e^2)^-1/2 factor)"%(n,tot))
print("E_pinf[1/g] closed form (prop 3) vs direct quadrature:")
for m,g in [('thermal',-1.0),('thermal',-1.5),('uniform',-2.0),('a1.32',-0.5)]:
    beta=-(1+g); k=beta+2; al=X.MODELS[m]
    def tav(p,e):  # time average of rho^p
        return integrate.quad(lambda E:(1-e*math.cos(E))**(p+1),0,math.pi,epsrel=1e-12)[0]/math.pi
    Eb=integrate.quad(lambda e:X.fe(e,al)*tav(beta,e),0,X.EMAX,epsrel=1e-11)[0]
    Eb1=integrate.quad(lambda e:X.fe(e,al)*tav(beta-1,e),0,X.EMAX,epsrel=1e-11)[0]
    closed=special.beta((k-1)/2,.5)*Eb1/(special.beta(k/2,.5)*Eb)
    # direct: E[w/g]/E[w] with t integrals done numerically
    It=lambda m_: integrate.quad(lambda t:t**m_*t/math.sqrt(1-t*t),0,1,limit=200)[0]
    direct=It(beta-1)*Eb1/(It(beta)*Eb)
    print("  %s g=%g closed=%.10f direct=%.10f"%(m,g,closed,direct))
