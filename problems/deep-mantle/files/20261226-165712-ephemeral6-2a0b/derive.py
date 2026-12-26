# Derive static spheroidal equations for u = U(r) P(th) rhat + V(r) dP/dth thhat
import sympy as sp
r,th=sp.symbols('r theta',positive=True)
L=sp.Symbol('L')
U,V,lam,mu,rho,g,P=[sp.Function(n)(r) for n in ['U','V','lam','mu','rho','g','P']]
Pl=sp.Function('Pl')(th)
# Legendre: Pl'' = -cot Pl' - L Pl
def red(e):
    e=e.subs(sp.Derivative(Pl,(th,3)), sp.diff(-sp.cot(th)*sp.diff(Pl,th)-L*Pl,th))
    e=e.subs(sp.Derivative(Pl,(th,2)), -sp.cot(th)*sp.diff(Pl,th)-L*Pl)
    e=e.subs(sp.Derivative(Pl,(th,2)), -sp.cot(th)*sp.diff(Pl,th)-L*Pl)
    return sp.simplify(sp.expand(e))
ur=U*Pl; ut=V*sp.diff(Pl,th)
err=sp.diff(ur,r); ett=(ur+sp.diff(ut,th))/r; epp=(ur+ut*sp.cot(th))/r
ert=(sp.diff(ut,r)-ut/r+sp.diff(ur,th)/r)/2
D=err+ett+epp
srr=lam*D+2*mu*err; stt=lam*D+2*mu*ett; spp=lam*D+2*mu*epp; srt=2*mu*ert
fr=sp.diff(srr,r)+sp.diff(srt,th)/r+(2*srr-stt-spp+srt*sp.cot(th))/r
ft=sp.diff(srt,r)+sp.diff(stt,th)/r+((stt-spp)*sp.cot(th)+3*srt)/r
# gravity terms
divrhou=sp.diff(r**2*rho*ur,r)/r**2+sp.diff(sp.sin(th)*rho*ut,th)/(r*sp.sin(th))
fr+= -sp.diff(rho*g*ur,r)+g*divrhou+rho*sp.diff(P*Pl,r)
ft+= -sp.diff(rho*g*ur,th)/r+rho*sp.diff(P*Pl,th)/r
fr=red(fr); ft=red(ft)
Fr=sp.simplify(fr/Pl); Ft=sp.simplify(ft/sp.diff(Pl,th))
print('Fr depends on th?',sp.simplify(sp.diff(Fr,th))==0, ' Ft?', sp.simplify(sp.diff(Ft,th))==0)
# express with R,S
Rs,Ss=sp.symbols('R S')
Dr=sp.diff(U,r)+2*U/r-L*V/r
Rexpr=lam*Dr+2*mu*sp.diff(U,r); Sexpr=mu*(sp.diff(V,r)-V/r+U/r)
# Solve Fr=0 for dR/dr: Fr = dR/dr + rest
dRdr=sp.diff(Rexpr,r)
rest_r=sp.simplify(sp.expand(Fr-dRdr))
dSdr=sp.diff(Sexpr,r)
rest_t=sp.simplify(sp.expand(Ft-dSdr))
Up,Vp=sp.symbols('Up Vp')
sub={sp.Derivative(U,r):Up,sp.Derivative(V,r):Vp}
rest_r=sp.expand(rest_r.subs(sub)); rest_t=sp.expand(rest_t.subs(sub))
# eliminate Up, Vp in terms of R,S
sol=sp.solve([sp.Eq(Rs,Rexpr.subs(sub)),sp.Eq(Ss,Sexpr.subs(sub))],[Up,Vp])
gp=sp.Symbol('gp'); G=sp.Symbol('G')
print('dR/dr = ', sp.collect(sp.simplify(-rest_r.subs(sol)).expand(),[U,V,Rs,Ss,P]))
print('dS/dr = ', sp.collect(sp.simplify(-rest_t.subs(sol)).expand(),[U,V,Rs,Ss,P]))
print('Up=',sp.simplify(sol[Up]),' Vp=',sp.simplify(sol[Vp]))
