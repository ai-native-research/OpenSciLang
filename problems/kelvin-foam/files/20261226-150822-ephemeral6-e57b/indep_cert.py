# Independent re-check of kelvin-n-cap Theorem B/C envelope inequalities.
# Method: monotone endpoint bounds on each box [a,b] (a,b exact rationals), only
# s0, pi and the 3/2 power are enclosed with mpmath interval arithmetic.
#   g(S) <= min(b^2/3, (2/3) b^2 - (pi/18) c a^2 / (u_c(b) - 1)),   u_c increasing in S
#   q(S - z) >= q(a - z)
# c is picked from a fixed rational grid by float search (choice does not affect validity).
import sys, math
from fractions import Fraction as F
import mpmath as mp
from mpmath import iv
iv.dps = 50
S0 = (36*iv.pi)**(iv.mpf(1)/3)
PI = iv.pi
S0F = (36*math.pi)**(1/3)
CGRID = [F(k,2000) for k in range(1,4001)]  # c in (0,2]
def best_c(S):
    best=None
    for c in CGRID[::20]:
        cf=float(c); u=(S*(1+cf*cf/6)/S0F)**1.5
        v=2/3*S*S-math.pi/18*cf*S*S/(u-1)
        if best is None or v<best[0]: best=(v,c)
    # refine
    k=CGRID.index(best[1])
    for c in CGRID[max(0,k-20):k+21]:
        cf=float(c); u=(S*(1+cf*cf/6)/S0F)**1.5
        v=2/3*S*S-math.pi/18*cf*S*S/(u-1)
        if v<best[0]: best=(v,c)
    return best[1]
def ivq(x): return iv.mpf(x.numerator)/x.denominator
def g_upper(a,b):
    """rigorous upper bound (an iv upper endpoint) of g on [a,b]."""
    A,B=ivq(a),ivq(b)
    h1=(B*B/3).b
    c=best_c(float((a+b)/2)); C=ivq(c)
    ub=((B*(1+C*C/6)/S0)**(iv.mpf(3)/2)).b   # upper bound of u(b)
    den=iv.mpf(ub)-1
    if den.a<=0: return h1
    h2=(2*B*B/3 - PI/18*C*A*A/den).b
    return min(h1,h2)
def cover(lo,hi,pred,n0=1000,maxd=50):
    stack=[(lo+(hi-lo)*i/n0, lo+(hi-lo)*(i+1)/n0,0) for i in range(n0)]
    assert stack[0][0]==lo and stack[-1][1]==hi
    nb=0
    while stack:
        a,b,d=stack.pop()
        if pred(a,b): nb+=1; continue
        if d>maxd: raise RuntimeError("fail near %.10f"%float(a))
        m=(a+b)/2; stack+= [(a,m,d+1),(m,b,d+1)]
    return nb
# rational lower bound for s0 (s0 > 4.8359758)
s0lo=F(48359758,10**7); assert ivq(s0lo).b < S0.a
def row(z,q,T):
    z,q,T=F(z),F(q),F(T)
    nb=cover(s0lo,T,lambda a,b: g_upper(a,b) < (ivq(q)*(ivq(a)-ivq(z))).a)
    s0hi=F(48359760,10**7); assert ivq(s0hi).a > S0.b
    N=math.floor((T-s0hi)/(z-s0lo))  # conservative N
    # check N*(z - s0) + s0 <= T with s0 interval
    assert (N*(ivq(z)-S0)+S0).b <= ivq(T).a
    print("row z=%s q=%s T=%s certified, %d boxes, N=%d"%(z,q,T,nb,N),flush=True)
if __name__=="__main__":
    if sys.argv[1:]==["neg"]:
        for r in [("5.0393","47.6","139"),("5.0393","50","137.5"),("5.0396","47.6","137.5"),("5.0393","47.6","137.7")]:
            try: row(*r); print("UNEXPECTED pass",r)
            except RuntimeError as e: print("expected fail",r,e)
        sys.exit()
    for r in [("5.0393","47.6","137.5"),("5.03","66.7","194.5"),("5.0","115.7","341.5"),("4.95","264.7","788.5"),("4.9","784","2346.5")]:
        row(*r)
    nb=cover(s0lo,F(1,10)+F(48359760,10**7),lambda a,b: g_upper(a,b) < -7.4)
    print("g < -7.4 on [s0, s0+0.1] certified, %d boxes"%nb)
