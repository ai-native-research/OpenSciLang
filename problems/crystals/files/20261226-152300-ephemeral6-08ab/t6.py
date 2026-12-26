import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stack import *
L,U=0.561807,0.561808
F=lambda p,z,a: Fp_float(p,z,a)
G=lambda z,a: 2*F(3,z,a)-F(6,z,a); T=lambda z,a: 2*F(3,z,a)
rows=[]
ag=np.linspace(0.96,0.99,31)
def rng(f): v=[f(a) for a in ag]; return min(v),max(v)
chk=[("G(2l) in (0.00033,0.007)", lambda a: (G(2*L,a),G(2*U,a)), lambda lo,hi: lo>0.00033 and hi<0.007),
 ("G(1.2)>0.008", lambda a:(G(1.2,a),)*2, lambda lo,hi: lo>0.008),
 ("T(1.2)<0.055", lambda a:(T(1.2,a),)*2, lambda lo,hi: hi<0.055),
 ("G(3l)>0.000315", lambda a:(G(3*U,a),G(3*L,a)), lambda lo,hi: lo>0.000315),
 ("G(1.2+L)<0.00026", lambda a:(G(1.2+L,a),)*2, lambda lo,hi: hi<0.00026),
 ("F3(3L)<0.0003", lambda a:(F(3,3*L,a),)*2, lambda lo,hi: hi<0.0003),
 ("F4(3L)<0.00027", lambda a:(F(4,3*L,a),)*2, lambda lo,hi: hi<0.00027),
 ("F7/F4(3L)<0.35", lambda a:(F(7,3*L,a)/F(4,3*L,a),)*2, lambda lo,hi: hi<0.35),
 ("F4(1.84)>0.00004", lambda a:(F(4,1.84,a),)*2, lambda lo,hi: lo>0.00004),
 ("F4(4L)<1.5e-6", lambda a:(F(4,4*L,a),)*2, lambda lo,hi: hi<1.5e-6),
 ("T(4L)<5e-6", lambda a:(T(4*L,a),)*2, lambda lo,hi: hi<5e-6)]
for name,f,test in chk:
    vals=[f(a) for a in ag]; lo=min(min(v) for v in vals); hi=max(max(v) for v in vals)
    print("%-22s min %.6g max %.6g  %s"%(name,lo,hi,test(lo,hi)))
# sparse-tall counterexample: a=0.96, h=0.5618, every N=1e5 steps one step +10
a=0.96;h=0.5618;N=100000
base=sum(((1 if k%2==0 else 0)-(1 if k%3==0 else 0))*G(k*h,a) for k in range(2,30))
corr=sum(k*((1 if k%2==0 else 0)-(1 if k%3==0 else 0))*(G(k*h+10,a)-G(k*h,a)) for k in range(2,30))/N
print("B(0.96,0.5618)=%.12e  sparse example delta=%.12e"%(base, base+corr))
# St1 bound
print("St1 margin G(1.66)-G(2.28)-5t^2T(2.28) min over a:", min(G(1.66,a)-G(2.28,a)-5*(1/50)**2*T(2.28,a) for a in ag))
