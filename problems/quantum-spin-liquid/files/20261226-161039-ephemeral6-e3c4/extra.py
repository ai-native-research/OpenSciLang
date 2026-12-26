import numpy as np
from lswt import avg_duffy, avg_mid, f_ratio
S=0.5
print("midpoint 400x400 g=0:", S-0.5*(avg_mid(f_ratio,0.0,400)-1))
# negative control: wrong formula with J2 put into B instead of A
def f_wrong(kx,ky,g):
    c1,c2=np.cos(kx),np.cos(ky); a=1.0; b=0.5*(c1+c2)-g*(1-c1*c2)
    return a/np.sqrt(np.abs((a-b)*(a+b)))
for g in (0.0,0.1,0.2):
    print("wrong(J2 in B) g=",g, S-0.5*(avg_mid(f_wrong,g,2000)-1), " correct", S-0.5*(avg_duffy(f_ratio,g,160,nsub=6)-1))
# negative control: drop the '-1' (normal-ordering constant)
print("drop -1 at g=0:", S-0.5*avg_duffy(f_ratio,0.0,80))
# divergence fit near g=1/2
eps=np.array([1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6])
d=np.array([0.5*(avg_duffy(f_ratio,0.5-e,200,nsub=14)-1) for e in eps])
Lg=np.log(1/eps)
c=np.polyfit(Lg,d,2); print("delta(eps):",dict(zip(eps,np.round(d,6)))); print("fit c2,c1,c0=",c, "resid",np.max(np.abs(np.polyval(c,Lg)-d)))
print("check 1/pi^2 =",1/np.pi**2)
