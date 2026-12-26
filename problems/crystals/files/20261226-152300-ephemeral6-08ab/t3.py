import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stack import *
from scipy.optimize import brentq, minimize
l0 = brentq(lambda l: sum(((1 if k%2==0 else 0)-(1 if k%3==0 else 0))*G_float(k*l,0.96) for k in range(2,30)), 0.5617, 0.5619, xtol=1e-15)
print("float zero of B(0.96,l):", repr(l0))
for a in np.linspace(0.96,0.99,7):
    print(" a=%.3f  delta(ABC, h=l0) = %.3e" % (a, delta([1],[l0],a,K=30)))
print("ABC at a=0.96, h=l0-1e-6:", delta([1],[l0-1e-6],0.96,K=30))
for a in (0.96,0.975,0.99):
    print("avg counterexample a=%.3f (0.5,0.5,0.6857) ABC: %.5f" % (a, delta([1,1,1],[0.5,0.5,0.6857],a,K=30)))
random.seed(20261226)
mn = (1e9,None)
for t in range(400):
    N = random.randint(1,8)
    s = [random.choice([1,-1]) for _ in range(N)]
    if N%2==0 and all(s[i]!=s[i+1] for i in range(N-1)) and s[0]!=s[-1]: continue
    sc = random.choice([1e-4,1e-2,0.1,0.5,3])
    h = [l0 + sc*random.random() for _ in range(N)]
    a = random.uniform(0.96,0.99)
    d = delta(s,h,a,K=30)
    if d < mn[0]: mn = (d,(s,h,a))
print("random min delta:", mn[0], mn[1])
