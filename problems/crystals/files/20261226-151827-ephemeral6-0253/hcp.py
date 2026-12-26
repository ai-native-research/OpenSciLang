# Lower bound for HCP per-atom energy (any scale) for c/a in [1.60,1.67], own code.
import math, numpy as np
from lat import sums, tail6
s3 = math.sqrt(3)
def hcp(c): return [[1,0,0],[.5,s3/2,0],[0,0,c]], [[0,0,0],[.5,s3/6,c/2]]
Rc = 20.0; n = 70
cs = np.linspace(1.60, 1.67, n + 1)
cache = {}
def S(c):
    if c not in cache: cache[c] = sums(*hcp(c), Rc)
    return cache[c]
worst = np.inf
for c1, c2 in zip(cs[:-1], cs[1:]):
    S6a, _, dmin, _ = S(c1); _, S12b, _, _ = S(c2)
    lb = -(S6a + tail6(Rc, dmin/2))**2 / (2*S12b)
    worst = min(worst, lb)
print('c/a in [1.60,1.67], %d intervals, Rc=%g: HCP energy >= %.9f' % (n, Rc, worst))
S6,S12,dm,_ = sums(*hcp(1.632763),40.0); print('float trunc energy at c/a=1.632763, Rc=40: %.9f (upper bound)' % (-S6*S6/(2*S12)))
