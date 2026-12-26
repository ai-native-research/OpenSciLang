import numpy as np, itertools
from power import *
fcc = [(0,0,0),(0,.5,.5),(.5,0,.5),(.5,.5,0)]
mg = [(0,0,0),(.25,.25,.25)]
cu = [(5/8,5/8,5/8),(5/8,7/8,7/8),(7/8,5/8,7/8),(7/8,7/8,5/8)]
sites = [tuple((np.array(a)+np.array(t))%1) for t in fcc for a in mg] + [tuple((np.array(a)+np.array(t))%1) for t in fcc for a in cu]
n=len(sites); Lb=4.0; L=Lb*np.eye(3); V=Lb**3/n
w8 = lambda w: [w]*8+[0]*16
r = cells(sites, w8(0), L); print('Voronoi', [x[3] for x in r[:1]], [x[3] for x in r[8:9]], r[0][0], r[8][0])
w = brentq(lambda w: cells(sites, w8(w), L)[0][0]-V, -1.5, 1.5, xtol=1e-15)
r = cells(sites, w8(w), L); S,vs = S_of(r, Lb**3)
print('w*', w, 'vol spread', max(vs)-min(vs), 'S %.15f'%S, [x[3] for x in r[:1]], [x[3] for x in r[8:9]])
for LL in [4.0, 2*2**0.5*1.0]:
    pass
import numpy.polynomial.polynomial as P
print('roots of -7w^3+39w^2+1779w+1093', np.roots([-7,39,1779,1093]))
# scale: weight scales as length^2. find box side where w* = -0.62388
for Lb2 in [2.0,4.0,8.0, 2**(1/3)*4]:
    print(Lb2, w*(Lb2/4)**2)
