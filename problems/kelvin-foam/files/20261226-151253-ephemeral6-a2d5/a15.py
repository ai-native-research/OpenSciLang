import numpy as np, mpmath as mp
from power import *
L = 4*np.eye(3)
sites = [(0,0,0),(.5,.5,.5),(.25,0,.5),(.75,0,.5),(.5,.25,0),(.5,.75,0),(0,.5,.25),(0,.5,.75)]
def vols(w):
    r = cells(sites, [w,w,0,0,0,0,0,0], L)
    return r
r0 = vols(0.0); print('Voronoi vols', [round(x[0],6) for x in r0], [x[3] for x in r0[:3]])
f = lambda w: vols(w)[0][0] - 8.0
w = brentq(f, -1, 1, xtol=1e-15)
print('w*', w, '4*2^(1/3)-5 =', 4*2**(1/3)-5)
r = vols(w); S, V = S_of(r, 64.0)
print('vols', V); print('faces', [x[3] for x in r]); print('S numeric %.15f' % S)
mp.mp.dps = 40; c = mp.cbrt(2)
Sx = mp.mpf(3)/8*mp.sqrt(16+2*c-8*c**2) + mp.mpf(3)/2*mp.sqrt(5*c/2) + mp.mpf(3)/2*mp.sqrt(6+4*c/3-4*c**2)
print('closed form', Sx)
# Kelvin: bcc
rk = cells([(0,0,0),(.5,.5,.5)], [0,0], 4*np.eye(3)); Sk,_ = S_of(rk, 64.0); print('Kelvin S %.15f' % Sk, rk[0][3])
print('kelvin exact', 3*mp.cbrt(4)*(1+2*mp.sqrt(3))/4)
