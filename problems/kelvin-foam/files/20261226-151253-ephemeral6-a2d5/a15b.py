import numpy as np
from power import *
from scipy.optimize import fsolve
L = 4*np.eye(3)
sites = np.array([(0,0,0),(.5,.5,.5),(.25,0,.5),(.75,0,.5),(.5,.25,0),(.5,.75,0),(0,.5,.25),(0,.5,.75)])
for w in [-0.3, 0.0, 0.2, 0.5]:
    r = cells(sites, [w,w,0,0,0,0,0,0], L); print(w, r[0][0]-8, ((w+5)**3-128)/16)
w0 = 4*2**(1/3)-5
S0 = S_of(cells(sites,[w0,w0]+[0]*6,L),64)[0]
rng = np.random.default_rng(1)
def solveS(sx):
    def g(wv):
        ww = np.r_[0.0, wv]
        r = cells(sx, ww, L); return [x[0]-8 for x in r[1:]]
    wv = fsolve(g, np.r_[w0, [0]*6], xtol=1e-13)
    r = cells(sx, np.r_[0.0, wv]-np.r_[w0,0,0,0,0,0,0,0]*0, L)
    vs=[x[0] for x in r]; return S_of(r,64)[0], max(abs(np.array(vs)-8))
# weights relative: site0 weight 0 fixed, so other 2a gets w-w0.. reparam: set weights=(0, w1..w7) with initial (0,0,-w0..)
def solveS2(sx):
    def g(wv):
        r = cells(sx, np.r_[0.0, wv], L); return [x[0]-8 for x in r[1:]]
    init = np.r_[0.0, [-w0]*6]
    wv = fsolve(g, init, xtol=1e-13)
    r = cells(sx, np.r_[0.0, wv], L); vs=[x[0] for x in r]
    return S_of(r,64)[0], max(abs(np.array(vs)-8))
print('S0', S0, solveS2(sites))
for t in range(8):
    d = rng.normal(size=sites.shape); d /= np.abs(d).max()
    for eps in [0.01]:
        S, err = solveS2(sites + eps*d/4)  # frac displacement eps/4 -> abs eps
        print(t, eps, '%.3e'%(S-S0), '%.1e'%err)
