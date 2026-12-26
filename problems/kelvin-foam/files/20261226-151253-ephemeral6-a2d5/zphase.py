import numpy as np
from power import *
from scipy.optimize import fsolve, minimize
def S_z(p, verbose=False):
    z, ca = p
    a = 1.0; L = np.array([[a,0,0],[-a/2,a*np.sqrt(3)/2,0],[0,0,ca*a]])
    sites = [(.5,0,0),(0,.5,0),(.5,.5,0),(1/3,2/3,.5),(2/3,1/3,.5),(0,0,z),(0,0,1-z)]
    det = abs(np.linalg.det(L)); V = det/7
    def g(wv):
        w = [0,0,0,wv[0],wv[0],wv[1],wv[1]]
        r = cells(sites, w, L); return [r[3][0]-V, r[5][0]-V]
    wv = fsolve(g, [0.0, 0.0], xtol=1e-14)
    r = cells(sites, [0,0,0,wv[0],wv[0],wv[1],wv[1]], L)
    S, vs = S_of(r, det)
    if verbose: print('faces', [x[3] for x in r], 'vols', np.ptp(vs)/V, 'w', wv)
    return S
if __name__ == '__main__':
    import warnings; warnings.filterwarnings('ignore')
    best = None
    for x0 in [[0.3, 1.0], [0.25, 1.0136], [0.22, 1.05]]:
        res = minimize(S_z, x0, method='Nelder-Mead', options=dict(xatol=1e-8, fatol=1e-14, maxiter=800))
        print('start', x0, '-> z, c/a =', res.x, 'S = %.13f' % res.fun, 'nit', res.nit, flush=True)
        if best is None or res.fun < best.fun: best = res
    S_z(best.x, True)
    print('at c/a of kelvin-flat-tcp optimum (1.013636), z free:')
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda z: S_z([z, 1.0136364]), bounds=(0.2, 0.3), method='bounded', options=dict(xatol=1e-9))
    print('  z =', r.x, 'S = %.13f' % r.fun)
