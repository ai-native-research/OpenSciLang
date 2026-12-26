"""Z phase: P6/mmm-symmetric equal-volume power diagram (3f + 2d + 2e(0,0,+-z)),
followed by a uniaxial map along c by factor s.  Parameters (z, c/a of the
power diagram r, s).  s = 1 is the family of the earlier record (a2d5)."""
import sys, json
import numpy as np
from scipy.optimize import minimize
from pd import solve_weights, S_of, S_mapped, signature
from runpd import z_sym

wc = [None]
def S_zs(p, ret=False):
    z, r, s = p
    L, F = z_sym(z, r)
    w, cs = solve_weights(L, F @ L, wc[0])
    if w is None:
        return 1e3
    wc[0] = w
    M = np.diag([1.0, 1.0, s])
    S = S_mapped(L, cs, M)
    if ret:
        return S, L, F, w, cs
    return S

if __name__ == '__main__':
    # control: s = 1 reproduces the plain power diagram value
    S1, L, F, w, cs = S_zs([0.25363827, 1.01853953, 1.0], True)
    print('control s=1: S_mapped = %.13f, S_of = %.13f' % (S1, S_of(L, cs)))
    best = None
    for x0 in [[0.25363827, 1.01853953, 1.0], [0.25, 1.0, 0.98], [0.26, 1.04, 1.02]]:
        res = minimize(S_zs, x0, method='Nelder-Mead',
                       options=dict(xatol=1e-10, fatol=1e-15, maxiter=4000, maxfev=8000))
        print('start', x0, '-> (z, r, s) =', res.x.tolist(), 'S = %.13f' % res.fun, 'nfev', res.nfev, flush=True)
        if best is None or res.fun < best.fun:
            best = res
    # polish with BFGS
    res = minimize(S_zs, best.x, method='BFGS', options=dict(gtol=1e-11, eps=1e-7))
    print('BFGS polish -> (z, r, s) =', res.x.tolist(), 'S = %.13f' % res.fun)
    S, L, F, w, cs = S_zs(res.x, True)
    z, r, s = res.x
    print('final c/a of mapped complex = r*s = %.10f' % (r * s), 'weights', w.tolist())
    print('cells', signature(cs))
    vol = np.array([c['vol'] for c in cs]); print('vol rel spread %.1e' % (np.ptp(vol) / vol.mean()))
    print('flat general optimum (kelvin-flat-tcp) 5.312246703393, difference %.3e' % (S - 5.312246703392949))
    json.dump(dict(z=z, r=r, s=s, S=S, weights=w.tolist()), open('zstretch_best.json', 'w'), indent=1)
