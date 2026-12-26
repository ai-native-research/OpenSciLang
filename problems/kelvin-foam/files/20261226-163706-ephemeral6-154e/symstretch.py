"""Symmetric equal-volume power diagram + uniaxial map along c by factor s.

python symstretch.py c14|sigma [s_fixed]
Parameters: free Wyckoff coordinates, c/a of the power diagram (r), and s.
With s fixed to 1 this is the ordinary symmetric power-diagram family.
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
from pd import solve_weights, S_of, S_mapped, signature


def closure(gens):
    """gens: list of (R, t) acting on fractional row vectors x -> x R^T + t (mod 1)."""
    G = [(np.eye(3), np.zeros(3))]
    changed = True
    while changed:
        changed = False
        for (R1, t1) in list(G):
            for (R2, t2) in gens:
                R = R2 @ R1
                t = np.mod(R2 @ t1 + t2, 1.0)
                if not any(np.allclose(R, Rg) and np.allclose(np.mod(t - tg + 0.5, 1) - 0.5, 0, atol=1e-9) for Rg, tg in G):
                    G.append((R, t)); changed = True
    return G


def orbit(G, p):
    out = []
    for R, t in G:
        q = np.mod(R @ np.asarray(p, float) + t, 1.0)
        if not any(np.allclose(np.mod(q - r + 0.5, 1) - 0.5, 0, atol=1e-7) for r in out):
            out.append(q)
    return out


I = np.eye(3)
# P6_3/mmc (No. 194), hexagonal axes
HEX = closure([(np.array([[0, -1, 0], [1, -1, 0], [0, 0, 1]], float), np.zeros(3)),   # 3-fold
               (np.diag([-1., -1, 1]), np.array([0, 0, .5])),                         # 2_1 along c
               (np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]], float), np.zeros(3)),    # (y, x, -z)
               (-I, np.zeros(3))])
# P4_2/mnm (No. 136)
TET = closure([(np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]], float), np.array([.5, .5, .5])),  # 4_2
               (np.array([[1, 0, 0], [0, -1, 0], [0, 0, -1]], float), np.array([.5, .5, .5])),
               (-I, np.zeros(3))])


def build(name, p):
    if name == 'c14':
        z4f, x6h, r = p[:3]
        reps = [(0, 0, 0), (1 / 3, 2 / 3, z4f), (x6h, 2 * x6h, .25)]
        L = np.array([[1, 0, 0], [-.5, np.sqrt(3) / 2, 0], [0, 0, r]])
        G = HEX
    elif name == 'sigma':
        x4f, x1, y1, x2, y2, x8j, z8j, r = p[:8]
        reps = [(0, 0, 0), (x4f, x4f, 0), (x1, y1, 0), (x2, y2, 0), (x8j, x8j, z8j)]
        L = np.diag([1, 1, r])
        G = TET
    F = np.array([q for rep in reps for q in orbit(G, rep)])
    return L, F


START = {'c14': [0.063, -0.17, np.sqrt(8 / 3)],
         'sigma': [.398, .464, .131, .741, .066, .183, .252, .52]}
NCELL = {'c14': 12, 'sigma': 30}
FLAT = {'c14': 5.327898614795953, 'sigma': 5.3013264134922045}   # general flat optima (prior records)

wc = [None]
NF = [None]


def S_p(p, sfix=None, ret=False):
    name = MODE
    s = p[-1] if sfix is None else sfix
    q = p if sfix is not None else p[:-1]
    L, F = build(name, q)
    if len(F) != NCELL[name]:
        return 1e3
    w, cs = solve_weights(L, F @ L, wc[0])
    if w is None:
        return 1e3
    nf = sum(len(c['faces']) for c in cs)
    if NF[0] is not None and nf != NF[0]:
        return 1e3
    wc[0] = w
    S = S_mapped(L, cs, np.diag([1.0, 1.0, s]))
    if ret:
        return S, L, F, w, cs
    return S


if __name__ == '__main__':
    MODE = sys.argv[1]
    sfix = float(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != 'free' else None
    p0 = np.array(START[MODE], float)
    S0, L, F, w, cs = S_p(p0, sfix=1.0, ret=True)
    NF[0] = sum(len(c['faces']) for c in cs)
    print(MODE, 'start (Voronoi-topology sites, equal-volume PD)', 'S = %.12f' % S0, 'films', NF[0] // 2,
          'cells', signature(cs), flush=True)
    x0 = p0 if sfix is not None else np.r_[p0, 1.0]
    t = time.time()
    it = [0]
    def cb(x):
        it[0] += 1
        print('   BFGS it', it[0], 'S = %.13f' % S_p(x, sfix), '%.0fs' % (time.time() - t), flush=True)
    res = minimize(lambda x: S_p(x, sfix), x0, method='BFGS', callback=cb,
                   options=dict(gtol=1e-10, eps=1e-7, maxiter=300))
    print('BFGS -> S = %.13f nit %d |g|inf %.1e %s %.0fs' % (res.fun, res.nit, abs(res.jac).max(), res.message, time.time() - t), flush=True)
    res2 = minimize(lambda x: S_p(x, sfix), res.x, method='Nelder-Mead',
                    options=dict(xatol=1e-10, fatol=1e-15, maxfev=int(sys.argv[3]) if len(sys.argv) > 3 else 600, adaptive=True))
    print('Nelder-Mead polish -> S = %.13f nfev %d' % (res2.fun, res2.nfev), flush=True)
    if res2.fun < res.fun:
        res = res2
    print('final params', res.x.tolist(), flush=True)
    S, L, F, w, cs = S_p(res.x, sfix, ret=True)
    vol = np.array([c['vol'] for c in cs])
    print('cells', signature(cs), 'films', sum(len(c['faces']) for c in cs) // 2, 'vol rel spread %.1e' % (np.ptp(vol) / vol.mean()))
    print('general flat optimum %.13f, difference %.3e' % (FLAT[MODE], S - FLAT[MODE]))
    json.dump(dict(name=MODE, s_fixed=sfix, params=res.x.tolist(), S=S, weights=w.tolist()),
              open('symstretch_%s_%s.json' % (MODE, 'free' if sfix is None else 's1'), 'w'), indent=1)
