"""Controls + unconstrained (no-symmetry) equal-volume power-diagram minimisation.

python runpd.py controls
python runpd.py z FLATDIR        (FLATDIR holds z_flat.json from kelvin-flat-tcp)
python runpd.py c14 FLATDIR2     (FLATDIR2 holds c14_flat.json from kelvin-curved-tcp)
python runpd.py sigma FLATDIR
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize
from pd import cells, solve_weights, S_of, signature, Problem
import lift

np.set_printoptions(precision=6, suppress=True)


def z_sym(z, ca):
    L = np.array([[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [0, 0, ca]])
    F = np.array([(.5, 0, 0), (0, .5, 0), (.5, .5, 0), (1 / 3, 2 / 3, .5), (2 / 3, 1 / 3, .5), (0, 0, z), (0, 0, 1 - z)])
    return L, F


def a15():
    L = np.eye(3)
    F = np.array([(0, 0, 0), (.5, .5, .5), (.25, 0, .5), (.75, 0, .5), (.5, .25, 0), (.5, .75, 0), (0, .5, .25), (0, .5, .75)])
    return L, F


def report(tag, L, F):
    w, cs = solve_weights(L, F @ L)
    n = len(F)
    V = abs(np.linalg.det(L)) / n
    vol = np.array([c['vol'] for c in cs])
    print(tag, 'S = %.13f' % S_of(L, cs), 'vol rel spread %.1e' % (np.ptp(vol) / V),
          'films', sum(len(c['faces']) for c in cs) // 2, 'cells', signature(cs), flush=True)
    return w, cs


def lsfit_start(fn):
    out, u, A, r = lift.test(fn, verbose=False)
    d = json.load(open(fn))
    n = d['cells']
    L = np.array(d['lattice'], float)
    P = u[:3 * n].reshape(n, 3) / 2
    Ln = L / L[0, 0]
    F = P @ np.linalg.inv(L)
    return Ln, F, out


def minimise(L, F, nfaces, label, eps=1e-7, maxiter=400):
    pr = Problem(L, F)
    pr.nfaces = nfaces
    S0 = pr.S(pr.x0)
    t = time.time()
    hist = []
    def cb(x):
        hist.append(pr.S(x))
        if len(hist) % 10 == 0:
            print('   ', label, 'it', len(hist), 'S = %.12f' % hist[-1], '%.0fs' % (time.time() - t), flush=True)
    res = minimize(pr.S, pr.x0, method='BFGS', jac='2-point', callback=cb,
                   options=dict(gtol=1e-9, maxiter=maxiter, eps=eps))
    L1, F1 = pr.unpack(res.x)
    print(label, 'start S = %.12f' % S0, '-> S = %.12f' % res.fun, 'nit', res.nit, 'msg', res.message,
          '|g|inf %.1e' % np.abs(res.jac).max(), '%.0fs' % (time.time() - t), flush=True)
    return res, L1, F1


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'controls':
        report('A15 power diagram (expect 5.2969504172637)', *a15())
        report('Z symmetric optimum of a2d5 (expect 5.3122929784)', *z_sym(0.25363827, 1.01853953))
        sys.exit()
    name = mode
    fn = sys.argv[2] + '/' + name + '_flat.json'
    d = json.load(open(fn))
    flatS = d['flat_equal_volume']['S']
    nfaces = 2 * len(d['films'])
    print(name, 'general flat optimum S =', flatS, 'films', len(d['films']))
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    starts = []
    Ls, Fs, liftout = lsfit_start(fn)
    print('lift test:', json.dumps(liftout))
    starts.append(('lsfit', Ls, Fs))
    if name == 'z':
        starts.append(('sym', *z_sym(0.25363827, 1.01853953)))
    for k in range(int(sys.argv[4]) if len(sys.argv) > 4 else 2):
        starts.append(('lsfit+rand%d' % k, Ls, Fs + rng.normal(0, 0.01, Fs.shape)))
    best = None
    for label, L, F in starts:
        try:
            report(label + ' start', L, F)
        except Exception as e:
            print(label, 'start failed', e); continue
        res, L1, F1 = minimise(L, F, nfaces, label)
        w, cs = report(label + ' final', L1, F1)
        if best is None or res.fun < best[0]:
            best = (res.fun, L1, F1, w)
    S, L1, F1, w = best
    print('BEST', name, 'S_pd = %.12f' % S, 'flat optimum %.12f' % flatS, 'gap %.3e' % (S - flatS))
    json.dump(dict(name=name, S_power_diagram_min=S, S_flat_general=flatS, lattice=L1.tolist(),
                   fractional_sites=F1.tolist(), weights=w.tolist()),
              open('pdmin_%s.json' % name, 'w'), indent=1)
