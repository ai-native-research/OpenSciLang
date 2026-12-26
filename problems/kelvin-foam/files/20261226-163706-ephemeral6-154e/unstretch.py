"""Map each flat complex by M = Q^(1/2) (Q from the generalised lifting test), so the
quadratic part becomes the identity, and re-run the Euclidean (Q = I) lifting test.
Also report S before/after the map, the principal stretch ratios, and mu > 0."""
import sys, json
import numpy as np
import lift, qtest

def S_complex(fn):
    d, L, X, films = lift.load(fn)
    F = 0.0
    for f in films:
        P = np.array([X[g] + np.array(o, float) @ L for g, o in f['verts']])
        F += 0.5 * np.linalg.norm(sum(np.cross(P[m], P[(m + 1) % len(P)]) for m in range(len(P))))
    n = d['cells']
    V = abs(np.linalg.det(L)) / n
    return 2 * F / n / V ** (2 / 3)

for fn in sys.argv[1:]:
    out = lift.q_test(fn)
    Q = np.array(out['Q_basis'][0])
    if np.trace(Q) < 0:
        Q = -Q
    ev, U = np.linalg.eigh(Q)
    assert ev.min() > 0, 'Q not positive definite'
    M = U @ np.diag(np.sqrt(ev / ev.max())) @ U.T
    tag = fn.replace('\\', '/').split('/')[-1].replace('_flat.json', '')
    outfn = 'mapped_%s.json' % tag
    qtest.stretched(fn, M, outfn)
    r, *_ = lift.test(outfn, verbose=False)
    print(json.dumps(dict(name=tag, Q_eigen_ratio=(ev / ev.max()).tolist(), principal_stretch=np.sqrt(ev / ev.max()).tolist(),
                          S_original=S_complex(fn), S_mapped=S_complex(outfn),
                          mapped_residual_rel=r['residual_rel'], mapped_residual_inf=r['residual_inf'],
                          mapped_mu_min=r['mu_min'])))
