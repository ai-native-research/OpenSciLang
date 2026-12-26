"""Is a periodic flat-faced cell complex a (periodic) power diagram?

Periodic Maxwell-Cremona lifting test, linear in the unknowns.
Power function of cell i translated by lattice vector t (cartesian T = t@L):
    pi_{i,t}(x) = |x|^2 - f_{i,t}(x),  f_{i,t}(x) = (a_i + 2T).x + b_i - a_i.T - |T|^2
with a_i = 2 p_i, b_i = w_i - |p_i|^2.  For a film between cell i (shift 0) and
cell j (shift t), lying in plane {x : n.x = d} (n unit, oriented from i to j),
the film must be the radical plane:  f_i = f_{j,t} on the plane, i.e.
    (a_j + 2T - a_i) = mu n                      (3 equations)
    b_j - a_j.T - |T|^2 - b_i + mu d = 0          (1 equation)
and mu > 0 (site of j beyond site of i along n, which makes the lifting locally
convex across every film).  Unknowns a (3n), b (n), mu (one per film).
Gauge: adding a common constant to all b_i (1 dimension).  Translating all
sites is NOT a gauge in the periodic setting (the translated weights would not
stay periodic), so the expected null space is 1-dimensional.  We solve
min ||A u - r|| by lstsq and report the residual relative to |r|, plus the rank and smallest singular values.

Usage: python lift.py file_flat.json [more.json ...]
"""
import sys, json
import numpy as np


def load(fn):
    d = json.load(open(fn))
    L = np.array(d['lattice'], float)         # rows = lattice vectors
    X = np.array(d['vertices_xyz'], float)
    films = d['films']
    return d, L, X, films


def film_geometry(L, X, f):
    P = np.array([X[g] + np.array(o, float) @ L for g, o in f['verts']])
    c = P.mean(0)
    _, s, vt = np.linalg.svd(P - c)
    n = vt[2]
    planarity = np.abs((P - c) @ n).max()
    return P, c, n, planarity


def cell_centroids(L, X, films, ncell):
    acc = [[] for _ in range(ncell)]
    for f in films:
        i, j = f['cells']
        T = np.array(f['shift'], float) @ L
        P = np.array([X[g] + np.array(o, float) @ L for g, o in f['verts']])
        acc[i].append(P)
        acc[j].append(P - T)
    return np.array([np.vstack(a).mean(0) for a in acc])


def lift_system(L, X, films, ncell):
    C = cell_centroids(L, X, films, ncell)
    nf = len(films)
    nu = 4 * ncell + nf
    rows, rhs = [], []
    plan = 0.0
    for k, f in enumerate(films):
        i, j = f['cells']
        T = np.array(f['shift'], float) @ L
        P, c, n, pl = film_geometry(L, X, f)
        plan = max(plan, pl)
        if n @ ((C[j] + T) - C[i]) < 0:
            n = -n
        d = n @ c
        for q in range(3):
            r = np.zeros(nu)
            r[3 * j + q] += 1.0
            r[3 * i + q] -= 1.0
            r[4 * ncell + k] = -n[q]
            rows.append(r); rhs.append(-2 * T[q])
        r = np.zeros(nu)
        r[3 * ncell + j] += 1.0
        r[3 * ncell + i] -= 1.0
        r[3 * j:3 * j + 3] += -T
        r[4 * ncell + k] = d
        rows.append(r); rhs.append(T @ T)
    return np.array(rows), np.array(rhs), plan


def test(fn, verbose=True):
    d, L, X, films = load(fn)
    n = d['cells']
    A, r, plan = lift_system(L, X, films, n)
    u, *_ = np.linalg.lstsq(A, r, rcond=None)
    res = A @ u - r
    sv = np.linalg.svd(A, compute_uv=False)
    rank = int((sv > 1e-9 * sv[0]).sum())
    mu = u[4 * n:]
    out = dict(file=fn.replace('\\', '/').split('/')[-1], cells=n, films=len(films),
               unknowns=A.shape[1], equations=A.shape[0], rank=rank,
               null_dim=A.shape[1] - rank, planarity_max=plan,
               residual_inf=float(np.abs(res).max()), residual_rel=float(np.linalg.norm(res) / np.linalg.norm(r)),
               mu_min=float(mu.min()), mu_max=float(mu.max()),
               sv_smallest=[float(x) for x in sv[-6:]])
    # augmented-matrix test: smallest singular value of [A | r] (scaled)
    Ar = np.hstack([A, r[:, None] / np.linalg.norm(r)])
    sva = np.linalg.svd(Ar, compute_uv=False)
    out['aug_rank'] = int((sva > 1e-9 * sva[0]).sum())
    if verbose:
        print(json.dumps(out))
    return out, u, A, r


if __name__ == '__main__':
    for fn in sys.argv[1:]:
        test(fn)


# ---------------------------------------------------------------------------
# Generalised test: quadratic part Q (symmetric 3x3) also unknown.
# Rows:  a_j + 2 Q T - a_i - mu n = 0 ;  b_j - a_j.T - T^T Q T - b_i + mu d = 0.
# Homogeneous in (a, b, mu, Q).  Q = I recovers the Euclidean power diagram,
# Q positive definite = affine image of a power diagram.  Trivial solutions:
# Q = 0, mu = 0, a_i = const vector, b_i - (const vector).T ... (a = c, b = const).
QIDX = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def q_system(L, X, films, ncell):
    C = cell_centroids(L, X, films, ncell)
    nf = len(films)
    nu = 4 * ncell + nf + 6
    rows = []
    for k, f in enumerate(films):
        i, j = f['cells']
        T = np.array(f['shift'], float) @ L
        P, c, n, pl = film_geometry(L, X, f)
        if n @ ((C[j] + T) - C[i]) < 0:
            n = -n
        d = n @ c
        for q in range(3):
            r = np.zeros(nu)
            r[3 * j + q] += 1.0; r[3 * i + q] -= 1.0
            r[4 * ncell + k] = -n[q]
            for m, (s, t_) in enumerate(QIDX):       # (2 Q T)_q
                if s == q: r[4 * ncell + nf + m] += 2 * T[t_]
                if t_ == q and s != t_: r[4 * ncell + nf + m] += 2 * T[s]
            rows.append(r)
        r = np.zeros(nu)
        r[3 * ncell + j] += 1.0; r[3 * ncell + i] -= 1.0
        r[3 * j:3 * j + 3] += -T
        r[4 * ncell + k] = d
        for m, (s, t_) in enumerate(QIDX):           # -T^T Q T
            r[4 * ncell + nf + m] -= T[s] * T[t_] * (1 if s == t_ else 2)
        rows.append(r)
    return np.array(rows)


def q_test(fn):
    d, L, X, films = load(fn)
    n = d['cells']
    A = q_system(L, X, films, n)
    U, s, vt = np.linalg.svd(A)
    tol = 1e-9 * s[0]
    null = vt[s < tol] if len(s) == A.shape[1] else vt[np.r_[s, np.zeros(A.shape[1] - len(s))] < tol]
    Qpart = null[:, -6:]
    qrank = np.linalg.matrix_rank(Qpart, tol=1e-8) if len(null) else 0
    out = dict(file=fn.replace('\\', '/').split('/')[-1], null_dim=int(len(null)), Q_dim=int(qrank),
               s_smallest=[float(x) for x in np.sort(s)[:4]])
    if qrank:
        # basis of admissible Q, normalised
        uq, sq, vq = np.linalg.svd(Qpart)
        out['Q_basis'] = []
        for m in range(qrank):
            qv = vq[m]
            Q = np.zeros((3, 3))
            for k_, (a_, b_) in enumerate(QIDX):
                Q[a_, b_] = Q[b_, a_] = qv[k_]
            Q /= np.abs(Q).max()
            out['Q_basis'].append(Q.tolist())
    print(json.dumps(out))
    return out
