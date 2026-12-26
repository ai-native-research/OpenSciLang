"""Independent curved equal-volume foam relaxation (verification of kelvin-curved-tcp).
Written from scratch; only the input topology (films: two cells, periodic shift, vertex ring
with image shifts) and flat vertex coordinates are read from the *_flat.json files.
Discretisation: each film = fan from a film-centre point, each fan triangle refined m^2.
All mesh points move freely in 3D; lattice (lower-triangular, 6 dof) is free.
Equal volumes enforced by augmented Lagrangian, inner solver scipy L-BFGS-B.
"""
import json, sys, time, numpy as np
from scipy.optimize import minimize

def build(d, m):
    X0 = np.array(d['vertices_xyz'], float)
    L0 = np.array(d['lattice'], float)
    pts = []          # initial coordinates (in their own base frame)
    key2idx = {}
    def getpt(key, xyz):
        if key not in key2idx:
            key2idx[key] = len(pts); pts.append(xyz)
        return key2idx[key]
    for i, x in enumerate(X0): getpt(('v', i), x)
    tris = []         # (film, [idx0,idx1,idx2], [s0,s1,s2])  shifts in film (cell0) frame
    films = d['films']
    for fi, f in enumerate(films):
        ring = [(v, np.array(s, int)) for v, s in f['verts']]
        P = [X0[v] + s @ L0 for v, s in ring]
        C = np.mean(P, axis=0)
        k = len(ring)
        def edge_point(a, b, t):   # point at t/m from ring a to ring b, global edge key
            (va, sa), (vb, sb) = ring[a], ring[b]
            if t == 0: return key2idx[('v', va)], sa
            if t == m: return key2idx[('v', vb)], sb
            # canonical orientation
            if (va, tuple(sa - sa)) <= (vb, tuple(sb - sa)) and (va < vb or (va == vb and tuple(sb - sa) > (0, 0, 0))):
                key = ('e', va, vb, tuple(sb - sa), t); base = sa
                xyz = X0[va] + (X0[vb] + (sb - sa) @ L0 - X0[va]) * t / m
            else:
                key = ('e', vb, va, tuple(sa - sb), m - t); base = sb
                xyz = X0[vb] + (X0[va] + (sa - sb) @ L0 - X0[vb]) * (m - t) / m
            return getpt(key, xyz), base
        zero = np.zeros(3, int)
        for a in range(k):
            b = (a + 1) % k
            grid = {}
            for i in range(m + 1):          # i: weight towards centre
                for j in range(m + 1 - i):   # j: weight towards b; rest towards a
                    l = m - i - j
                    if i == 0:
                        grid[(i, j)] = edge_point(a, b, j)
                    elif l == 0 and i < m:     # spoke centre-b, shared with next fan triangle
                        xyz = C + (P[b] - C) * (m - i) / m
                        grid[(i, j)] = (getpt(('s', fi, b, i), xyz - 0), zero)
                    elif j == 0 and i < m:     # spoke centre-a
                        xyz = C + (P[a] - C) * (m - i) / m
                        grid[(i, j)] = (getpt(('s', fi, a, i), xyz), zero)
                    elif i == m:
                        grid[(i, j)] = (getpt(('c', fi), C), zero)
                    else:
                        xyz = (i * C + j * P[b] + l * P[a]) / m
                        grid[(i, j)] = (getpt(('f', fi, a, i, j), xyz), zero)
            for i in range(m):
                for j in range(m - i):
                    for tri in ([(i, j), (i, j + 1), (i + 1, j)],
                                [(i, j + 1), (i + 1, j + 1), (i + 1, j)] if i + j + 1 < m else None):
                        if tri is None: continue
                        tris.append((fi, [grid[t][0] for t in tri], [grid[t][1] for t in tri]))
    # base-frame coordinates of non-vertex points were given in film frame already (shift zero) except
    # edge points which are stored in their canonical-base frame (= X0[va] frame): consistent.
    Q0 = np.array(pts)
    T = np.array([t[1] for t in tris]); Sh = np.array([t[2] for t in tris]); F = np.array([t[0] for t in tris])
    return Q0, L0, T, Sh, F

def setup(d, m):
    Q0, L0, T, Sh, F = build(d, m)
    films = d['films']; n = d['cells']
    c0 = np.array([f['cells'][0] for f in films]); c1 = np.array([f['cells'][1] for f in films])
    fsh = np.array([f['shift'] for f in films], float)
    return dict(Q0=Q0, L0=L0, T=T, Sh=Sh.astype(float), F=F, c0=c0[F], c1=c1[F], fsh=fsh[F], n=n)

def evaluate(Q, L, M, sign_conv, orient):
    T, Sh = M['T'], M['Sh']
    P = Q[T] + np.einsum('tki,ij->tkj', Sh, L)     # (nt,3,3)
    p0, p1, p2 = P[:, 0], P[:, 1], P[:, 2]
    cr = np.cross(p1 - p0, p2 - p0)
    nrm = np.linalg.norm(cr, axis=1)
    area = 0.5 * nrm.sum()
    # volume contributions: cell0 sees film as given; cell1 sees it translated by sign_conv*shift*L
    trip0 = np.einsum('ti,ti->t', p0, np.cross(p1, p2)) / 6
    off = sign_conv * (M['fsh'] @ L)               # translation applied for cell1 frame
    q0, q1, q2 = p0 + off, p1 + off, p2 + off
    trip1 = np.einsum('ti,ti->t', q0, np.cross(q1, q2)) / 6
    n = M['n']
    V = np.zeros(n)
    np.add.at(V, M['c0'], orient * trip0)
    np.add.at(V, M['c1'], -orient * trip1)
    return area, V, P, cr, nrm, (q0, q1, q2), off

def grads(Q, L, M, sign_conv, orient, w):
    """area, V and gradient of area + w.V wrt Q, L"""
    area, V, P, cr, nrm, (q0, q1, q2), off = evaluate(Q, L, M, sign_conv, orient)
    p0, p1, p2 = P[:, 0], P[:, 1], P[:, 2]
    u = cr / nrm[:, None]
    gA = 0.5 * np.stack([np.cross(p1 - p2, u), np.cross(p2 - p0, u), np.cross(p0 - p1, u)], 1)
    w0 = orient * w[M['c0']]; w1 = -orient * w[M['c1']]
    gV0 = np.stack([np.cross(p1, p2), np.cross(p2, p0), np.cross(p0, p1)], 1) / 6 * w0[:, None, None]
    gV1 = np.stack([np.cross(q1, q2), np.cross(q2, q0), np.cross(q0, q1)], 1) / 6 * w1[:, None, None]
    G = gA + gV0 + gV1                                    # grad wrt P (and q has same dq/dQ)
    gQ = np.zeros_like(Q); np.add.at(gQ, M['T'], G)
    gL = np.einsum('tki,tkj->ij', M['Sh'], G) + sign_conv * np.einsum('ti,tj->ij', M['fsh'], gV1.sum(1))
    return area, V, gQ, gL

def run(d, m, conv, orient, log, Qinit=None, Linit=None):
    M = setup(d, m)
    Q = M['Q0'].copy() if Qinit is None else Qinit
    L = M['L0'].copy() if Linit is None else Linit
    n = M['n']; V0 = abs(np.linalg.det(M['L0'])) / n
    tril = np.tril_indices(3)
    nq = Q.size
    lam = np.zeros(n); mu = 10.0
    def pack(Q, L): return np.concatenate([Q.ravel(), L[tril]])
    def unpack(x):
        Q = x[:nq].reshape(-1, 3); L = np.zeros((3, 3)); L[tril] = x[nq:]; return Q, L
    x = pack(Q, L)
    for outer in range(12):
        def fun(x):
            Q, L = unpack(x)
            # f = A + lam.(V-V0) + mu/2 |V-V0|^2 ; gradient weight w = lam + mu (V-V0)
            area, V, _, _, _, _, _ = evaluate(Q, L, M, conv, orient)
            w = lam + mu * (V - V0)
            area, V, gQ, gL = grads(Q, L, M, conv, orient, w)
            f = area + lam @ (V - V0) + 0.5 * mu * ((V - V0) ** 2).sum()
            return f, np.concatenate([gQ.ravel(), gL[tril]])
        r = minimize(fun, x, jac=True, method='L-BFGS-B', options=dict(maxiter=30000, maxcor=50, ftol=1e-15, gtol=1e-10))
        x = r.x
        Q, L = unpack(x)
        area, V, *_ = evaluate(Q, L, M, conv, orient)
        lam = lam + mu * (V - V0)
        err = np.abs(V - V0).max() / V0
        S = area * 2 / n / V0 ** (2 / 3)
        log(f"  m={m} outer={outer} S={S:.10f} maxrelVerr={err:.2e} nit={r.nit} |g|={np.abs(r.jac).max():.1e}")
        if err < 1e-12 and outer >= 3: break
    # exact-volume-scaling S: use mean volume (sum V = det L)
    area, V, P, cr, *_ = evaluate(Q, L, M, conv, orient)
    Vm = V.mean()
    S = area * 2 / n / Vm ** (2 / 3)
    return S, Q, L, M, V, P, cr

if __name__ == '__main__':
    path = sys.argv[1]; ms = [int(a) for a in sys.argv[2:]]
    d = json.load(open(path))
    # determine shift convention / orientation on flat config with m=1
    M = setup(d, 1)
    best = None
    for conv in (+1, -1):
        for orient in (+1, -1):
            area, V, *_ = evaluate(M['Q0'], M['L0'], M, conv, orient)
            V0 = abs(np.linalg.det(M['L0'])) / M['n']
            e = np.abs(V - V0).max()
            if best is None or e < best[0]: best = (e, conv, orient, area * 2 / M['n'] / V0 ** (2/3))
    print(d['name'], 'flat check: max|V-V0|=%.2e conv=%d orient=%d S_flat=%.10f' % best, flush=True)
    _, conv, orient, _ = best
    out = []
    for m in ms:
        t = time.time()
        S, Q, L, Mm, V, P, cr = run(d, m, conv, orient, lambda s: print(s, flush=True))
        # flip check: compare triangle normal to its film's flat normal (flat mesh)
        M0 = setup(d, m)
        P0 = M0['Q0'][M0['T']] + np.einsum('tki,ij->tkj', M0['Sh'], M0['L0'])
        cr0 = np.cross(P0[:, 1] - P0[:, 0], P0[:, 2] - P0[:, 0])
        cosmin = (np.einsum('ti,ti->t', cr, cr0) / np.linalg.norm(cr, axis=1) / np.linalg.norm(cr0, axis=1)).min()
        rec = dict(name=d['name'], m=m, S=S, ntri=len(Mm['T']), Vrelspread=float((V.max() - V.min()) / V.mean()),
                   cosmin=float(cosmin), lattice=L.tolist(), sec=round(time.time() - t, 1))
        print('RESULT', json.dumps(rec), flush=True)
