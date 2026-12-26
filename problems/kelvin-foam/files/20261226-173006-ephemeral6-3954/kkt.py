"""First-order (KKT) test in the FULL flat class with fixed combinatorics.

Variables: every foam vertex (unique up to translation), every face plane
(n_f, d_f) and the 3x3 lattice.  Constraints: each vertex lies on the planes of
its faces, |n_f| = 1, every cell volume equals det(L)/N.  Objective: total
membrane area F.  At a constrained stationary point grad F lies in the row space
of the constraint Jacobian (plus det L fixed); we report the least-squares residual
||grad F - J^T lambda|| / ||grad F||.

Usage: python kkt.py RESULT_JSON [RESULT_JSON ...]   (files written by run.py)
"""
import json, sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsqr
import flatpd as fp


def tri_area_grad(a, b, c):
    n = np.cross(b - a, c - a)
    nn = np.linalg.norm(n, axis=1, keepdims=True)
    u = n / nn
    # d|n|/2 wrt a, b, c
    ga = 0.5 * np.cross(u, c - b)
    gb = 0.5 * np.cross(u, a - c)
    gc = 0.5 * np.cross(u, b - a)
    return 0.5 * nn[:, 0], ga, gb, gc


def kkt(path):
    R = json.load(open(path, encoding="utf-8"))
    s = np.array(R["frac_sites"]); Lr = np.array(R["lattice_ref"]); G = np.array(R["G"])
    w = np.array(R["weights"]); n = len(s)
    p = s @ Lr
    topo = fp.topology(p, w, Lr)
    foam = fp.Foam(topo, n)
    Xr = foam.vertices(p, w, Lr)
    L = Lr @ G                      # final lattice (rows)
    X = Xr @ G                      # final local vertex coordinates
    P = p @ G
    # ---- unique vertices: key = 4 labels shifted so that the smallest one has T=0
    keys, offs = [], []
    for g in range(len(X)):
        i = foam.vi[g]
        labs = [(i, (0, 0, 0))] + [(int(foam.vo[g, k]), tuple(int(t) for t in foam.vt[g, k])) for k in range(3)]
        m = min(labs)
        T0 = np.array(m[1])
        key = tuple(sorted((c, tuple(np.array(t) - T0)) for c, t in labs))
        keys.append(key); offs.append(T0)
    uniq = {k: idx for idx, k in enumerate(dict.fromkeys(keys))}
    vid = np.array([uniq[k] for k in keys]); offs = np.array(offs, float)
    nv = len(uniq)
    Xc = np.zeros((nv, 3))
    Xc[vid] = X - offs @ L
    chk = np.abs(Xc[vid] + offs @ L - X).max()
    # ---- variables: Xc (3nv), L (9), n_f (3nf), d_f (nf)
    # unique faces: owner i -> (j,T) taken once
    faces = []
    tri_of_face = {}
    for f in range(foam.nface):
        i, j, T = foam.fo[f], foam.fj[f], tuple(foam.ft[f].astype(int))
        if (i, (0, 0, 0)) < (j, T):
            faces.append(f)
    nf = len(faces)
    iX = lambda v: 3 * v
    iL = 3 * nv
    iN = iL + 9
    iD = iN + 3 * nf
    nvar = iD + nf
    # objective gradient and volume Jacobian through local vertices g
    gF = np.zeros(nvar)
    rows, cols, vals = [], [], []
    a, b, c = X[foam.tri[:, 0]], X[foam.tri[:, 1]], X[foam.tri[:, 2]]
    ar, ga, gb, gc = tri_area_grad(a, b, c)
    cell = foam.fo[foam.tri_face]
    pc = P[cell]
    va = np.cross(b - pc, c - pc) / 6; vb = np.cross(c - pc, a - pc) / 6; vc = np.cross(a - pc, b - pc) / 6
    def scatter_local(g, vec, target_row=None):
        # d/dXc[vid[g]] = vec ; d/dL = outer(offs[g], vec)
        v = vid[g]
        if target_row is None:
            np.add.at(gF, (iX(v)[:, None] + np.arange(3)[None]), vec)
            gL = np.einsum("ti,tj->tij", offs[g], vec).reshape(-1, 9)
            gF[iL:iL + 9] += gL.sum(0)
        else:
            for k in range(3):
                rows.append(target_row); cols.append(iX(v) + k); vals.append(vec[:, k])
            gL = np.einsum("ti,tj->tij", offs[g], vec).reshape(-1, 9)
            for k in range(9):
                rows.append(target_row); cols.append(np.full(len(g), iL + k)); vals.append(gL[:, k])
    for col, gv in ((0, ga), (1, gb), (2, gc)):
        scatter_local(foam.tri[:, col], 0.5 * gv)       # each face counted from both sides
    F = 0.5 * ar.sum()
    # volume rows: cell c volume minus det(L)/n  (det gradient: d det/dL = det * L^{-T})
    dDet = np.linalg.det(L) * np.linalg.inv(L).T
    for col, gv in ((0, va), (1, vb), (2, vc)):
        scatter_local(foam.tri[:, col], gv, target_row=cell)
    for k in range(9):
        rows.append(np.arange(n)); cols.append(np.full(n, iL + k)); vals.append(np.full(n, -dDet.reshape(-1)[k] / n))
    # fix the period volume (S is scale invariant; without this row uniform scaling is feasible)
    for k in range(9):
        rows.append(np.array([n])); cols.append(np.array([iL + k])); vals.append(np.array([dDet.reshape(-1)[k]]))
    r0 = n + 1
    # planarity: n_f . (Xc_v + T L) - d_f = 0 for each incidence; normalisation |n_f|^2 = 1
    base = np.cumsum([0] + foam.nverts)
    ring_of = {}
    for ci, ctop in enumerate(topo):
        for lab, ring in ctop["faces"]:
            ring_of[(ci, lab)] = [base[ci] + r for r in ring]
    nrm_err = 0.0
    rr = r0
    for k, f in enumerate(faces):
        i, j, T = foam.fo[f], foam.fj[f], tuple(foam.ft[f].astype(int))
        g = np.array(ring_of[(i, (j, T))])
        Y = X[g]
        cen = Y.mean(0)
        nvec = np.linalg.svd(Y - cen)[2][2]
        d = nvec @ cen
        nrm_err = max(nrm_err, np.abs(Y @ nvec - d).max())
        for gi in g:
            v = vid[gi]
            for q in range(3):
                rows.append(np.array([rr])); cols.append(np.array([iX(v) + q])); vals.append(np.array([nvec[q]]))
            gl = np.outer(offs[gi], nvec).reshape(-1)
            for q in range(9):
                rows.append(np.array([rr])); cols.append(np.array([iL + q])); vals.append(np.array([gl[q]]))
            for q in range(3):
                rows.append(np.array([rr])); cols.append(np.array([iN + 3 * k + q])); vals.append(np.array([X[gi][q]]))
            rows.append(np.array([rr])); cols.append(np.array([iD + k])); vals.append(np.array([-1.0]))
            rr += 1
        for q in range(3):
            rows.append(np.array([rr])); cols.append(np.array([iN + 3 * k + q])); vals.append(np.array([2 * nvec[q]]))
        rr += 1
    J = coo_matrix((np.concatenate([np.atleast_1d(v) for v in vals]),
                    (np.concatenate([np.atleast_1d(v) for v in rows]),
                     np.concatenate([np.atleast_1d(v) for v in cols]))), shape=(rr, nvar)).tocsr()
    if "--debug" in sys.argv:
        def FV(z):
            Xc2 = z[:iL].reshape(-1, 3); L2 = z[iL:iL + 9].reshape(3, 3)
            Xl = Xc2[vid] + offs @ L2
            a2, b2, c2 = Xl[foam.tri[:, 0]], Xl[foam.tri[:, 1]], Xl[foam.tri[:, 2]]
            Fv = 0.25 * np.linalg.norm(np.cross(b2 - a2, c2 - a2), axis=1).sum()
            Vv = np.bincount(cell, np.einsum("ij,ij->i", a2 - pc, np.cross(b2 - pc, c2 - pc)) / 6, minlength=n)
            return Fv, Vv - np.linalg.det(L2) / n
        z0 = np.concatenate([Xc.ravel(), L.ravel()])
        Jd = J.toarray()
        for kk in list(range(0, iL, max(1, iL // 5))) + [iL, iL + 4, iL + 8]:
            e = np.zeros_like(z0); e[kk] = 1e-6
            Fp, Vp = FV(z0 + e); Fm, Vm = FV(z0 - e)
            print("var", kk, "dF fd %.6e an %.6e" % ((Fp - Fm) / 2e-6, gF[kk]), "dV maxdiff %.2e" % np.abs((Vp - Vm) / 2e-6 - Jd[:n, kk]).max())
        print("F", F, FV(z0)[0], "chk", chk)
    lam = np.linalg.lstsq(J.toarray().T, gF, rcond=None)[0]
    res = gF - J.T @ lam
    S = (2 * F / n) / (np.linalg.det(L) / n) ** (2 / 3)
    print("%s: S %.13f  vertices %d faces %d  max planarity err %.1e  ||r||/||gradF|| = %.3e  (max |r| %.2e)"
          % (R["name"] + "-" + ("-".join(R["opts"]) or "free"), S, nv, nf, nrm_err,
             np.linalg.norm(res) / np.linalg.norm(gF), np.abs(res).max()), flush=True)


if __name__ == "__main__":
    for f in [a for a in sys.argv[1:] if not a.startswith('--')]:
        kkt(f)
