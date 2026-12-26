"""Flat equal-volume foams as linearly stretched periodic power diagrams.

Family: sites p_i = s_i L (rows of L are lattice vectors), weights w_i, Euclidean
power diagram in lattice L, then the whole complex is mapped x -> x G.  Faces stay
planar, the volume ratios are preserved, so equal volume is imposed in the
reference frame by solving for w (Newton).  S = A / V^(2/3), A = 2F/n.

Written for this record (numpy/scipy only).
"""
import itertools
import numpy as np
from scipy.spatial import HalfspaceIntersection
from scipy.optimize import linprog, minimize

IMG = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=float)


# ---------------------------------------------------------------- full diagram
def power_cells(p, w, L, tol=1e-9):
    """Exact periodic power diagram via half-space intersection (27 images).
    Returns per cell: list of vertices (x, set of 3 (j,T) labels)."""
    n = len(p)
    T = IMG @ L
    cells = []
    for i in range(n):
        A, b, lab = [], [], []
        for j in range(n):
            for k, t in enumerate(T):
                if j == i and not IMG[k].any():
                    continue
                q = p[j] + t
                # pi_i(x) <= pi_j(x):  2(q-p_i).x <= |q|^2-|p_i|^2 - w_j + w_i
                A.append(2 * (q - p[i]))
                b.append(q @ q - p[i] @ p[i] - w[j] + w[i])
                lab.append((j, tuple(IMG[k].astype(int))))
        A = np.array(A); b = np.array(b)
        nr = np.linalg.norm(A, axis=1)
        # Chebyshev centre
        c = np.zeros(4); c[3] = -1
        res = linprog(c, A_ub=np.hstack([A, nr[:, None]]), b_ub=b,
                      bounds=[(None, None)] * 3 + [(0, None)], method="highs")
        if res.status != 0 or res.x[3] <= 1e-9:
            raise RuntimeError("empty cell %d" % i)
        x0 = res.x[:3]
        hs = HalfspaceIntersection(np.hstack([A, -b[:, None]]), x0)
        V = hs.intersections
        resid = (V @ A.T - b) / nr          # <= 0 inside, 0 on active planes
        verts = []
        for v, r in zip(V, resid):
            act = np.where(r > -tol * max(1.0, np.abs(L).max()))[0]
            verts.append((v, tuple(sorted(lab[a] for a in act))))
        # merge duplicates
        uniq = {}
        for v, a in verts:
            key = tuple(np.round(v, 7))
            uniq.setdefault(key, (v, a))
        cells.append(list(uniq.values()))
    return cells


def topology(p, w, L):
    """Fixed combinatorics: per cell, faces (j,T) with ordered vertex rings,
    every vertex labelled by its three other (j,T)."""
    cells = power_cells(p, w, L)
    topo = []
    for i, vs in enumerate(cells):
        for v, a in vs:
            if len(a) != 3:
                raise RuntimeError("non-simple vertex in cell %d: %d planes" % (i, len(a)))
        faces = {}
        for idx, (v, a) in enumerate(vs):
            for lab in a:
                faces.setdefault(lab, []).append(idx)
        flist = []
        for lab, idxs in faces.items():
            if len(idxs) < 3:
                raise RuntimeError("degenerate face")
            X = np.array([vs[k][0] for k in idxs])
            cen = X.mean(0)
            j, t = lab
            nrm = p[j] + np.array(t) @ L - p[i]
            nrm /= np.linalg.norm(nrm)
            e1 = X[0] - cen; e1 -= nrm * (e1 @ nrm); e1 /= np.linalg.norm(e1)
            e2 = np.cross(nrm, e1)
            ang = np.arctan2((X - cen) @ e2, (X - cen) @ e1)
            ring = [idxs[k] for k in np.argsort(ang)]   # CCW seen from outside
            flist.append((lab, ring))
        topo.append(dict(verts=[a for _, a in vs], faces=flist))
    return topo


# ---------------------------------------------------------------- fast evaluator
class Foam:
    def __init__(self, topo, n):
        self.n = n
        vi, vo, vt = [], [], []          # cell, other cells (3), translations (3,3)
        base = []
        for i, c in enumerate(topo):
            base.append(len(vi))
            for a in c["verts"]:
                vi.append(i)
                vo.append([x[0] for x in a])
                vt.append([x[1] for x in a])
        self.vi = np.array(vi); self.vo = np.array(vo); self.vt = np.array(vt, float)
        # faces: owner, neighbour j, T, ring (global vertex ids) -> triangles fan
        fo, fj, ft, tri, tri_face = [], [], [], [], []
        for i, c in enumerate(topo):
            for lab, ring in c["faces"]:
                f = len(fo)
                fo.append(i); fj.append(lab[0]); ft.append(lab[1])
                g = [base[i] + r for r in ring]
                for k in range(1, len(g) - 1):
                    tri.append((g[0], g[k], g[k + 1])); tri_face.append(f)
        self.fo = np.array(fo); self.fj = np.array(fj); self.ft = np.array(ft, float)
        self.tri = np.array(tri); self.tri_face = np.array(tri_face)
        self.nface = len(fo)
        self.nverts = [len(c["verts"]) for c in topo]
        self.nfaces = [len(c["faces"]) for c in topo]

    def vertices(self, p, w, L):
        pi = p[self.vi]                                     # (V,3)
        q = p[self.vo] + np.einsum("vkd,de->vke", self.vt, L)  # (V,3,3)
        A = 2 * (q - pi[:, None, :])
        b = (q ** 2).sum(-1) - w[self.vo] - (pi ** 2).sum(-1)[:, None] + w[self.vi][:, None]
        return np.linalg.solve(A, b[..., None])[..., 0]

    def measures(self, X, p, G=None):
        """face areas (in frame x->xG if G given) and cell volumes (reference)."""
        a, b, c = X[self.tri[:, 0]], X[self.tri[:, 1]], X[self.tri[:, 2]]
        cell = self.fo[self.tri_face]
        pc = p[cell]
        vol_t = np.einsum("ij,ij->i", a - pc, np.cross(b - pc, c - pc)) / 6.0
        vol = np.bincount(cell, vol_t, minlength=self.n)
        if G is not None:
            a, b, c = a @ G, b @ G, c @ G
        ar_t = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
        far = np.bincount(self.tri_face, ar_t, minlength=self.nface)
        return far, vol

    def solve_w(self, p, L, w0, tol=1e-15, maxit=30):
        n = self.n
        w = w0.copy()
        Vt = abs(np.linalg.det(L)) / n
        for it in range(maxit):
            X = self.vertices(p, w, L)
            far, vol = self.measures(X, p)
            err = vol - Vt
            if np.abs(err).max() < tol * Vt:
                return w, X, far, vol, it
            q = p[self.fj] + self.ft @ L
            d = np.linalg.norm(q - p[self.fo], axis=1)
            J = np.zeros((n, n))
            np.add.at(J, (self.fo, self.fo), far / (2 * d))
            np.add.at(J, (self.fo, self.fj), -far / (2 * d))
            dw = np.zeros(n)
            dw[1:] = np.linalg.lstsq(J[1:, 1:], -err[1:], rcond=None)[0]
            w = w + dw
        X = self.vertices(p, w, L)
        far, vol = self.measures(X, p)
        return w, X, far, vol, maxit

    def valid(self, X, p, w, L, tol=1e-9):
        """every assumed vertex must be a true vertex: its own cell's power is
        minimal over all sites and 27 images (up to tol)."""
        T = IMG @ L
        Q = (p[:, None, :] + T[None]).reshape(-1, 3)
        Wq = np.repeat(w, len(T))
        own = ((X - p[self.vi]) ** 2).sum(1) - w[self.vi]
        # chunked distance
        best = np.full(len(X), np.inf)
        for s in range(0, len(Q), 200):
            Qs = Q[s:s + 200]
            pw = ((X[:, None, :] - Qs[None]) ** 2).sum(-1) - Wq[s:s + 200][None]
            best = np.minimum(best, pw.min(1))
        return np.all(own - best < tol * max(1.0, np.abs(L).max() ** 2))


def S_value(far, n, L, G):
    F = far.sum() / 2.0
    V = abs(np.linalg.det(L @ G)) / n
    return (2 * F / n) / V ** (2.0 / 3.0)


# ---------------------------------------------------------------- parametrisation
def lower(v, fix00=True):
    M = np.zeros((3, 3))
    if fix00:
        M[0, 0] = 1.0
        M[1, 0], M[1, 1], M[2, 0], M[2, 1], M[2, 2] = v
    return M


class Problem:
    def __init__(self, s, L, stretch=True, move_sites=True):
        self.n = len(s)
        self.s0 = s.copy()
        sc = L[0, 0]
        self.L0 = L / sc
        p = s @ self.L0
        w = np.zeros(self.n)
        self.topo = topology(p, w, self.L0)
        self.foam = Foam(self.topo, self.n)
        self.stretch = stretch
        self.move = move_sites
        self.w = np.zeros(self.n)
        self.nfev = 0

    def unpack(self, x):
        k = 0
        s = self.s0.copy()
        if self.move:
            m = 3 * (self.n - 1)
            s[1:] = self.s0[1:] + x[:m].reshape(-1, 3); k = m
        lv = x[k:k + 5]; k += 5
        L = lower(lv)
        if self.stretch:
            G = lower(x[k:k + 5]); k += 5
        else:
            G = np.eye(3)
        return s, L, G

    def x0(self):
        L = self.L0
        v = [L[1, 0], L[1, 1], L[2, 0], L[2, 1], L[2, 2]]
        x = []
        if self.move:
            x += [0.0] * (3 * (self.n - 1))
        x += v
        if self.stretch:
            x += [0, 1, 0, 0, 1]
        return np.array(x, float)

    def evaluate(self, x, check=True):
        s, L, G = self.unpack(x)
        if np.linalg.det(L) <= 0 or np.linalg.det(G) <= 0:
            return np.inf, None
        p = s @ L
        try:
            w, X, far, vol, it = self.foam.solve_w(p, L, self.w)
        except np.linalg.LinAlgError:
            return np.inf, None
        Vt = np.linalg.det(L) / self.n
        if np.abs(vol - Vt).max() > 1e-12 * Vt or (vol <= 0).any():
            return np.inf, None
        if check and not self.foam.valid(X, p, w, L):
            return np.inf, None
        self.w = w
        self.nfev += 1
        if self.stretch:
            far, _ = self.foam.measures(X, p, G)
        return S_value(far, self.n, L, G), dict(s=s, L=L, G=G, p=p, w=w, X=X, far=far, vol=vol)

    def f(self, x):
        return self.evaluate(x)[0]

    def grad(self, x, h=1e-6):
        g = np.zeros_like(x)
        w_save = self.w.copy()
        for k in range(len(x)):
            e = np.zeros_like(x); e[k] = h
            self.w = w_save.copy(); fp = self.evaluate(x + e, check=False)[0]
            self.w = w_save.copy(); fm = self.evaluate(x - e, check=False)[0]
            g[k] = (fp - fm) / (2 * h)
        self.w = w_save
        return g

    def optimise(self, maxiter=400, gtol=1e-9, log=None):
        x = self.x0()
        f0 = self.f(x)
        if log: log("start S = %.13f" % f0)
        res = minimize(self.f, x, jac=self.grad, method="BFGS",
                       options=dict(maxiter=maxiter, gtol=gtol))
        return res, f0
