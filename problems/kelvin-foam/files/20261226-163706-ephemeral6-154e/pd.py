"""Equal-volume periodic power diagrams, minimised over all site positions and
the lattice (no symmetry imposed).  Own implementation (numpy/scipy).

S = A / V^(2/3), A = (sum of all cell surface areas)/n = 2F/n, V = det(L)/n.
"""
import itertools, json, sys
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import linprog, minimize

IMGS = np.array([t for t in itertools.product((-1, 0, 1), repeat=3)], float)


def cells(L, P, w):
    """L rows = lattice vectors, P cartesian sites (n,3), w weights.
    Returns per cell: volume, area, dict face->(area, dist) keyed by (j, image)."""
    n = len(P)
    T = IMGS @ L
    out = []
    for i in range(n):
        hs, lab = [], []
        for j in range(n):
            for k, t in enumerate(T):
                if j == i and not IMGS[k].any():
                    continue
                q = P[j] + t
                a = 2 * (q - P[i])
                b = q @ q - P[i] @ P[i] + w[i] - w[j]
                hs.append(np.r_[a, -b]); lab.append((j, k))
        hs = np.array(hs)
        A, b = hs[:, :3], -hs[:, 3]
        nrm = np.linalg.norm(A, axis=1)
        # Chebyshev centre (robust interior point)
        res = linprog([0, 0, 0, -1], A_ub=np.c_[A, nrm], b_ub=b,
                      bounds=[(None, None)] * 3 + [(0, None)], method='highs')
        if res.status != 0 or res.x[3] < 1e-9:
            return None
        x0 = res.x[:3]
        X = HalfspaceIntersection(hs, x0).intersections
        hull = ConvexHull(X)
        faces = {}
        area = 0.0
        for k in range(len(hs)):
            on = np.abs(X @ A[k] - b[k]) < 1e-9 * max(1.0, abs(b[k])) + 1e-9
            if on.sum() < 3:
                continue
            Q = X[on]
            # deduplicate
            U = []
            for p in Q:
                if not any(np.linalg.norm(p - u) < 1e-8 for u in U):
                    U.append(p)
            U = np.array(U)
            if len(U) < 3:
                continue
            c = U.mean(0)
            nn = A[k] / nrm[k]
            e1 = (U[0] - c); e1 /= np.linalg.norm(e1)
            e2 = np.cross(nn, e1)
            ang = np.arctan2((U - c) @ e2, (U - c) @ e1)
            V = U[np.argsort(ang)]
            ar = 0.5 * np.linalg.norm(sum(np.cross(V[m], V[(m + 1) % len(V)]) for m in range(len(V))))
            if ar < 1e-12:
                continue
            faces[lab[k]] = (ar, nrm[k] / 2, len(V), V)
            area += ar
        out.append(dict(vol=hull.volume, area=area, faces=faces))
    return out


def solve_weights(L, P, w0=None, tol=1e-14, maxit=40):
    n = len(P)
    V = abs(np.linalg.det(L)) / n
    w = np.zeros(n) if w0 is None else w0.copy()
    for it in range(maxit):
        cs = cells(L, P, w)
        if cs is None:
            return None, None
        vol = np.array([c['vol'] for c in cs])
        g = vol - V
        if np.abs(g).max() < tol * V:
            return w, cs
        J = np.zeros((n, n))
        for i, c in enumerate(cs):
            for (j, k), (ar, dist, *_) in c["faces"].items():
                J[i, j] -= ar / (2 * dist)
                J[i, i] += ar / (2 * dist)
        # fix w[0] = 0 (common constant)
        dw = np.zeros(n)
        dw[1:] = np.linalg.lstsq(J[:, 1:], -g, rcond=None)[0]
        step = 1.0
        w = w + step * dw
    cs = cells(L, P, w)
    vol = np.array([c['vol'] for c in cs])
    if np.abs(vol - V).max() > 1e-10 * V:
        return None, None
    return w, cs


def S_of(L, cs):
    n = len(cs)
    V = abs(np.linalg.det(L)) / n
    A = sum(c['area'] for c in cs) / n
    return A / V ** (2 / 3)


def S_mapped(L, cs, M):
    """S of the complex after the linear map x -> x M (row vectors)."""
    n = len(cs)
    V = abs(np.linalg.det(L) * np.linalg.det(M)) / n
    A = 0.0
    for c in cs:
        for f in c['faces'].values():
            P = f[3] @ M
            A += 0.5 * np.linalg.norm(sum(np.cross(P[m], P[(m + 1) % len(P)]) for m in range(len(P))))
    return A / n / V ** (2 / 3)


def signature(cs):
    return sorted(tuple(sorted(np.unique([f[2] for f in c['faces'].values()], return_counts=True)[1].tolist()))
                  + (len(c['faces']),) for c in cs)


class Problem:
    """x = [fractional sites of cells 1..n-1 (cell 0 fixed), lattice L10, L11, L20, L21, L22]
    with L00 = 1 fixed (S is scale invariant)."""

    def __init__(self, L, F):
        self.n = len(F)
        self.F0 = F[0].copy()
        self.wcache = None
        self.x0 = np.r_[F[1:].ravel(), L[1, 0] / L[0, 0], L[1, 1] / L[0, 0],
                        L[2, 0] / L[0, 0], L[2, 1] / L[0, 0], L[2, 2] / L[0, 0]]
        self.nfaces = None

    def unpack(self, x):
        F = np.vstack([self.F0, x[:3 * (self.n - 1)].reshape(-1, 3)])
        l = x[3 * (self.n - 1):]
        L = np.array([[1, 0, 0], [l[0], l[1], 0], [l[2], l[3], l[4]]], float)
        return L, F

    def S(self, x):
        L, F = self.unpack(x)
        w, cs = solve_weights(L, F @ L, self.wcache)
        if w is None:
            return 1e3
        self.wcache = w
        if self.nfaces is not None and sum(len(c['faces']) for c in cs) != self.nfaces:
            return 1e3  # topology changed; reject
        return S_of(L, cs)


def from_flat_json(fn):
    d = json.load(open(fn))
    return d


if __name__ == '__main__':
    pass
