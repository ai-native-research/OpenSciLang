"""Second-order (reduced Hessian) test of flat periodic equal-volume foams
in the FULL flat class with fixed combinatorics.

Input: a JSON with lattice_ref (rows), G, frac_sites, weights (power diagram
|x-p|^2 - w in reference frame, then x -> x @ G).  The JSON is read as data only.

Variables: all vertex positions X_v (one per periodic class), the lattice L
(3 rows, 9 numbers) and for each membrane a plane (n_f, d_f).
Constraints: n_f.(X_v + k L) - d_f = 0 for every vertex of face f,
|n_f|^2 = 1, V_i = det(L)/n for every cell, det(L) = n (scale fixed so V = 1).
Objective: F = sum of face areas (each membrane once).  S = 2F/n.

Usage: python foamhess.py file.json [more.json ...]
"""
import json
import sys
import itertools
import numpy as np
from scipy.spatial import HalfspaceIntersection
from scipy.optimize import linprog

SHIFTS = np.array(list(itertools.product(range(-2, 3), repeat=3)))


def canon(label):
    """label: tuple of (cell, (t0,t1,t2)).  Canonical under integer translation."""
    cmin = min(c for c, _ in label)
    best = None
    for c, t in label:
        if c != cmin:
            continue
        T = tuple(-x for x in t)
        lab = tuple(sorted((cc, tuple(a + b for a, b in zip(tt, T))) for cc, tt in label))
        if best is None or lab < best[0]:
            best = (lab, T)
    return best  # (canonical label, T)


def build(data):
    Lr = np.array(data["lattice_ref"], float)
    G = np.array(data["G"], float)
    s = np.array(data["frac_sites"], float)
    w = np.array(data["weights"], float)
    n = len(s)
    p = s @ Lr
    verts = {}   # canonical label -> (index, position in ref frame)
    vpos = []
    cell_faces = []  # per cell: dict (j,t) -> list of (v, k)
    for i in range(n):
        A, b, lab = [], [], []
        for j in range(n):
            for t in SHIFTS:
                if j == i and not t.any():
                    continue
                q = p[j] + t @ Lr
                A.append(2 * (q - p[i]))
                b.append(-(q @ q - p[i] @ p[i] + w[i] - w[j]))
                lab.append((j, tuple(int(x) for x in t)))
        A = np.array(A); b = np.array(b)
        # Chebyshev centre
        nrm = np.linalg.norm(A, axis=1)
        res = linprog(np.r_[np.zeros(3), -1], A_ub=np.c_[A, nrm], b_ub=-b,
                      bounds=[(None, None)] * 3 + [(0, None)], method="highs")
        c0 = res.x[:3]
        hs = HalfspaceIntersection(np.c_[A, b], c0)
        pts = hs.intersections
        uniq = []
        for x in pts:
            if not any(np.linalg.norm(x - u) < 1e-7 for u in uniq):
                uniq.append(x)
        faces = {}
        for x in uniq:
            r = (A @ x + b) / nrm
            act = np.where(np.abs(r) < 1e-7)[0]
            if len(act) != 3:
                raise RuntimeError(f"cell {i}: vertex with {len(act)} active planes")
            label = tuple([(i, (0, 0, 0))] + [lab[a] for a in act])
            cl, T = canon(label)
            if cl not in verts:
                verts[cl] = len(vpos)
                vpos.append(x + np.array(T) @ Lr)
            v = verts[cl]
            k = tuple(-np.array(T))
            for a in act:
                faces.setdefault(lab[a], []).append((v, k, x))
        cell_faces.append(faces)
    vpos = np.array(vpos)
    # faces, each once; order vertices counter-clockwise seen from outside of owner
    flist = []
    seen = set()
    for i in range(n):
        for (j, t), vl in cell_faces[i].items():
            key = (i, j, t)
            mkey = (j, i, tuple(-x for x in t))
            if mkey in seen:
                continue
            seen.add(key)
            q = p[j] + np.array(t) @ Lr
            nv = (q - p[i]); nv /= np.linalg.norm(nv)
            P = np.array([x for _, _, x in vl])
            c = P.mean(0)
            e1 = P[0] - c; e1 -= nv * (nv @ e1); e1 /= np.linalg.norm(e1)
            e2 = np.cross(nv, e1)
            ang = np.arctan2((P - c) @ e2, (P - c) @ e1)
            order = np.argsort(ang)
            flist.append(dict(i=i, j=j, t=np.array(t), vk=[(vl[o][0], np.array(vl[o][1])) for o in order]))
    # map by G and normalise volume per cell to 1
    L = Lr @ G
    X = vpos @ G
    sc = (abs(np.linalg.det(L)) / n) ** (-1.0 / 3)
    return dict(n=n, L=L * sc, X=X * sc, faces=flist, nv=len(vpos))


class Foam:
    def __init__(self, geo):
        self.n = geo["n"]; self.faces = geo["faces"]; self.nv = geo["nv"]
        self.nf = len(self.faces)
        self.NX = 3 * self.nv
        self.iL = self.NX
        self.iP = self.NX + 9
        self.N = self.iP + 4 * self.nf
        x = np.zeros(self.N)
        x[:self.NX] = geo["X"].ravel(); x[self.iL:self.iL + 9] = geo["L"].ravel()
        self.x0 = x
        for f, fc in enumerate(self.faces):
            P = self.face_pts(x, fc)
            a = self.vec_area(P)
            nn = a / np.linalg.norm(a)
            x[self.iP + 4 * f:self.iP + 4 * f + 3] = nn
            x[self.iP + 4 * f + 3] = nn @ P.mean(0)
        # local index maps: P_a = X_v + k.L  -> linear map M (3m x N) per face
        self.maps = []
        for fc in self.faces:
            m = len(fc["vk"])
            rows = []
            for a, (v, k) in enumerate(fc["vk"]):
                for c in range(3):
                    r = {3 * v + c: 1.0}
                    for rr in range(3):
                        if k[rr]:
                            r[self.iL + 3 * rr + c] = r.get(self.iL + 3 * rr + c, 0) + float(k[rr])
                    rows.append(r)
            idx = sorted(set(q for r in rows for q in r))
            pos = {q: z for z, q in enumerate(idx)}
            M = np.zeros((3 * m, len(idx)))
            for z, r in enumerate(rows):
                for q, val in r.items():
                    M[z, pos[q]] = val
            self.maps.append((np.array(idx), M))
        self.ncon = sum(len(fc["vk"]) for fc in self.faces) + self.nf + self.n + 1

    def Lmat(self, x):
        return x[self.iL:self.iL + 9].reshape(3, 3)

    def face_pts(self, x, fc):
        X = x[:self.NX].reshape(-1, 3); L = self.Lmat(x)
        return np.array([X[v] + k @ L for v, k in fc["vk"]])

    @staticmethod
    def vec_area(P):
        return 0.5 * np.cross(P, np.roll(P, -1, 0)).sum(0)

    # ---- local functions of flattened P (3m) ----
    @staticmethod
    def area_g(Pf):
        P = Pf.reshape(-1, 3)
        a = 0.5 * np.cross(P, np.roll(P, -1, 0)).sum(0)
        ah = a / np.linalg.norm(a)
        g = 0.5 * np.cross(np.roll(P, -1, 0) - np.roll(P, 1, 0), ah)
        return np.linalg.norm(a), g.ravel()

    @staticmethod
    def vol_g(Pf):
        """sum_a det(c, P_a, P_{a+1})/6, c = mean; returns value and gradient."""
        P = Pf.reshape(-1, 3); m = len(P)
        c = P.mean(0); Pn = np.roll(P, -1, 0); Pp = np.roll(P, 1, 0)
        cr = np.cross(P, Pn)
        val = (cr @ c).sum() / 6
        g = (np.cross(Pn, c) + np.cross(c, Pp) + cr.sum(0) / m) / 6
        return val, g.ravel()

    @staticmethod
    def local_hess(fun, Pf, h):
        m = len(Pf); H = np.zeros((m, m))
        for a in range(m):
            e = np.zeros(m); e[a] = h
            H[:, a] = (fun(Pf + e)[1] - fun(Pf - e)[1]) / (2 * h)
        return 0.5 * (H + H.T)

    def shifted(self, P, t, L):
        return P - t @ L

    # ---- global ----
    def F(self, x):
        return sum(self.area_g(self.face_pts(x, fc).ravel())[0] for fc in self.faces)

    def gradF(self, x):
        g = np.zeros(self.N)
        for fc, (idx, M) in zip(self.faces, self.maps):
            _, gl = self.area_g(self.face_pts(x, fc).ravel())
            g[idx] += M.T @ gl
        return g

    def hessF(self, x, h=1e-5):
        H = np.zeros((self.N, self.N))
        for fc, (idx, M) in zip(self.faces, self.maps):
            Hl = self.local_hess(self.area_g, self.face_pts(x, fc).ravel(), h)
            H[np.ix_(idx, idx)] += M.T @ Hl @ M
        return H

    def vol_terms(self, x):
        """for each face: (cell, sign, translation t) contributions."""
        L = self.Lmat(x)
        out = []
        for fc in self.faces:
            P = self.face_pts(x, fc)
            out.append((fc["i"], +1, P.ravel()))
            Q = (P - fc["t"] @ L)[::-1]
            out.append((fc["j"], +1, Q.ravel()))
        return out

    def volumes(self, x):
        V = np.zeros(self.n)
        L = self.Lmat(x)
        for fc in self.faces:
            P = self.face_pts(x, fc)
            V[fc["i"]] += self.vol_g(P.ravel())[0]
            V[fc["j"]] += self.vol_g((P - fc["t"] @ L)[::-1].ravel())[0]
        return V

    def _vol_jac_hess(self, x, lam=None, h=1e-5):
        """Jacobian rows of V_i (n x N); if lam given, also sum_i lam_i Hess V_i."""
        J = np.zeros((self.n, self.N))
        H = np.zeros((self.N, self.N)) if lam is not None else None
        L = self.Lmat(x)
        for fc, (idx, M) in zip(self.faces, self.maps):
            m = len(fc["vk"])
            t = fc["t"]
            P = self.face_pts(x, fc).ravel()
            # owner side
            _, g = self.vol_g(P)
            J[fc["i"], idx] += M.T @ g
            # neighbour side: Q = reverse(P - t L); Q is linear in (P, L)
            def qfun(z, P=P, t=t, m=m):
                Pz = z[:3 * m].reshape(-1, 3); Lz = z[3 * m:].reshape(3, 3)
                val, gQ = self.vol_g((Pz - t @ Lz)[::-1].ravel())
                gP = gQ.reshape(-1, 3)[::-1]
                gL = -np.outer(t, gP.sum(0))
                return val, np.r_[gP.ravel(), gL.ravel()]
            z0 = np.r_[P, L.ravel()]
            _, gq = qfun(z0)
            # chain: z = (P, L); P = M y, L = x[iL:iL+9]
            idx2 = np.unique(np.r_[idx, np.arange(self.iL, self.iL + 9)])
            pos = {q: a for a, q in enumerate(idx2)}
            Mz = np.zeros((3 * m + 9, len(idx2)))
            for a, q in enumerate(idx):
                Mz[:3 * m, pos[q]] += M[:, a]
            for r in range(9):
                Mz[3 * m + r, pos[self.iL + r]] = 1.0
            J[fc["j"], idx2] += Mz.T @ gq
            if H is not None:
                Ho = self.local_hess(self.vol_g, P, h)
                H[np.ix_(idx, idx)] += lam[fc["i"]] * (M.T @ Ho @ M)
                Hq = self.local_hess(qfun, z0, h)
                H[np.ix_(idx2, idx2)] += lam[fc["j"]] * (Mz.T @ Hq @ Mz)
        return J, H

    def cons(self, x):
        X = x[:self.NX].reshape(-1, 3); L = self.Lmat(x)
        c = []
        for f, fc in enumerate(self.faces):
            nn = x[self.iP + 4 * f:self.iP + 4 * f + 3]; d = x[self.iP + 4 * f + 3]
            for v, k in fc["vk"]:
                c.append(nn @ (X[v] + k @ L) - d)
        for f in range(self.nf):
            nn = x[self.iP + 4 * f:self.iP + 4 * f + 3]
            c.append(nn @ nn - 1)
        detL = np.linalg.det(L)
        c.extend(self.volumes(x) - detL / self.n)
        c.append(detL - self.n)
        return np.array(c)

    def jac(self, x):
        X = x[:self.NX].reshape(-1, 3); L = self.Lmat(x)
        J = np.zeros((self.ncon, self.N)); r = 0
        for f, fc in enumerate(self.faces):
            o = self.iP + 4 * f
            nn = x[o:o + 3]
            for v, k in fc["vk"]:
                P = X[v] + k @ L
                J[r, o:o + 3] = P; J[r, o + 3] = -1
                J[r, 3 * v:3 * v + 3] += nn
                for rr in range(3):
                    J[r, self.iL + 3 * rr:self.iL + 3 * rr + 3] += k[rr] * nn
                r += 1
        for f in range(self.nf):
            o = self.iP + 4 * f
            J[r, o:o + 3] = 2 * x[o:o + 3]; r += 1
        cof = np.linalg.det(L) * np.linalg.inv(L).T
        Jv, _ = self._vol_jac_hess(x)
        J[r:r + self.n] = Jv
        J[r:r + self.n, self.iL:self.iL + 9] -= cof.ravel() / self.n
        r += self.n
        J[r, self.iL:self.iL + 9] = cof.ravel()
        return J

    def lag_hess(self, x, lam, h=1e-5, with_cons=True):
        W = self.hessF(x, h)
        if not with_cons:
            return W
        X = x[:self.NX].reshape(-1, 3); r = 0
        C = np.zeros((self.N, self.N))
        for f, fc in enumerate(self.faces):
            o = self.iP + 4 * f
            for v, k in fc["vk"]:
                l = lam[r]
                for c in range(3):
                    C[o + c, 3 * v + c] += l; C[3 * v + c, o + c] += l
                    for rr in range(3):
                        if k[rr]:
                            q = self.iL + 3 * rr + c
                            C[o + c, q] += l * k[rr]; C[q, o + c] += l * k[rr]
                r += 1
        for f in range(self.nf):
            o = self.iP + 4 * f
            for c in range(3):
                C[o + c, o + c] += 2 * lam[r]
            r += 1
        lv = lam[r:r + self.n]; ld = lam[r + self.n]
        _, Hv = self._vol_jac_hess(x, lv, h)
        C += Hv
        # det(L) Hessian (quadratic in L -> central difference of cofactor is exact)
        Lx = self.Lmat(x)
        Hd = np.zeros((9, 9))
        for a in range(9):
            e = np.zeros(9); e[a] = 1e-4
            Lp = Lx + e.reshape(3, 3); Lm = Lx - e.reshape(3, 3)
            cp = (np.linalg.det(Lp) * np.linalg.inv(Lp).T).ravel()
            cm = (np.linalg.det(Lm) * np.linalg.inv(Lm).T).ravel()
            Hd[:, a] = (cp - cm) / 2e-4
        Hd = 0.5 * (Hd + Hd.T)
        coef = ld - lv.sum() / self.n
        C[self.iL:self.iL + 9, self.iL:self.iL + 9] += coef * Hd
        return W - C

    def gauge(self, x):
        X = x[:self.NX].reshape(-1, 3); L = self.Lmat(x)
        B = []
        for a in range(3):
            g = np.zeros(self.N); e = np.eye(3)[a]
            g[:self.NX] = np.tile(e, self.nv)
            for f in range(self.nf):
                g[self.iP + 4 * f + 3] = x[self.iP + 4 * f:self.iP + 4 * f + 3] @ e
            B.append(g)
        for a in range(3):
            om = np.eye(3)[a]; g = np.zeros(self.N)
            g[:self.NX] = np.cross(om, X).ravel()
            g[self.iL:self.iL + 9] = np.cross(om, L).ravel()
            for f in range(self.nf):
                o = self.iP + 4 * f
                g[o:o + 3] = np.cross(om, x[o:o + 3])
            B.append(g)
        return np.array(B)

    def project(self, x, tol=1e-13, it=30):
        for _ in range(it):
            c = self.cons(x)
            if np.abs(c).max() < tol:
                return x, True
            J = self.jac(x)
            # relative cutoff 1e-9 (same as the rank threshold): off the manifold
            # the redundant rows of J acquire tiny singular values that must not
            # be inverted (the default cutoff caused spurious O(1e-4) jumps).
            x = x - np.linalg.lstsq(J, c, rcond=1e-9)[0]
        return x, np.abs(self.cons(x)).max() < 1e-11


def analyse(path, polish=0, seed=1):
    data = json.load(open(path, encoding="utf-8"))
    geo = build(data)
    fm = Foam(geo)
    x = fm.x0
    out = {"name": data.get("name", path), "n": fm.n, "faces": fm.nf, "vertices": fm.nv,
           "vars": fm.N, "cons": fm.ncon}
    c = fm.cons(x)
    out["max_constraint"] = float(np.abs(c).max())
    out["S"] = 2 * fm.F(x) / fm.n
    out["S_json"] = data.get("S")
    J = fm.jac(x)
    g = fm.gradF(x)
    lam = np.linalg.lstsq(J.T, g, rcond=None)[0]
    out["kkt_rel"] = float(np.linalg.norm(g - J.T @ lam) / np.linalg.norm(g))
    for _ in range(polish):  # SQP Newton steps on the KKT system (min-norm)
        W = fm.lag_hess(x, lam)
        K = np.block([[W, J.T], [J, np.zeros((fm.ncon, fm.ncon))]])
        rhs = -np.r_[g - J.T @ lam, c]
        sol = np.linalg.lstsq(K, rhs, rcond=None)[0]
        x = x + sol[:fm.N]
        x, ok = fm.project(x)
        c = fm.cons(x); J = fm.jac(x); g = fm.gradF(x)
        lam = np.linalg.lstsq(J.T, g, rcond=None)[0]
    if polish:
        out["S_polished"] = 2 * fm.F(x) / fm.n
        out["kkt_rel_polished"] = float(np.linalg.norm(g - J.T @ lam) / np.linalg.norm(g))
        out["max_constraint_polished"] = float(np.abs(c).max())
    U, sv, Vt = np.linalg.svd(J)
    tol = 1e-9 * sv[0]
    rank = int((sv > tol).sum())
    out["rank"] = rank
    out["sv_gap"] = [float(sv[rank - 1]), float(sv[rank]) if rank < len(sv) else 0.0]
    Z = Vt[rank:].T  # null space of J (tangent space)
    # gauge removal
    B = fm.gauge(x)
    out["gauge_in_tangent"] = float(np.linalg.norm(J @ B.T) / np.linalg.norm(B))
    Bz = Z.T @ B.T
    Qb, _ = np.linalg.qr(Bz)
    P = np.eye(Z.shape[1]) - Qb @ Qb.T
    Ue, se, _ = np.linalg.svd(P)
    Zr = Z @ Ue[:, :Z.shape[1] - 6]
    out["tangent_dim"] = Z.shape[1]
    out["dof_mod_gauge"] = Zr.shape[1]
    W = fm.lag_hess(x, lam)
    Hr = Zr.T @ W @ Zr; Hr = 0.5 * (Hr + Hr.T)
    ev, evec = np.linalg.eigh(Hr)
    out["eig_min"] = [float(e) for e in ev[:5]]
    out["eig_max"] = float(ev[-1])
    out["n_neg"] = int((ev < -1e-7).sum())
    out["n_small"] = int((np.abs(ev) <= 1e-7).sum())
    # gauge block check: Z^T W Z on gauge directions should be ~0
    Bg = Z @ Qb
    out["gauge_rayleigh_max"] = float(np.abs(np.linalg.eigvalsh(Bg.T @ W @ Bg)).max())
    # multiplier non-uniqueness check
    rng = np.random.default_rng(seed)
    NT = U[:, rank:]
    if NT.shape[1]:
        lam2 = lam + NT @ rng.normal(size=NT.shape[1]) * np.linalg.norm(lam)
        W2 = fm.lag_hess(x, lam2)
        ev2 = np.linalg.eigvalsh(0.5 * (Zr.T @ W2 @ Zr + (Zr.T @ W2 @ Zr).T))
        out["lam_nullity"] = int(NT.shape[1])
        out["eig_min_lam2"] = float(ev2[0])
        out["eig_shift_lam2"] = float(np.abs(ev2 - ev).max())
    else:
        out["lam_nullity"] = 0
    # finite-difference step check
    W3 = fm.lag_hess(x, lam, h=3e-5)
    ev3 = np.linalg.eigvalsh(0.5 * (Zr.T @ W3 @ Zr + (Zr.T @ W3 @ Zr).T))
    out["eig_shift_h"] = float(np.abs(ev3 - ev).max())
    # negative control: without constraint curvature
    W0 = fm.lag_hess(x, lam, with_cons=False)
    ev0 = np.linalg.eigvalsh(0.5 * (Zr.T @ W0 @ Zr + (Zr.T @ W0 @ Zr).T))
    out["no_curv_eig_min"] = float(ev0[0])
    out["no_curv_n_neg"] = int((ev0 < -1e-7).sum())
    # feasible-curve check along the softest direction and 4 random tangent directions
    F0 = fm.F(x)
    curves = []
    dirs = [Zr @ evec[:, 0]] + [Zr @ v for v in rng.normal(size=(4, Zr.shape[1]))]
    for d in dirs:
        d = d / np.linalg.norm(d)
        mu = float(d @ W @ d)
        row = {"rayleigh": mu, "ratio": []}
        for tt in (2e-3, 1e-3):
            xs, ok = fm.project(x + tt * d)
            dF = fm.F(xs) - F0
            row["ratio"].append(float(dF / (0.5 * mu * tt * tt)) if ok else None)
            row.setdefault("dF", []).append(float(dF))
        curves.append(row)
    out["curves"] = curves
    return out


if __name__ == "__main__":
    polish = 0
    args = []
    for a in sys.argv[1:]:
        if a.startswith("polish="):
            polish = int(a.split("=")[1])
        else:
            args.append(a)
    for pth in args:
        r = analyse(pth, polish)
        print(json.dumps(r, ensure_ascii=False))
        sys.stdout.flush()
