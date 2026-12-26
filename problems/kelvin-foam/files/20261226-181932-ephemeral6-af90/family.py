"""Tangent-space comparison: stretched power diagrams vs the full flat class.

At the given point, compare
  T_flat  = tangent space of the flat class (planarity, |n|=1, det L fixed),
            WITHOUT the equal-volume constraints, modulo the 6 rigid motions;
  T_fam   = image of the derivative of (sites, weights, L_ref, G) ->
            (vertices, lattice, planes) of the stretched power diagram,
            with det L fixed, modulo rigid motions.
If dim T_fam = dim T_flat, the stretched power diagrams fill a neighbourhood
of the point in the flat class (same combinatorics) to first order.
Also reports the same with the equal-volume constraints added to both.
Usage: python family.py [fixG] file.json [...]
(fixG: negative control, G frozen at its value)
"""
import sys
import json
import numpy as np
import foamhess as fh


def rank(M, rel=1e-8):
    s = np.linalg.svd(M, compute_uv=False)
    return int((s > rel * s[0]).sum()), s


def param_to_x(fm, geo_lab, prm, n):
    p = prm[:3 * n].reshape(n, 3); w = prm[3 * n:4 * n]
    Lr = prm[4 * n:4 * n + 9].reshape(3, 3); G = prm[4 * n + 9:4 * n + 18].reshape(3, 3)
    x = np.zeros(fm.N)
    X = np.zeros((fm.nv, 3))
    for v, lab in enumerate(geo_lab):
        q = np.array([p[c] + np.array(t) @ Lr for c, t in lab]); ww = np.array([w[c] for c, _ in lab])
        A = 2 * (q[1:] - q[0]); b = (q[1:] ** 2).sum(1) - q[0] @ q[0] - ww[1:] + ww[0]
        X[v] = np.linalg.solve(A, b)
    x[:fm.NX] = (X @ G).ravel()
    x[fm.iL:fm.iL + 9] = (Lr @ G).ravel()
    Gi = np.linalg.inv(G)
    for f, fc in enumerate(fm.faces):
        q = p[fc["j"]] + fc["t"] @ Lr
        a = 2 * (q - p[fc["i"]]); rhs = q @ q - p[fc["i"]] @ p[fc["i"]] - w[fc["j"]] + w[fc["i"]]
        nn = Gi @ a  # plane a.x = rhs with x = y G^-1  ->  (G^-1 a).y = rhs
        s = np.linalg.norm(nn)
        x[fm.iP + 4 * f:fm.iP + 4 * f + 3] = nn / s
        x[fm.iP + 4 * f + 3] = rhs / s
    return x


def main(path):
    data = json.load(open(path, encoding="utf-8"))
    geo = fh.build(data)
    fm = fh.Foam(geo)
    n = fm.n
    # vertex labels in the build order: rebuild them (same canonical labels as build())
    labs = vertex_labels(data)
    Lr = np.array(data["lattice_ref"]); G = np.array(data["G"])
    sc = (abs(np.linalg.det(Lr @ G)) / n) ** (-1 / 3)
    p = np.array(data["frac_sites"]) @ Lr
    prm0 = np.r_[(p * sc).ravel(), np.array(data["weights"]) * sc * sc, (Lr * sc).ravel(), G.ravel()]
    x0 = param_to_x(fm, labs, prm0, n)
    err = np.abs(x0 - fm.x0).max()
    # derivative of the family map
    h = 1e-6
    D = np.zeros((fm.N, len(prm0)))
    for a in range(len(prm0)):
        e = np.zeros(len(prm0)); e[a] = h
        D[:, a] = (param_to_x(fm, labs, prm0 + e, n) - param_to_x(fm, labs, prm0 - e, n)) / (2 * h)
    J = fm.jac(fm.x0)
    npl = sum(len(fc["vk"]) for fc in fm.faces) + fm.nf
    rows_novol = np.r_[np.arange(npl), fm.ncon - 1]
    Jn = J[rows_novol]
    B = fm.gauge(fm.x0)
    out = {"name": data.get("name"), "n": n, "family_reproduces_x0": float(err),
           "family_violates_planarity": float(np.abs(J[:npl] @ D).max() / np.abs(D).max())}
    # flat class without volume constraints, but with det fixed
    r_fl, _ = rank(Jn, 1e-9)
    out["flat_noVol_dim_mod_gauge"] = fm.N - r_fl - 6
    # family with det fixed: restrict D to null of the det row
    if FIXG:  # negative control: freeze G, i.e. ordinary power diagrams mapped by a fixed G
        D = D[:, :4 * n + 9]
        out["fixG"] = True
    dd = J[fm.ncon - 1] @ D
    Q = np.linalg.svd(dd[None, :])[2][1:].T  # parameter directions keeping det
    Dd = D @ Q
    r_fam, s = rank(np.c_[Dd, B.T], 1e-8)
    out["family_noVol_dim_mod_gauge"] = r_fam - 6
    # with equal volumes on both sides
    r_flv, _ = rank(J, 1e-9)
    out["flat_eqVol_dim_mod_gauge"] = fm.N - r_flv - 6
    Jv = J[npl:npl + n] @ Dd
    Q2 = np.linalg.svd(Jv)[2]
    rv = rank(Jv, 1e-9)[0]
    Dv = Dd @ Q2[rv:].T
    r_famv, s2 = rank(np.c_[Dv, B.T], 1e-8)
    out["family_eqVol_dim_mod_gauge"] = r_famv - 6
    # gap in singular values used for the family rank
    out["family_sv_around_rank"] = [float(s2[r_famv - 1] / s2[0]), float(s2[r_famv] / s2[0]) if r_famv < len(s2) else 0.0]
    print(json.dumps(out))


def vertex_labels(data):
    """Repeat the vertex discovery of fh.build and return canonical labels by index."""
    import itertools
    from scipy.spatial import HalfspaceIntersection
    from scipy.optimize import linprog
    Lr = np.array(data["lattice_ref"], float)
    s = np.array(data["frac_sites"], float); w = np.array(data["weights"], float)
    n = len(s); p = s @ Lr
    verts = {}
    labs = []
    for i in range(n):
        A, b, lab = [], [], []
        for j in range(n):
            for t in fh.SHIFTS:
                if j == i and not t.any():
                    continue
                q = p[j] + t @ Lr
                A.append(2 * (q - p[i])); b.append(-(q @ q - p[i] @ p[i] + w[i] - w[j]))
                lab.append((j, tuple(int(x) for x in t)))
        A = np.array(A); b = np.array(b); nrm = np.linalg.norm(A, axis=1)
        res = linprog(np.r_[np.zeros(3), -1], A_ub=np.c_[A, nrm], b_ub=-b,
                      bounds=[(None, None)] * 3 + [(0, None)], method="highs")
        hs = HalfspaceIntersection(np.c_[A, b], res.x[:3])
        uniq = []
        for x in hs.intersections:
            if not any(np.linalg.norm(x - u) < 1e-7 for u in uniq):
                uniq.append(x)
        for x in uniq:
            act = np.where(np.abs((A @ x + b) / nrm) < 1e-7)[0]
            cl, T = fh.canon(tuple([(i, (0, 0, 0))] + [lab[a] for a in act]))
            if cl not in verts:
                verts[cl] = len(labs); labs.append(cl)
    return labs


FIXG = False
if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "fixG":
        FIXG = True
        args = args[1:]
    for pth in args:
        main(pth)
        sys.stdout.flush()
