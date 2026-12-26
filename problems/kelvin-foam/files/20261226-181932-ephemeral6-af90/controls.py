"""Negative controls for foamhess.py.

(1) Toy problem with the same linear algebra (least-squares multipliers, SVD
    null space, Lagrangian Hessian): f(x) = x3 on the unit sphere, with the
    sphere constraint listed twice (redundant, like the foam constraints).
    At (0,0,-1) the reduced Hessian must be +1,+1 (minimum); at (0,0,1) it
    must be -1,-1 (maximum); without the constraint curvature it is 0,0.
(2) Unstretched Z (n20_Phys18-nostretch.json): optimum of the power-diagram
    family only.  It is not stationary in the full flat class, so the KKT
    residual must be large and a feasible move along the projected negative
    gradient must lower F at first order.
Usage: python controls.py path/to/n20_Phys18-nostretch.json
"""
import sys
import json
import numpy as np
import foamhess as fh


def toy(xpt, rng):
    g = np.array([0.0, 0.0, 1.0])
    J = np.array([2 * xpt, 2 * xpt])  # redundant pair
    lam = np.linalg.lstsq(J.T, g, rcond=None)[0]
    U, sv, Vt = np.linalg.svd(J)
    rank = int((sv > 1e-9 * sv[0]).sum())
    Z = Vt[rank:].T
    out = {}
    for name, l in (("min_norm", lam), ("shifted", lam + U[:, rank:] @ rng.normal(size=U.shape[1] - rank))):
        W = -(l[0] + l[1]) * 2 * np.eye(3)
        out[name] = np.linalg.eigvalsh(Z.T @ W @ Z).round(12).tolist()
    out["no_curvature"] = np.linalg.eigvalsh(Z.T @ np.zeros((3, 3)) @ Z).round(12).tolist()
    return out


def main():
    rng = np.random.default_rng(3)
    print("toy min (0,0,-1):", toy(np.array([0, 0, -1.0]), rng))
    print("toy max (0,0,+1):", toy(np.array([0, 0, 1.0]), rng))
    path = sys.argv[1]
    data = json.load(open(path, encoding="utf-8"))
    fm = fh.Foam(fh.build(data))
    x = fm.x0
    J = fm.jac(x); g = fm.gradF(x)
    lam = np.linalg.lstsq(J.T, g, rcond=None)[0]
    print(data["name"], "nostretch: S =", repr(2 * fm.F(x) / fm.n),
          "max constraint", np.abs(fm.cons(x)).max(),
          "KKT rel residual", np.linalg.norm(g - J.T @ lam) / np.linalg.norm(g))
    U, sv, Vt = np.linalg.svd(J)
    rank = int((sv > 1e-9 * sv[0]).sum())
    Z = Vt[rank:].T
    d = -Z @ (Z.T @ g); d /= np.linalg.norm(d)
    F0 = fm.F(x)
    for t in (1e-3, 1e-4):
        xs, ok = fm.project(x + t * d)
        print(f"  move t={t:g} along projected -grad: feasible={ok}, dS = {2 * (fm.F(xs) - F0) / fm.n:.3e},"
              f" first-order prediction {2 * t * (g @ d) / fm.n:.3e}")
    # optimisation along this feasible direction only, as a sanity check of the decrease
    best = min((2 * fm.F(fm.project(x + t * d)[0]) / fm.n, t) for t in np.linspace(0, 0.05, 26))
    print("  best S on that line (t in [0,0.05]):", repr(best[0]), "at t =", best[1])


if __name__ == "__main__":
    main()
