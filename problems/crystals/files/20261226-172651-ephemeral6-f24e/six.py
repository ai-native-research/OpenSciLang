#!/usr/bin/env python3
"""Random multi-start search of periodic Lennard-Jones arrangements with N atoms per cell.

V(r) = r^-12 - 2 r^-6, every pair counted once, energy per atom.
Energy = direct sum over pair images with r <= rc, plus the continuum tail
2*pi*rho*(rc^-9/9 - 2 rc^-3/3) per atom (rho = N / volume).  The tail is an
approximation; final ranking is checked separately with Ewald sums.

Variables: lower-triangular cell rows (6 numbers) and fractional coordinates of
atoms 1..N-1 (atom 0 fixed at the origin).

usage: python six.py search N START COUNT OUT.csv      (seeds START..START+COUNT-1)
       python six.py test                                (gradient and reference checks)
"""
import sys, math, itertools
import numpy as np
from scipy.optimize import minimize

HCP_REF = -8.6110704593713856  # reference value quoted in the topic (lj-four record), used only for printing


def unpack(x, n):
    L = np.zeros((3, 3))
    L[0, 0], L[1, 0], L[1, 1], L[2, 0], L[2, 1], L[2, 2] = x[:6]
    f = np.zeros((n, 3))
    f[1:] = x[6:].reshape(n - 1, 3)
    return L, f


def pack(L, f):
    return np.concatenate([[L[0, 0], L[1, 0], L[1, 1], L[2, 0], L[2, 1], L[2, 2]], f[1:].ravel()])


def energy_grad(x, n, rc, want_grad=True):
    L, f = unpack(x, n)
    vol = abs(np.linalg.det(L))
    if not np.isfinite(vol) or vol < 0.25 * n or vol > 4.0 * n:
        return 1e6, np.zeros_like(x)
    binv = np.linalg.inv(L)          # columns of binv are reciprocal vectors (without 2 pi)
    reach = np.ceil(rc * np.linalg.norm(binv, axis=0)).astype(int) + 1
    if np.prod(2 * reach + 1) > 40 ** 3:
        return 1e6, np.zeros_like(x)
    fw = f - np.floor(f)
    rng = [np.arange(-k, k + 1) for k in reach]
    shifts = np.array(np.meshgrid(*rng, indexing="ij")).reshape(3, -1).T.astype(float)
    df = fw[None, :, :] - fw[:, None, :]          # (n, n, 3) f_j - f_i
    t = df[:, :, None, :] + shifts[None, None, :, :]  # (n, n, S, 3) fractional
    r = t @ L                                       # cartesian
    r2 = np.einsum("ijsk,ijsk->ijs", r, r)
    mask = (r2 > 1e-20) & (r2 <= rc * rc)
    r2m = np.where(mask, r2, 1.0)
    inv6 = r2m ** -3
    e = np.where(mask, inv6 * inv6 - 2 * inv6, 0.0)
    E = e.sum() / (2 * n)
    rho = n / vol
    tail = 2 * math.pi * rho * (rc ** -9 / 9 - 2 * rc ** -3 / 3)
    E += tail
    if not want_grad:
        return E, None
    # dV/dr / r = (-12 r^-14 + 12 r^-8)
    w = np.where(mask, -12 * inv6 * inv6 / r2m + 12 * inv6 / r2m, 0.0)  # (n,n,S)
    # E = 1/(2n) sum V(|t L|): dE/dL = 1/(2n) sum w * t^T r
    gL = np.einsum("ijs,ijsa,ijsb->ab", w, t, r) / (2 * n)
    # tail depends on volume: d(1/vol)/dL = -(1/vol) L^{-T}
    gL += -tail * binv.T
    # dE/df_j: pair (i,j) contributes +w r L^T for j, -w r L^T for i
    gr = np.einsum("ijs,ijsb->ijb", w, r) / (2 * n)   # (n,n,3) cartesian
    gc = gr.sum(axis=0) - gr.sum(axis=1)             # derivative wrt cartesian position of atom
    gf = gc @ L.T
    g = np.concatenate([[gL[0, 0], gL[1, 0], gL[1, 1], gL[2, 0], gL[2, 1], gL[2, 2]], gf[1:].ravel()])
    return E, g


def reduce_cell(L, f):
    """Pairwise (Gauss) reduction of the basis rows, then rotate to lower-triangular. Returns (L, f)."""
    B = L.copy()
    U = np.eye(3)
    for _ in range(50):
        changed = False
        for i, j in itertools.permutations(range(3), 2):
            m = round(B[i] @ B[j] / (B[j] @ B[j]))
            if m:
                B[i] -= m * B[j]
                U[i] -= m * U[j]
                changed = True
        if not changed:
            break
    # cartesian positions unchanged: c = f L = f' B with B = U L  =>  f' = f U^{-1}
    fp = f @ np.linalg.inv(U)
    # rotate: B^T = Q R, rows of R^T are lower triangular
    q, rr = np.linalg.qr(B.T)
    s = np.sign(np.diag(rr))
    s[s == 0] = 1
    Lt = (rr * s[:, None]).T
    if np.linalg.det(Lt) < 0:  # keep right-handed: flip third row sign and its coordinate
        Lt[2] *= -1
        fp[:, 2] *= -1
    fp = fp - fp[0]
    fp -= np.floor(fp)
    fp[0] = 0
    return Lt, fp


def relax(x, n, rc, gtol, maxiter):
    res = minimize(energy_grad, x, args=(n, rc), jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "gtol": gtol, "ftol": 1e-15, "maxcor": 30})
    return res.x, res.fun, res.nit


def random_start(n, rs, family):
    if family == 0:      # isotropic
        diag = rs.uniform(0.9, 2.2, 3)
    elif family == 1:    # long third axis
        diag = np.array([rs.uniform(0.85, 1.3), rs.uniform(0.75, 1.2), rs.uniform(0.6, 1.0) * n * 0.82])
    else:                # medium: two atoms per layer, three layers
        diag = np.array([rs.uniform(0.85, 1.3), rs.uniform(1.4, 2.1), rs.uniform(2.0, 3.0)])
    vol_target = n * rs.uniform(0.6, 0.9)
    diag *= (vol_target / np.prod(diag)) ** (1 / 3)
    L = np.diag(diag)
    L[1, 0] = rs.uniform(-0.5, 0.5) * diag[0]
    L[2, 0] = rs.uniform(-0.5, 0.5) * diag[0]
    L[2, 1] = rs.uniform(-0.5, 0.5) * diag[1]
    f = np.zeros((n, 3))
    for k in range(1, n):
        for _ in range(1000):
            c = rs.uniform(0, 1, 3)
            d = c[None, :] - f[:k]
            d -= np.round(d)
            if np.min(np.linalg.norm(d @ L, axis=1)) > 0.55:
                break
        f[k] = c
    return L, f


def antipodal_profile(L, f, n):
    """For each atom: number of neighbours within 1.15 * nearest distance, and number of antipodal neighbour pairs."""
    out = []
    shifts = np.array(list(itertools.product(range(-3, 4), repeat=3)), float)
    for i in range(n):
        t = (f[None, :, :] - f[i][None, None, :] + shifts[:, None, :]).reshape(-1, 3)
        r = t @ L
        d = np.linalg.norm(r, axis=1)
        r, d = r[d > 1e-9], d[d > 1e-9]
        dmin = d.min()
        nb = r[d < 1.15 * dmin]
        u = nb / np.linalg.norm(nb, axis=1)[:, None]
        cosm = u @ u.T
        anti = int(np.sum(cosm < -0.98) // 2)
        out.append((len(nb), anti))
    return out


def run_search(n, start, count, out):
    with open(out, "w") as fh:
        fh.write("seed,family,E_rc4,E_rc8,nit,cn,anti,L00,L10,L11,L20,L21,L22," + ",".join(f"f{k}{c}" for k in range(1, n) for c in "xyz") + "\n")
        for seed in range(start, start + count):
            rs = np.random.default_rng(seed)
            family = seed % 3
            L, f = random_start(n, rs, family)
            x = pack(L, f)
            nit_total = 0
            for stage in range(4):
                x, E4, nit = relax(x, n, 4.0, 1e-7, 3000)
                nit_total += nit
                L, f = reduce_cell(*unpack(x, n))
                x = pack(L, f)
            for stage in range(2):
                x, E8, nit = relax(x, n, 8.0, 1e-10, 3000)
                nit_total += nit
                L, f = reduce_cell(*unpack(x, n))
                x = pack(L, f)
            E8, _ = energy_grad(x, n, 8.0, False)
            prof = antipodal_profile(L, f, n)
            cn = "/".join(str(p[0]) for p in prof)
            anti = "/".join(str(p[1]) for p in prof)
            fh.write(f"{seed},{family},{E4:.12f},{E8:.12f},{nit_total},{cn},{anti}," + ",".join(f"{v:.15g}" for v in x) + "\n")
            fh.flush()


def test():
    rs = np.random.default_rng(1)
    for n in (2, 6):
        L, f = random_start(n, rs, 0)
        x = pack(L, f)
        x, _, _ = relax(x, n, 4.0, 1e-3, 30)
        E, g = energy_grad(x, n, 6.0)
        num = np.zeros_like(x)
        h = 1e-6
        for k in range(len(x)):
            xp, xm = x.copy(), x.copy()
            xp[k] += h
            xm[k] -= h
            num[k] = (energy_grad(xp, n, 6.0, False)[0] - energy_grad(xm, n, 6.0, False)[0]) / (2 * h)
        print(f"n={n}: max |grad - numeric| = {np.max(np.abs(g - num)):.2e}, max |grad| = {np.max(np.abs(g)):.2e}")
    # reference lattices at their optimal scale, for several cutoffs
    a = 1.0
    c = 1.632763304937709
    hcpL = np.array([[1, 0, 0], [0.5, math.sqrt(3) / 2, 0], [0, 0, c]])
    hcpf = np.array([[0, 0, 0], [1 / 3, 1 / 3, 0.5]])
    fccL, fccf = reduce_cell(np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float), np.zeros((1, 3)))
    for name, L0, f0 in (("hcp", hcpL, hcpf), ("fcc", fccL, fccf)):
        for rc in (4.0, 6.0, 8.0, 10.0, 14.0):
            # energy at scale s is A12 s^-12 - 2 A6 s^-6; get A12, A6 from two scales
            n0 = len(f0)
            def Es(s):
                return energy_grad(pack(L0 * s, f0), n0, rc, False)[0]
            # golden section on s
            lo, hi = (0.9, 1.05) if name == "hcp" else (0.6, 0.8)
            g_ = (math.sqrt(5) - 1) / 2
            while hi - lo > 1e-9:
                p, q = hi - g_ * (hi - lo), lo + g_ * (hi - lo)
                if Es(p) < Es(q):
                    hi = q
                else:
                    lo = p
            print(f"{name} rc={rc}: E = {Es((lo + hi) / 2):.10f} at scale {(lo + hi) / 2:.8f}")


if __name__ == "__main__":
    if sys.argv[1] == "test":
        test()
    else:
        run_search(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
