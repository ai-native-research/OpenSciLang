"""Independent Monte Carlo for record 02e1 (propositions 2-3 and the u-statistics tables).

Own orbit generator: e by inverse CDF of f(e) ∝ e^alpha on [0, 0.999], mean anomaly
uniform, Kepler by Newton, orientation by QR of a Gaussian 3x3 matrix (Haar),
sky plane = first two coordinates. Units GM = a = 1, so g = s/a = s and u = v_perp*sqrt(s).
Usage: python u_mc.py OUTPREFIX N
"""
import sys
import numpy as np

EMAX = 0.999
SEED = 20261227
MODELS = {"circ": None, "uniform": 0.0, "thermal": 1.0, "a1.32": 1.32}
GAMMAS = [-1.0, -1.5]
XS = [0.01, 0.03, 0.1, 0.2, 0.3, 0.5]
NB = 16


def haar(rng, n):
    A = rng.standard_normal((n, 3, 3))
    Q, R = np.linalg.qr(A)
    d = np.sign(np.einsum("nii->ni", R))
    return Q * d[:, None, :]


def orbits(rng, n, alpha, vscale=1.0):
    e = np.zeros(n) if alpha is None else EMAX * rng.random(n) ** (1 / (1 + alpha))
    M = rng.uniform(-np.pi, np.pi, n)
    E = np.where(e > 0.8, np.sign(M) * np.pi, M + e * np.sin(M))
    for _ in range(50):
        dE = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= dE
        if np.max(np.abs(dE)) < 1e-14:
            break
    res = np.max(np.abs(E - e * np.sin(E) - M))
    rho = 1 - e * np.cos(E)
    b = np.sqrt(1 - e * e)
    r = np.stack([np.cos(E) - e, b * np.sin(E), np.zeros(n)], 1)
    v = np.stack([-np.sin(E) / rho, b * np.cos(E) / rho, np.zeros(n)], 1) * vscale
    Q = haar(rng, n)
    r = np.einsum("nij,nj->ni", Q, r); v = np.einsum("nij,nj->ni", Q, v)
    s = np.hypot(r[:, 0], r[:, 1])
    vp = np.hypot(v[:, 0], v[:, 1])
    vis = np.max(np.abs((v * v).sum(1) / vscale ** 2 - (2 / rho - 1)))
    return s, vp * np.sqrt(s), rho, res, vis


def wmedian(u, w):
    o = np.argsort(u); c = np.cumsum(w[o]); return u[o][np.searchsorted(c, 0.5 * c[-1])]


def stats(u, s, w):
    return dict(median=wmedian(u, w), f12=w[u > 1.2].sum() / w.sum(), f10=w[u > 1.0].sum() / w.sum())


def main(prefix, N):
    rng = np.random.default_rng(SEED)
    out = open(prefix + "_reweight.csv", "w")
    out.write("model,gamma,cut,x,stat,value,se\n")
    p2 = open(prefix + "_prop2.txt", "w")
    for model, alpha in MODELS.items():
        nb = N // NB
        batches = [orbits(rng, nb, alpha) for _ in range(NB)]
        mx = max(np.max(b[1] ** 2 + b[0] - 2) for b in batches)  # u^2 - (2 - s/a), a=1
        p2.write("%s: max(u^2+s/a-2)=%.3e kepler_res=%.1e visviva_res=%.1e\n" % (
            model, mx, max(b[3] for b in batches), max(b[4] for b in batches)))
        # negative control: velocity boosted by 10%
        sn, un, *_ = orbits(np.random.default_rng(SEED + 1), 10 ** 6, alpha, vscale=1.1)
        p2.write("%s: boosted x1.1 violations of u^2<=2-s/a: %d of 1000000\n" % (model, np.sum(un ** 2 > 2 - sn)))
        for gamma in GAMMAS:
            beta = -(1 + gamma)
            for cut in ["none", "sharp", "exp"]:
                for x in ([0.0] if cut == "none" else XS):
                    vals = []; allw = []
                    for s, u, *_ in batches:
                        w = s ** beta
                        if cut == "sharp":
                            w = w * (s >= x)
                        elif cut == "exp":
                            w = w * np.exp(-x / s)
                        vals.append(stats(u, s, w))
                    s_all = np.concatenate([b[0] for b in batches]); u_all = np.concatenate([b[1] for b in batches])
                    w0 = s_all ** beta
                    w = w0 if cut == "none" else (w0 * (s_all >= x) if cut == "sharp" else w0 * np.exp(-x / s_all))
                    tot = stats(u_all, s_all, w)
                    # theta total variation vs scale-free limit
                    p0 = w0 / w0.sum(); p1 = w / w.sum()
                    tot["tv_theta"] = 0.5 * np.abs(p1 - p0).sum()
                    se = {kk: np.std([v[kk] for v in vals], ddof=1) / np.sqrt(NB) for kk in vals[0]}
                    for kk, vv in tot.items():
                        out.write("%s,%g,%s,%g,%s,%.6g,%.2g\n" % (model, gamma, cut, x, kk, vv, se.get(kk, np.nan)))
                    out.flush()
            print(model, gamma, "done", flush=True)
    out.close(); p2.close()


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
