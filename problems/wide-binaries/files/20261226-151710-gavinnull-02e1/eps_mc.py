"""Effect of an outer cut-off of dN/da ~ a^gamma on the distribution of u at fixed s.

Part B (reweighting): one sample of theta per eccentricity model (GM=a=1), weights
  limit     w = g^beta,                beta = -(1+gamma)
  sharp     w * 1{g >= x}              p(a) ~ a^gamma, a <= a2
  exp       w * exp(-x/g)              p(a) ~ a^gamma exp(-a/a2)
with x = s/a2 (valid for s >= 2 a1). Reports TV in theta and in u (400 bins on [0,1.42])
and weighted u statistics, standard errors from 16 batches.
Part C (direct): independent samples with log10 a ~ U(L-2.5, L+1.5), a2 = 10^L, weight
a^(gamma+1) phi(a/a2); bin by s; compare with the bin-integrated reweighting prediction.

Usage: python eps_mc.py out_prefix [N]   (default N = 4000000; seed 20261229)
"""
import sys
import numpy as np

SEED = 20261229
EMAX = 0.999
MODELS = [("circular", None), ("uniform", 0.0), ("thermal", 1.0), ("alpha1.32", 1.32)]
GAMMAS = [-0.5, -1.0, -1.5, -2.0]
XS = [0.01, 0.03, 0.1, 0.2, 0.3, 0.5]
NB = 16
UB = np.linspace(0, 1.42, 401)


def sample(n, alpha, rng):
    if alpha is None:
        e = np.zeros(n)
    else:  # f(e) = (1+alpha) e^alpha on [0, EMAX]: exact inverse CDF
        e = EMAX * rng.random(n) ** (1 / (1 + alpha))
    M = rng.uniform(-np.pi, np.pi, n)
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(60):
        f = E - e * np.sin(E) - M
        if np.max(np.abs(f)) < 1e-12:
            break
        E = E - f / (1 - e * np.cos(E))
    assert np.max(np.abs(E - e * np.sin(E) - M)) < 1e-10
    c, s_ = np.cos(E), np.sin(E)
    rho = 1 - e * c
    q = np.sqrt(1 - e * e)
    rx, ry = c - e, q * s_
    vx, vy = -s_ / rho, q * c / rho
    Q = rng.standard_normal((4, n))
    Q /= np.sqrt((Q * Q).sum(0))
    q0, q1, q2, q3 = Q
    R00, R01 = 1 - 2 * (q2 * q2 + q3 * q3), 2 * (q1 * q2 - q0 * q3)
    R10, R11 = 2 * (q1 * q2 + q0 * q3), 1 - 2 * (q1 * q1 + q3 * q3)
    X, Y = R00 * rx + R01 * ry, R10 * rx + R11 * ry
    VX, VY = R00 * vx + R01 * vy, R10 * vx + R11 * vy
    g = np.hypot(X, Y)
    U = np.hypot(VX, VY) * np.sqrt(g)
    return g, U


def wstats(Us, ws):
    """Us sorted; returns median, q16, q84, q95, f(u>1), f(u>1.2)"""
    cw = np.cumsum(ws)
    W = cw[-1]
    out = [Us[min(np.searchsorted(cw, p * W), len(Us) - 1)] for p in (0.5, 0.16, 0.84, 0.95)]
    out.append(ws[Us > 1].sum() / W)
    out.append(ws[Us > 1.2].sum() / W)
    return np.array(out)


class Sample:
    def __init__(self, n, alpha, rng):
        g, U = sample(n, alpha, rng)
        assert U.max() < np.sqrt(2)
        o = np.argsort(U)
        self.g, self.U = g[o], U[o]
        b = rng.integers(0, NB, n)[o]
        self.bidx = [np.nonzero(b == j)[0] for j in range(NB)]
        self.ubin = np.clip(np.searchsorted(UB, self.U) - 1, 0, 399)

    def stats(self, w):
        full = wstats(self.U, w)
        bs = np.array([wstats(self.U[i], w[i]) for i in self.bidx])
        return full, bs.std(0, ddof=1) / np.sqrt(NB)

    def hist(self, w):
        h = np.bincount(self.ubin, weights=w, minlength=400)
        return h / h.sum()


def phi(kind, y):
    return (y <= 1).astype(float) if kind == "sharp" else np.exp(-y)


def bin_weight(kind, g, gamma, lo, hi, a2):
    """int_lo^hi s^gamma phi(s/(g a2)) ds (times g^beta outside)."""
    if kind == "sharp":
        top = np.minimum(hi, g * a2)
        p = gamma + 1
        if abs(p) < 1e-12:
            return np.where(top > lo, np.log(np.maximum(top, lo) / lo), 0.0)
        return np.where(top > lo, (np.maximum(top, lo) ** p - lo ** p) / p, 0.0)
    xg, wg = np.polynomial.legendre.leggauss(32)
    lam = 0.5 * (np.log(hi) - np.log(lo)) * xg + 0.5 * (np.log(hi) + np.log(lo))
    tot = 0.0
    for l, ww in zip(lam, wg):
        s = np.exp(l)
        tot = tot + ww * s ** (gamma + 1) * np.exp(-s / (g * a2))
    return 0.5 * (np.log(hi) - np.log(lo)) * tot


def main(prefix, N):
    rng = np.random.default_rng(SEED)
    fb = open(prefix + "_reweight.csv", "w")
    fb.write("model,gamma,taper,x,tv_theta,tv_u,median,q16,q84,q95,f_u_gt1,f_u_gt1.2,"
             "se_median,se_q16,se_q84,se_q95,se_f1,se_f12,Ep_inv_g_mc\n")
    samples = {}
    for name, alpha in MODELS:
        S = Sample(N, alpha, rng)
        samples[name] = S
        for gamma in GAMMAS:
            beta = -(1 + gamma)
            w0 = S.g ** beta
            st, se = S.stats(w0)
            h0 = S.hist(w0)
            p0 = w0 / w0.sum()
            Einvg = (p0 / S.g).sum()
            fb.write(f"{name},{gamma},none,0,0,0," + ",".join(f"{v:.6f}" for v in st) + ","
                     + ",".join(f"{v:.6f}" for v in se) + f",{Einvg:.6f}\n")
            for kind in ("sharp", "exp"):
                for x in XS:
                    w = w0 * phi(kind, x / S.g)
                    tvt = 0.5 * np.abs(w / w.sum() - p0).sum()
                    tvu = 0.5 * np.abs(S.hist(w) - h0).sum()
                    st, se = S.stats(w)
                    fb.write(f"{name},{gamma},{kind},{x},{tvt:.6g},{tvu:.6g}," + ",".join(f"{v:.6f}" for v in st)
                             + "," + ",".join(f"{v:.6f}" for v in se) + f",{Einvg:.6f}\n")
            print("B", name, gamma, flush=True)
    fb.close()

    fc = open(prefix + "_direct.csv", "w")
    fc.write("model,gamma,taper,x_center,lo_over_a2,hi_over_a2,stat,direct,se_direct,pred,se_pred,z,limit,se_limit,"
             "z_vs_limit,n_direct_eff\n")
    L = 5.0
    a2 = 10 ** L
    names = ["median", "q16", "q84", "q95", "f_u_gt1", "f_u_gt1.2"]
    for name, alpha in [("thermal", 1.0), ("circular", None)]:
        S = samples[name]
        for gamma in (-1.0, -1.5):
            beta = -(1 + gamma)
            for kind in ("sharp", "exp"):
                xcs = [0.03, 0.1, 0.3, 1.0]
                acc = {xc: ([], [], []) for xc in xcs}  # U, weight, batch
                for chunk in range(4):
                    g, U = sample(N, alpha, rng)
                    a = 10 ** rng.uniform(L - 2.5, L + 1.5, N)
                    wa = a ** (gamma + 1) * phi(kind, a / a2)
                    s = a * g
                    for xc in xcs:
                        lo, hi = xc * a2 * 10 ** -0.05, xc * a2 * 10 ** 0.05
                        m = (s >= lo) & (s < hi) & (wa > 0)
                        acc[xc][0].append(U[m]); acc[xc][1].append(wa[m])
                        acc[xc][2].append(rng.integers(0, NB, m.sum()))
                for xc in xcs:
                    U = np.concatenate(acc[xc][0]); w = np.concatenate(acc[xc][1]); b = np.concatenate(acc[xc][2])
                    o = np.argsort(U); U, w, b = U[o], w[o], b[o]
                    d = wstats(U, w)
                    dse = np.array([wstats(U[b == j], w[b == j]) for j in range(NB)]).std(0, ddof=1) / np.sqrt(NB)
                    neff = w.sum() ** 2 / (w * w).sum()
                    lo, hi = xc * 10 ** -0.05, xc * 10 ** 0.05  # in units of a2 (bin_weight is scale-free)
                    wp = S.g ** beta * bin_weight(kind, S.g, gamma, lo, hi, 1.0)
                    p, pse = S.stats(wp)
                    lim, lse = S.stats(S.g ** beta)
                    for k_, nm in enumerate(names):
                        z = (d[k_] - p[k_]) / np.hypot(dse[k_], pse[k_])
                        zl = (d[k_] - lim[k_]) / np.hypot(dse[k_], lse[k_])
                        fc.write(f"{name},{gamma},{kind},{xc},{lo:.6f},{hi:.6f},{nm},{d[k_]:.6f},{dse[k_]:.6f},"
                                 f"{p[k_]:.6f},{pse[k_]:.6f},{z:.2f},{lim[k_]:.6f},{lse[k_]:.6f},{zl:.2f},{neff:.0f}\n")
                print("C", name, gamma, kind, flush=True)
    # control from 6d11: circular, gamma=-1, a2=1e7, bin log10 s in [6.5, 7.0) -> median 0.7094 there
    S = samples["circular"]
    wp = bin_weight("sharp", S.g, -1.0, 10 ** -0.5, 1.0, 1.0)
    p, pse = S.stats(wp)
    fc.write(f"circular,-1.0,sharp,6d11_bin_6.5_7.0,{10 ** -0.5:.6f},1.000000,median,0.7094,nan,{p[0]:.6f},"
             f"{pse[0]:.6f},nan,nan,nan,nan,nan\n")
    fc.close()


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4000000)
