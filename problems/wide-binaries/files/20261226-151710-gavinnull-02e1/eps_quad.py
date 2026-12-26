"""Exact epsilon(x) for an outer cut of the power-law semi-major-axis distribution.

Model (same as record 20261226-124422-gavinnull-6d11): dN/da ~ a^gamma, theta=(e, orientation,
phase) independent of a; isotropic orientation; phase uniform in time (mean anomaly).
g = s/a = rho*t with rho = r/a and t = sin(psi), psi the angle between r and the line of sight.
beta = -(1+gamma), k = beta+2 = 1-gamma.

  eps(x) = E_f< rho^beta * I_{min(1,x/rho)^2}(k/2, 1/2) > / E_f< rho^beta >
  <h(rho)> = (1/2pi) int_0^{2pi} (1-e cosE) h(1-e cosE) dE   (time average)

Bounds (proved in the record):
  upper  eps(x) <= x^k * E_f[(1-e^2)^-1/2] / E_f<rho^beta>
  lower  eps(x) >= x^k * E_f[(1-e^2)^-1/2 ; e<=1-x] / (k J E_f<rho^beta>),  J = B(k/2,1/2)/2
  x->0   eps(x) ~ x^k * E_f[(1-e^2)^-1/2] / (k J E_f<rho^beta>)

Exponential taper p(a) ~ a^gamma exp(-a/a2): theta density ~ q w exp(-x/g).
  TV_theta <= E_p[1 - exp(-x/g)] <= x E_p[1/g],
  E_p[1/g] = E[t^(beta-1)] E_f<rho^(beta-1)> / (E[t^beta] E_f<rho^beta>),  E[t^m] = B((m+2)/2,1/2)/2.

Usage: python eps_quad.py out.csv
"""
import sys
import numpy as np
from scipy import integrate, special

EMAX = 0.999
MODELS = [("circular", None), ("uniform", 0.0), ("thermal", 1.0), ("alpha1.32", 1.32)]
GAMMAS = [-0.5, -1.0, -1.5, -2.0]
XS = [0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0]


def fe(e, alpha):
    # f(e) = (1+alpha) e^alpha on [0, EMAX], renormalised (as in 6d11)
    return (1 + alpha) * e ** alpha / EMAX ** (1 + alpha)


def tavg(h, e, brk=()):
    """time average of h(rho) over one orbit; brk = rho values where h has kinks"""
    pts = []
    for rb in brk:
        if e > 0:
            c = (1 - rb) / e
            if -1 < c < 1:
                pts.append(np.arccos(c))
    f = lambda E: (1 - e * np.cos(E)) * h(1 - e * np.cos(E))
    val, _ = integrate.quad(f, 0, np.pi, points=pts or None, limit=400,
                            epsabs=1e-13, epsrel=1e-11)
    return val / np.pi


def emean(fun, alpha, lo=0.0, hi=EMAX):
    if alpha is None:
        return fun(0.0)
    val, _ = integrate.quad(lambda e: fe(e, alpha) * fun(e), lo, hi, limit=400,
                            epsabs=1e-13, epsrel=1e-10)
    return val


def eps_exact(x, gamma, alpha):
    beta = -(1 + gamma)
    k = beta + 2
    num = emean(lambda e: tavg(lambda r: r ** beta * special.betainc(k / 2, 0.5, np.minimum(1.0, x / r) ** 2),
                               e, brk=(x,)), alpha)
    den = emean(lambda e: tavg(lambda r: r ** beta, e), alpha)
    return num / den, den


def main(out):
    rows = []
    hdr = ("model,gamma,x,eps_exact,eps_lower,eps_upper,asym,ratio_exact_to_asym,"
           "Erhobeta_quad,Erhobeta_2F1,Einvsqrt,Ep_inv_g,exp_taper_bound_x_Ep_inv_g")
    for name, alpha in MODELS:
        for gamma in GAMMAS:
            beta = -(1 + gamma)
            k = beta + 2
            J = special.beta(k / 2, 0.5) / 2
            Et = lambda m: special.beta((m + 2) / 2, 0.5) / 2
            Einv = emean(lambda e: (1 - e * e) ** -0.5, alpha)
            Erb_2f1 = emean(lambda e: special.hyp2f1(-(beta + 1) / 2, -beta / 2, 1, e * e), alpha)
            Erb = emean(lambda e: tavg(lambda r: r ** beta, e), alpha)
            Erb1 = emean(lambda e: tavg(lambda r: r ** (beta - 1), e), alpha)
            Epinvg = Et(beta - 1) * Erb1 / (Et(beta) * Erb)
            C = Einv / (k * J * Erb)
            for x in XS:
                ex, _ = eps_exact(x, gamma, alpha)
                up = x ** k * Einv / Erb
                lo_ = x ** k * emean(lambda e: (1 - e * e) ** -0.5, alpha, 0.0, min(EMAX, 1 - x)) / (k * J * Erb) \
                    if alpha is not None else (x ** k / (k * J) if x <= 1 else 0.0)
                assert lo_ <= ex * (1 + 1e-9) and ex <= up * (1 + 1e-9) + 1e-15, (name, gamma, x, lo_, ex, up)
                rows.append(f"{name},{gamma},{x},{ex:.10g},{lo_:.10g},{min(up, 1):.10g},{C * x ** k:.10g},"
                            f"{ex / (C * x ** k):.6f},{Erb:.12g},{Erb_2f1:.12g},{Einv:.12g},{Epinvg:.10g},"
                            f"{min(1, x * Epinvg):.10g}")
                print(rows[-1], flush=True)
    # positive control from 6d11: circular, gamma=-2, x=0.5 -> 1/3 - sqrt(3)/(2 pi)
    v, _ = eps_exact(0.5, -2.0, None)
    ref = 1 / 3 - np.sqrt(3) / (2 * np.pi)
    print(f"# control circular gamma=-2 x=0.5: {v:.12f} vs 1/3-sqrt3/(2pi)={ref:.12f}")
    # circular gamma=-1: eps = 1 - sqrt(1-x^2)
    v, _ = eps_exact(0.3, -1.0, None)
    print(f"# control circular gamma=-1 x=0.3: {v:.12f} vs 1-sqrt(1-x^2)={1 - np.sqrt(1 - 0.09):.12f}")
    with open(out, "w") as fh:
        fh.write(hdr + "\n" + "\n".join(rows) + "\n")


if __name__ == "__main__":
    main(sys.argv[1])
