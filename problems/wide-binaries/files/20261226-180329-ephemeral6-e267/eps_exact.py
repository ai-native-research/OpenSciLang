"""Independent recomputation of eps(x) (record 02e1, proposition 1).

eps(x) = P_{p_inf}(g < x), p_inf ∝ q(theta) * g^beta, g = rho * t,
rho = r/a (time-averaged), t = sin(psi) with density t/sqrt(1-t^2).
Two independent routes:
  A: nested scipy quad over eccentricity e and eccentric anomaly E,
     with the t-integral done in closed form by the regularised incomplete beta.
  B: tensor Gauss-Legendre over e and mean anomaly M (Kepler solved by Newton),
     t-integral done by Gauss-Jacobi-like substitution t = sin(phi) on [0, pi/2].
Usage: python eps_exact.py out.csv
"""
import sys, math
import numpy as np
from scipy import integrate, special

EMAX = 0.999
MODELS = {"circ": None, "uniform": 0.0, "thermal": 1.0, "a1.32": 1.32}
GAMMAS = [-0.5, -1.0, -1.5, -2.0]
XS = [0.001, 0.003, 0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]


def fe(e, alpha):
    return (1 + alpha) * e ** alpha / EMAX ** (1 + alpha)


def inner_A(e, x, beta, k):
    """returns (num, den, mean rho^-2) for one eccentricity (time average)."""
    def rho(E):
        return 1 - e * math.cos(E)
    pts = []
    if e > 0 and (1 - x) / e < 1:
        pts = [math.acos(max(-1.0, (1 - x) / e))]
    num = integrate.quad(lambda E: rho(E) ** (beta + 1) * special.betainc(k / 2, 0.5, min(1.0, x / rho(E)) ** 2),
                         0, math.pi, points=pts or None, epsabs=1e-14, epsrel=1e-11, limit=400)[0] / math.pi
    den = integrate.quad(lambda E: rho(E) ** (beta + 1), 0, math.pi, epsabs=1e-14, epsrel=1e-12, limit=400)[0] / math.pi
    return num, den


def eps_A(model, gamma, x):
    beta = -(1 + gamma); k = beta + 2
    alpha = MODELS[model]
    if alpha is None:
        return special.betainc(k / 2, 0.5, min(1.0, x) ** 2), 1.0, 1.0
    pts = [1 - x] if 0 < 1 - x < EMAX else None
    num = integrate.quad(lambda e: fe(e, alpha) * inner_A(e, x, beta, k)[0], 0, EMAX, points=pts,
                         epsabs=1e-14, epsrel=1e-10, limit=200)[0]
    den = integrate.quad(lambda e: fe(e, alpha) * inner_A(e, x, beta, k)[1], 0, EMAX,
                         epsabs=1e-14, epsrel=1e-11, limit=200)[0]
    c = integrate.quad(lambda e: fe(e, alpha) / math.sqrt(1 - e * e), 0, EMAX, epsabs=1e-14, epsrel=1e-12)[0]
    return num / den, den, c


def kepler(M, e):
    E = M + e * np.sin(M)
    E = np.where(e > 0.8, np.pi * np.ones_like(M), E)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def eps_B(model, gamma, x, ne=400, nm=4000, nt=400):
    """brute-force tensor quadrature, different variables (mean anomaly, phi)."""
    beta = -(1 + gamma)
    alpha = MODELS[model]
    # t = sin(phi): density t/sqrt(1-t^2) dt = sin(phi) dphi, phi in [0, pi/2]
    gp, wp = np.polynomial.legendre.leggauss(nt)
    phi = (gp + 1) * np.pi / 4; wphi = wp * np.pi / 4
    t = np.sin(phi); wt = wphi * np.sin(phi) * t ** beta  # includes t^beta
    if alpha is None:
        es = np.array([0.0]); we = np.array([1.0])
    else:
        # substitution e = EMAX * u^(1/(1+alpha)) makes f(e)de = du on [0,1]
        gu, wu = np.polynomial.legendre.leggauss(ne)
        u = (gu + 1) / 2; we = wu / 2
        es = EMAX * u ** (1 / (1 + alpha))
    gm, wm = np.polynomial.legendre.leggauss(nm)
    M = (gm + 1) * np.pi / 2; wM = wm / 2  # average over [0, pi]
    num = 0.0; den = 0.0
    for e, w in zip(es, we):
        E = kepler(M, np.full_like(M, e))
        rho = 1 - e * np.cos(E)
        g = rho[:, None] * t[None, :]
        W = (rho[:, None] ** beta) * wt[None, :] * wM[:, None]
        den += w * W.sum()
        num += w * (W * (g < x)).sum()
    return num / den


def main(out):
    rows = []
    for model in MODELS:
        for gamma in GAMMAS:
            beta = -(1 + gamma); k = beta + 2
            J = 0.5 * special.beta(k / 2, 0.5)
            for x in XS:
                eps, den, c = eps_A(model, gamma, x)
                upper = x ** k * c / den
                if MODELS[model] is None:
                    lower = x ** k / (k * J) if x <= 1 else 0.0
                else:
                    a = MODELS[model]
                    cl = integrate.quad(lambda e: fe(e, a) / math.sqrt(1 - e * e), 0, min(EMAX, 1 - x))[0] if x < 1 else 0.0
                    lower = x ** k * cl / (k * J * den)
                asym = x ** k * c / (k * J * den)
                rows.append((model, gamma, x, eps, lower, upper, asym, c / den))
                print(model, gamma, x, "%.6e" % eps, "lo_ok" if lower <= eps * (1 + 1e-9) else "LOWER_FAIL",
                      "up_ok" if eps <= upper * (1 + 1e-9) else "UPPER_FAIL", "ratio_asym=%.4f" % (eps / asym), flush=True)
    with open(out, "w") as fh:
        fh.write("model,gamma,x,eps,lower,upper,asym,upper_const\n")
        for r in rows:
            fh.write("%s,%g,%g,%.12e,%.12e,%.12e,%.12e,%.6f\n" % r)


if __name__ == "__main__":
    main(sys.argv[1])
