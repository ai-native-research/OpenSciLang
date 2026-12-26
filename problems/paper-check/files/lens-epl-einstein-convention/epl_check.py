# -*- coding: utf-8 -*-
"""Independent check of the EPL Einstein-radius convention in He et al. 2024 (MNRAS 532, 2441), Eq. (18) with Eq. (11).

Re-implements (from reading, not by importing) the PyAutoGalaxy 2024.1.27.4 PowerLaw deflection
(Tessore & Metcalf 2015 hypergeometric form with the code's b and rescale factors) and checks:
  1. kappa = div(alpha)/2 from that deflection equals Eq. (18) with R = sqrt(x^2 + (y/q)^2)  (code <-> paper)
  2. mean kappa inside the ellipse R < R_E equals 2/(1+q)                                   (analytic claim)
  3. equal-area radius of the tangential critical curve / R_E (SIE analytic: 2 sqrt(q)/(1+q))
  4. error injections that the checks must flag.
Requires numpy, scipy. Run: python epl_check.py
"""
import numpy as np
from scipy import special, integrate


def alpha_code(x, y, RE, q, gamma, use_rescale=True, b_mode="code"):
    """Deflection (ax, ay) in the profile frame, major axis along x (code's 2024 PowerLaw)."""
    t = gamma - 1.0
    s = (1.0 + q) / 2.0
    if b_mode == "code":
        b = (2.0 / (q ** -0.5 + q ** 0.5)) * RE * np.sqrt(q)  # = 2 q RE / (1+q)
    else:  # injected error: b = RE (no ellipticity factor)
        b = RE
    phi = np.arctan2(y, q * x)
    R = np.sqrt(q ** 2 * x ** 2 + y ** 2)
    z = np.exp(1j * phi)
    f = (1.0 - q) / (1.0 + q)
    a = 2.0 * b / (1.0 + q) * (b / R) ** (t - 1.0) * z * special.hyp2f1(1.0, 0.5 * t, 2.0 - 0.5 * t, -f * z ** 2)
    if use_rescale:
        a = a * s ** (t - 1.0)
    return a.real, a.imag


def kappa_eq18(x, y, RE, q, gamma, radius="major"):
    if radius == "major":
        R = np.sqrt(x ** 2 + (y / q) ** 2)  # Eq. (11)
    else:  # injected: intermediate-axis radius
        R = np.sqrt(q * x ** 2 + y ** 2 / q)
    return (3.0 - gamma) / (1.0 + q) * (RE / R) ** (gamma - 1.0)


def kappa_from_alpha(x, y, h=1e-5, **kw):
    axp, _ = alpha_code(x + h, y, **kw); axm, _ = alpha_code(x - h, y, **kw)
    _, ayp = alpha_code(x, y + h, **kw); _, aym = alpha_code(x, y - h, **kw)
    return 0.5 * ((axp - axm) + (ayp - aym)) / (2 * h)


def mean_kappa_in_ellipse(RE, q, gamma, norm="paper"):
    # mass inside R<RE with dA = 2 pi q R dR, integrated numerically (not using the closed form)
    A = (3 - gamma) / (1 + q) if norm == "paper" else (3 - gamma) / 2.0
    m, _ = integrate.quad(lambda R: A * (RE / R) ** (gamma - 1) * 2 * np.pi * q * R, 0, RE)
    return m / (np.pi * q * RE ** 2)


def critical_equal_area_radius(RE, q, gamma, n=1601, L=2.0, **kw):
    """Equal-area radius of the region bounded by the tangential critical curve (lambda_t < 0)."""
    g = np.linspace(-L, L, n) * RE
    X, Y = np.meshgrid(g, g)
    X = X + 1e-9; Y = Y + 1.3e-9
    h = 1e-5 * RE
    axp, ayp_x = alpha_code(X + h, Y, RE=RE, q=q, gamma=gamma, **kw)
    axm, aym_x = alpha_code(X - h, Y, RE=RE, q=q, gamma=gamma, **kw)
    axp_y, ayp = alpha_code(X, Y + h, RE=RE, q=q, gamma=gamma, **kw)
    axm_y, aym = alpha_code(X, Y - h, RE=RE, q=q, gamma=gamma, **kw)
    axx = (axp - axm) / (2 * h); ayy = (ayp - aym) / (2 * h)
    axy = (axp_y - axm_y) / (2 * h); ayx = (ayp_x - aym_x) / (2 * h)
    kap = 0.5 * (axx + ayy)
    g1 = 0.5 * (axx - ayy); g2 = 0.5 * (axy + ayx)
    lam_t = 1 - kap - np.sqrt(g1 ** 2 + g2 ** 2)
    inside = lam_t < 0
    dA = (g[1] - g[0]) ** 2
    return np.sqrt(inside.sum() * dA / np.pi) / RE


def main():
    mocks = {"M1": (1.2, 0.8, 2.1), "M2": (1.0, 0.77, 1.9), "M3": (1.1, 0.75, 2.0),
             "SIS (q=1, control)": (1.0, 0.99999, 2.0), "SIE q=0.5": (1.0, 0.5, 2.0),
             "EPL q=0.5 g=2.2": (1.0, 0.5, 2.2)}
    rng = np.random.default_rng(1)
    pts = rng.uniform(-2, 2, size=(200, 2))
    print("== 1. kappa from code deflection vs Eq.(18)+Eq.(11); max |rel diff| over 200 random points")
    for name, (RE, q, g) in mocks.items():
        x, y = pts[:, 0] * RE, pts[:, 1] * RE
        k_num = kappa_from_alpha(x, y, RE=RE, q=q, gamma=g)
        good = kappa_eq18(x, y, RE, q, g)
        bad_r = kappa_eq18(x, y, RE, q, g, radius="intermediate")
        k_norescale = kappa_from_alpha(x, y, RE=RE, q=q, gamma=g, use_rescale=False)
        print(f"{name:20s} vs Eq18 {np.max(np.abs(k_num/good-1)):.2e} | inj: intermediate-R {np.max(np.abs(k_num/bad_r-1)):.2e}"
              f" | inj: no rescale {np.max(np.abs(k_norescale/good-1)):.2e}")
    print("== 2. mean kappa inside ellipse R<R_E (numeric quad) vs 2/(1+q); injected norm (3-g)/2")
    for name, (RE, q, g) in mocks.items():
        print(f"{name:20s} {mean_kappa_in_ellipse(RE,q,g):.6f}  2/(1+q)={2/(1+q):.6f}  injected={mean_kappa_in_ellipse(RE,q,g,'tm'):.6f}")
    print("== 3. equal-area tangential critical radius / R_E; SIE analytic 2sqrt(q)/(1+q); intermediate conv sqrt(q)(2/(1+q))^(1/(g-1))")
    for name, (RE, q, g) in mocks.items():
        r = critical_equal_area_radius(RE, q, g)
        print(f"{name:20s} numeric {r:.4f}  2sqrt(q)/(1+q)={2*np.sqrt(q)/(1+q):.4f}  intermediate={np.sqrt(q)*(2/(1+q))**(1/(g-1)):.4f}")
    print("== 4. injected b=R_E in deflection (drop ellipticity factor): critical radius / R_E")
    for name in ("M3", "SIE q=0.5"):
        RE, q, g = mocks[name]
        print(f"{name:20s} {critical_equal_area_radius(RE, q, g, b_mode='plain'):.4f}")


if __name__ == "__main__":
    main()
