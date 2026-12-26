"""Independent recomputation for pool record legacy-46d0d6cfc7f2.
Paper: Marchesse, Changenet, Ville, Dynamics 4(2):303-321 (2024), doi:10.3390/dynamics4020018.
All inputs below are typed from the published HTML (sections 2-4, 6.1, 7.3; Tables 1, 6-8).
Run: python check.py            (prints results, then runs controls)
"""
from fractions import Fraction as F
import math

# ---- printed inputs ---------------------------------------------------------
rho_oil = F('843.6')        # kg/m3, sec. 4, 50 C
nu_oil = F('26.192')        # cSt = 1e-6 m2/s
rho_air = F('1.092')        # kg/m3
mu_air_printed = F('1.94e-3')  # Pa s  (as printed)
rho_eff_pr = F('60.934')    # kg/m3
mu_eff_pr = F('1.11e-3')    # Pa s
Xm_pr = F('0.98')
X_text = F('0.07')          # "nearly equals 7%"
d_m, D_b = F('0.089'), F('0.021')   # m, Table 1
n_i = 9000                  # rpm
Re_pr = F('1.85e4')
mu_oil = rho_oil * nu_oil * F('1e-6')


def mix_mu(Xm, mu_a, mu_o):
    """Eq. (2): 1/mu = (1-Xm)/mu_a + Xm/mu_o. Xm is a fraction in [0,1]."""
    if not (0 <= Xm <= 1):
        raise ValueError('mass fraction must be in [0,1] (got %s)' % Xm)
    if mu_a <= 0 or mu_o <= 0:
        raise ValueError('viscosities must be positive')
    return 1 / ((1 - Xm) / mu_a + Xm / mu_o)


def half_ulp(x, sig):
    """Interval of values that round to x at `sig` significant digits."""
    e = math.floor(math.log10(float(x))) - sig + 1
    h = F(10) ** e / 2
    return x - h, x + h


def in_bound(mu_eff, mu_a, mu_o):
    return min(mu_a, mu_o) <= mu_eff <= max(mu_a, mu_o)


def sutherland_air(Tk):
    return 1.716e-5 * (Tk / 273.15) ** 1.5 * (273.15 + 110.4) / (Tk + 110.4)


def main():
    out = []
    p = out.append
    p(f"mu_oil = 843.6*26.192e-6 = {float(mu_oil):.10g} Pa s")
    # X and Xm implied by printed rho_eff (eq. 1)
    X = (rho_eff_pr - rho_air) / (rho_oil - rho_air)
    Xm = X * rho_oil / rho_eff_pr
    p(f"X from printed rho_eff = {float(X):.9f}; Xm = {float(Xm):.9f}")
    p(f"rho_eff with X=0.07 exactly = {float(X_text*rho_oil+(1-X_text)*rho_air):.4f} kg/m3 (printed 60.934)")

    # C1: harmonic bound with half-ulp intervals
    ma_lo, ma_hi = half_ulp(mu_air_printed, 3)
    mo_lo, mo_hi = mu_oil * F('0.9999'), mu_oil * F('1.0001')
    reach_lo = min(ma_lo, mo_lo)
    me_lo, me_hi = half_ulp(mu_eff_pr, 3)
    p(f"C1 reachable mu_eff interval >= {float(reach_lo):.6g}; printed mu_eff interval [{float(me_lo):.6g},{float(me_hi):.6g}]")
    p(f"C1 disjoint: {me_hi < reach_lo}  -> printed mu_eff violates eq.(2) bound")
    p(f"   eq.(2) with printed inputs, Xm(implied) -> {float(mix_mu(Xm, mu_air_printed, mu_oil)):.10g} Pa s")

    # C2: decimal exponent of mu_air
    p("C2 exponent scan (mu_air = 1.94 x 10^k):")
    for k in (-3, -4, -5, -6):
        ma = F('1.94') * F(10) ** k
        vals = [mix_mu(x, ma, mu_oil) for x in (Xm, Xm_pr, F('0.975'), F('0.985'))]
        tag = ['%.4g' % float(v) for v in vals]
        ok = [round(float(v), 5) == 0.00111 for v in vals]
        p(f"   k={k}: Xm=implied/0.98/0.975/0.985 -> {tag}; rounds to 1.11e-3: {ok}")
    # which mu_air would give exactly 1.11e-3 with implied Xm
    need = (1 - Xm) / (1 / mu_eff_pr - Xm / mu_oil)
    lo = (1 - Xm) / (1 / me_lo - Xm / mu_oil)
    hi = (1 - Xm) / (1 / me_hi - Xm / mu_oil)
    p(f"   mu_air needed for mu_eff=1.11e-3 (implied Xm): {float(need):.4g} Pa s; for [1.105,1.115]e-3: [{float(hi):.4g},{float(lo):.4g}]")
    p(f"   Sutherland air at 50 C: {sutherland_air(323.15):.4g} Pa s")
    # sensitivity: Xm uncertainty 0.975..0.985 at mu_air=1.94e-5
    for x in (F('0.975'), F('0.98'), F('0.985')):
        p(f"   mu_air=1.94e-5, Xm={float(x)}: mu_eff={float(mix_mu(x, F('1.94e-5'), mu_oil)):.4g}")

    # kinematics
    gam = D_b / d_m
    n_c = F(n_i) * (1 - gam) / 2
    n_b = F(n_i) * (1 - gam ** 2) / (2 * gam)
    gam_pr = F('0.236')
    p(f"gamma = {float(gam):.5f}; n_c = {float(n_c):.1f} rpm (printed 3438); n_b = {float(n_b):.1f} rpm (printed 18,009); n_b with gamma=0.236: {float(F(n_i)*(1-gam_pr**2)/(2*gam_pr)):.1f}")
    p(f"N*dm = {n_i*89:.4g} (printed 8.01e5)")
    Vc = math.pi * float(d_m) * float(n_c) / 60
    Vc_pr = math.pi * float(d_m) * 3438 / 60
    p(f"V_c = {Vc:.5f} m/s (with n_c=3438: {Vc_pr:.5f})")

    # C3: Reynolds number
    for lab, mu in (("printed mu_eff 1.11e-3", 1.11e-3), ("eq.(2) with printed inputs", float(mix_mu(Xm, mu_air_printed, mu_oil))), ("mu_air=1.94e-5", float(mix_mu(Xm, F('1.94e-5'), mu_oil)))):
        Re = float(rho_eff_pr) * Vc_pr * float(D_b) / mu
        p(f"C3 Re ({lab}) = {Re:.5g}; matches 1.85e4 at 3 s.f.: {round(Re, -2) == 18500}")

    # C4: force -> C_D, compare to digitised Fig. 18
    def area(tc):
        return float(D_b) * (math.pi * float(D_b) / 4 - tc)
    for tc in (6.98e-3, 3.5e-3, 7.0e-3, 10.0e-3):
        p(f"A(t_c={tc*1e3:.2f} mm) = {area(tc):.4e} m2")
    fig18 = {3.5: 0.1107, 7.0: 0.1373, 10.0: 0.1658}   # digitize.py output
    cds = {}
    for tc, Fn, A in ((3.5, 0.235, 2.73e-4), (7.0, 0.215, 1.99e-4)):
        cd = Fn / (0.5 * float(rho_eff_pr) * Vc_pr ** 2 * A)
        cds[tc] = cd
        p(f"C4 C_D(t_c={tc} mm) = {cd:.4f}; Fig.18 digitised {fig18[tc]:.4f}; |diff| = {abs(cd-fig18[tc]):.4f} -> {'agree' if abs(cd-fig18[tc]) <= 0.005 else 'DISAGREE'}")
        # alternative normalisations that one might suspect (half ball / half area)
        p(f"     alternatives: 2F -> {2*cd:.4f}; rho(X=0.07)={float(X_text*rho_oil+(1-X_text)*rho_air):.3f} -> {cd*float(rho_eff_pr)/float(X_text*rho_oil+(1-X_text)*rho_air):.4f}")
    p(f"C4 ratio C_D(7)/C_D(3.5) = {cds[7.0]/cds[3.5]:.6f}; exact 11739/9353 = {11739/9353:.6f}; Fig.18 ratio {fig18[7.0]/fig18[3.5]:.4f}")

    # C5: baseline configuration across figures/tables
    base = {
        'Table 7 (f~0.52, L/Db=1.66)': 0.187,
        'Table 8 (cage #1, t_c=6.98 mm)': 0.187,
        'Fig.13 digitised at L/Db=1.66': 0.1692,
        'Fig.19 digitised at N.dm=0.801e6': 0.1690,
        'Fig.18 digitised at t_c=7.0 mm': 0.1373,
        'eq.(3) from printed F=0.215 N, A=1.99e-4': cds[7.0],
    }
    for k, v in base.items():
        p(f"C5 {k}: {v:.4f}")
    vs = list(base.values())
    p(f"C5 spread max-min = {max(vs)-min(vs):.4f} -> {'inconsistent (>0.01)' if max(vs)-min(vs) > 0.01 else 'consistent'}")
    p(f"   Table 6 (L/Db=2.0) 0.250 vs Fig.13 linear interp between 1.90 (0.2176) and 2.219 (0.3006): {0.2176+(2.0-1.9)/(2.219-1.9)*(0.3006-0.2176):.4f}")
    print('\n'.join(out))


def controls():
    res = []
    # positive: realistic air viscosity -> within bound, exact reconstruction
    mu_a = F('1.96e-5')
    v = mix_mu(F('0.5'), mu_a, mu_oil)
    res.append(('pos: harmonic mean with Xm=0.5 is exact', v == 2 / (1 / mu_a + 1 / mu_oil)))
    res.append(('pos: realistic inputs -> in bound', in_bound(v, mu_a, mu_oil)))
    res.append(('pos: endpoints Xm=0 / 1', mix_mu(F(0), mu_a, mu_oil) == mu_a and mix_mu(F(1), mu_a, mu_oil) == mu_oil))
    # negative (error injection)
    res.append(('neg: mu_eff = 0.5*min flagged out of bound', not in_bound(F('0.5') * min(mu_a, mu_oil), mu_a, mu_oil)))
    res.append(('neg: printed 1.11e-3 vs printed inputs flagged', not in_bound(mu_eff_pr, mu_air_printed, mu_oil)))
    try:
        mix_mu(F(98), mu_a, mu_oil); ok = False
    except ValueError:
        ok = True
    res.append(('neg: Xm passed as 98 (percent) rejected', ok))
    # neg: wrong velocity (rpm instead of m/s) changes C_D by orders of magnitude
    cd_ok = 0.215 / (0.5 * 60.934 * 16.02118 ** 2 * 1.99e-4)
    cd_bad = 0.215 / (0.5 * 60.934 * 3438 ** 2 * 1.99e-4)
    res.append(('neg: rpm used as V_c gives C_D far from Fig.18', abs(cd_bad - 0.1373) > 0.1 and abs(cd_ok - 0.1373) < 0.005))
    for name, ok in res:
        print(('PASS ' if ok else 'FAIL ') + name)
    return all(ok for _, ok in res)


if __name__ == '__main__':
    main()
    print('--- controls ---')
    import sys
    sys.exit(0 if controls() else 1)
