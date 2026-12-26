# -*- coding: utf-8 -*-
"""Independent re-check of record legacy-6bc6b683131e (Reggia 2024, Front. Phys. 12:1388397).

Written from the paper's equations only; does not import or run the original record's script.
Complex fields are stored as pairs (real r-space part, imaginary t-space part) and the paper's
"reduction" operators (Eqs. 2.4-2.6) are implemented literally:
    div C  = div_x Cx + i (1/c) div_t Ct
    curl C = curl_x Cx + i (1/c) curl_t Ct
Run: python check.py   (needs sympy). Exit code 0 only if every check and control behaves
as stated in criteria.md.
"""
import sys
from fractions import Fraction as F
import sympy as sp

x1, x2, x3, t1, t2, t3, t = sp.symbols('x1 x2 x3 t1 t2 t3 t', real=True)
X = (x1, x2, x3)
T = (t1, t2, t3)
c, mu0, eps0, n, E0, w, k, rho0, J0 = sp.symbols('c mu0 eps0 n E0 omega k rho0 J0', positive=True)

results = []


def record(name, ok, detail):
    results.append((name, bool(ok), detail))
    print(('PASS ' if ok else 'FAIL ') + name + ' :: ' + detail)


def div(v, vars_):
    return sp.simplify(sum(sp.diff(v[i], vars_[i]) for i in range(3)))


def curl(v, vars_):
    a, b, cc = vars_
    return [sp.simplify(sp.diff(v[2], b) - sp.diff(v[1], cc)),
            sp.simplify(sp.diff(v[0], cc) - sp.diff(v[2], a)),
            sp.simplify(sp.diff(v[1], a) - sp.diff(v[0], b))]


def lap(f, vars_):
    return sum(sp.diff(f, v, 2) for v in vars_)


def zero_vec(v):
    return all(sp.simplify(e) == 0 for e in v)


# ---------------- A1: Eq. 5.8 vs Eq. 5.10 ----------------
def a1(nval):
    r58 = 1 / nval ** 2          # (v_x/c)^2 from Eq. 5.8, v_x = c/n
    r510 = 1 - 1 / nval ** 2     # (v_x/c)^2 from Eq. 5.10
    return r58, r510

r58, r510 = a1(F(3, 2))
record('A1 glass n=3/2', (r58, r510) == (F(4, 9), F(5, 9)), f'5.8 -> {r58}, 5.10 -> {r510}, diff {r510 - r58}')
sol = sp.solve(sp.Eq(1 / n ** 2, 1 - 1 / n ** 2), n)
record('A1 equality set', sol == [sp.sqrt(2)], f'positive solutions of 1/n^2 = 1-1/n^2: {sol}')
bad = [(p, q) for q in range(1, 201) for p in range(q + 1, 401) if a1(F(p, q))[0] == a1(F(p, q))[1]]
record('A1 rationals p/q (q<=200,p<=400) never equal', bad == [], f'{len(bad)} rational coincidences')
# positive control (error injection): n = sqrt(2) must be reported equal
e58, e510 = 1 / sp.sqrt(2) ** 2, 1 - 1 / sp.sqrt(2) ** 2
record('A1 control n=sqrt2 detected equal', sp.simplify(e58 - e510) == 0, f'{e58} vs {e510}')
for nv in (F(2), F(12, 5), F(17, 5)):
    a, b = a1(nv)
    print(f'     n={nv}: 5.8 {a}, 5.10 {b}, diff {b - a}')

# ---------------- A3: decoupling and pure t-space wave in medium ----------------
# Medium equations 5.4 with reduction operators, eps*mu = n^2/c^2, no sources.
epsmu = n ** 2 / c ** 2


def medium_residuals(Ex, Et, Bx, Bt):
    res = {}
    res['5.4a re'] = div(Ex, X)
    res['5.4a im'] = div(Et, T) / c
    res['5.4c re'] = div(Bx, X)
    res['5.4c im'] = div(Bt, T) / c
    cE_x, cE_t = curl(Ex, X), [e / c for e in curl(Et, T)]
    cB_x, cB_t = curl(Bx, X), [e / c for e in curl(Bt, T)]
    res['5.4b re'] = [sp.simplify(cE_x[i] + sp.diff(Bx[i], t)) for i in range(3)]
    res['5.4b im'] = [sp.simplify(cE_t[i] + sp.diff(Bt[i], t)) for i in range(3)]
    res['5.4d re'] = [sp.simplify(cB_x[i] - epsmu * sp.diff(Ex[i], t)) for i in range(3)]
    res['5.4d im'] = [sp.simplify(cB_t[i] - epsmu * sp.diff(Et[i], t)) for i in range(3)]
    # wave eqs 5.6/5.7 (reduction Laplacian has 1/c^2 on t-part; 5.7 is written multiplied by c^2)
    res['5.7a'] = [sp.simplify(lap(Et[i], T) - epsmu * c ** 2 * sp.diff(Et[i], t, 2)) for i in range(3)]
    res['5.7b'] = [sp.simplify(lap(Bt[i], T) - epsmu * c ** 2 * sp.diff(Bt[i], t, 2)) for i in range(3)]
    return res


def all_zero(res):
    for v in res.values():
        vv = v if isinstance(v, list) else [v]
        if any(sp.simplify(e) != 0 for e in vv):
            return False
    return True

ph = n * w * t1 - w * t   # t1 and clock t treated as independent variables (as in the record's witness)
Z = [0, 0, 0]
Et = [0, E0 * sp.sin(ph), 0]
Bt = [0, 0, (n / c) * E0 * sp.sin(ph)]
res = medium_residuals(Z, Et, Z, Bt)
record('A3 pure t-space wave satisfies 5.4a-d, 5.7a,b', all_zero(res), 'all residuals simplify to 0')
# decoupling: real parts of 5.4 contain only (Ex,Bx); imaginary only (Et,Bt) -- check structurally
f = sp.Function
Exg = [f('ex%d' % i)(*X, *T, t) for i in range(3)]
Etg = [f('et%d' % i)(*X, *T, t) for i in range(3)]
Bxg = [f('bx%d' % i)(*X, *T, t) for i in range(3)]
Btg = [f('bt%d' % i)(*X, *T, t) for i in range(3)]
rg = medium_residuals(Exg, Etg, Bxg, Btg)
def mentions(expr_list, funcs):
    exprs = expr_list if isinstance(expr_list, list) else [expr_list]
    names = {str(g.func) for g in funcs}
    return any(str(a.func) in names for e in exprs for a in sp.sympify(e).atoms(sp.Function))
dec = all(not mentions(v, Etg + Btg) for kk, v in rg.items() if kk.endswith('re')) and \
      all(not mentions(v, Exg + Bxg) for kk, v in rg.items() if kk.endswith('im'))
record('A3 real/imag parts of 5.4 fully decoupled', dec, 'no r-space field enters a t-space equation or vice versa')
# negative control: wrong B_t amplitude 1/c must fail
res_bad = medium_residuals(Z, Et, Z, [0, 0, (1 / c) * E0 * sp.sin(ph)])
record('A3 control wrong amplitude detected', not all_zero(res_bad),
       f"5.4b im z residual = {sp.simplify(res_bad['5.4b im'][2])}")

# ---------------- A4 (new): Eq. 5.7a with the paper's own Sect. 4 rule dt_vec/dt = omega_hat ----------------
# Plane wave phase phi = k.x - Omega.tvec, Et = E0 sin(phi). Along Eq. 4.7, d phi/dt = -Omega . (d tvec/dt).
Om = sp.symbols('Omega', positive=True)
def a4_residual(speed):
    # speed = |d tvec / dt| (Eq. 3.4 requires speed = 1); direction = omega_hat
    s = sp.symbols('s', real=True)
    phi = s                                  # generic phase value
    lhs = -Om ** 2 * sp.sin(phi)            # lap_t of sin(Omega_hat.tvec*Omega)
    dphidt = -Om * speed
    rhs = n ** 2 * (-(dphidt ** 2) * sp.sin(phi))   # eps mu c^2 d^2/dt^2 = n^2 d^2/dt^2
    return sp.factor(sp.simplify(lhs - rhs) / sp.sin(phi))

r_rule = a4_residual(1)
record('A4 Sect.4 rule: residual of 5.7a', sp.simplify(r_rule - (n ** 2 - 1) * Om ** 2) == 0,
       f'residual/sin(phi) = {r_rule}  (zero only for n = 1)')
record('A4 control vacuum n=1 residual 0', sp.simplify(r_rule.subs(n, 1)) == 0, 'n=1 -> 0')
r_inj = a4_residual(1 / n)
record('A4 control speed 1/n (violates Eq. 3.4) residual 0', sp.simplify(r_inj) == 0,
       f'residual = {sp.simplify(r_inj)}; so v_t = c/n needs |dtvec|/dt = 1/n, not Eq. 3.4')

# ---------------- B1: duality Eq. 2.8 ----------------
# Eq 2.8: E' = cB, B' = -E/c, rho' = i rho, J' = iJ.  Real part of B' = -Ex/c.
# static point-like uniform charge witness: Ex = rho0/(3 eps0) x, Bt = rho0/(3 eps0) tvec, Bx = Et = 0, J = 0
Ex_s = [rho0 / (3 * eps0) * xi for xi in X]
Bt_s = [rho0 / (3 * eps0) * ti for ti in T]
chk = sp.simplify(div(Ex_s, X) - rho0 / eps0) == 0 and sp.simplify(div(Bt_s, T) - rho0 / eps0) == 0
record('B1 witness satisfies 2.12a & 2.13c', chk, 'div_x Ex = rho/eps0, div_t Bt = rho/eps0')
Bpx = [-e / c for e in Ex_s]
dBp = sp.simplify(div(Bpx, X).subs(eps0, 1 / (mu0 * c ** 2)))
record('B1 div_x Bprime_x = -c mu0 rho', sp.simplify(dBp + c * mu0 * rho0) == 0, f'div_x B\'_x = {dBp}')
num = dBp.subs({rho0: 6, mu0: sp.Rational(1, 2 * 9), c: 3})   # eps0 = 2, c = 3 -> mu0 = 1/(eps0 c^2) = 1/18
record('B1 numeric (rho0=6, eps0=2, c=3)', num == -1, f'= {num}')
# steady current witness J = (0,0,J0), Bx = (mu0/2) J x xvec, Et = -(1/(2 eps0)) J x tvec
Jv = [0, 0, J0]
cross = lambda a, b: [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
Bx_j = [mu0 / 2 * e for e in cross(Jv, list(X))]
Et_j = [-1 / (2 * eps0) * e for e in cross(Jv, list(T))]
ok_212d = zero_vec([curl(Bx_j, X)[i] - mu0 * Jv[i] for i in range(3)])
ok_213b = zero_vec([curl(Et_j, T)[i] + Jv[i] / eps0 for i in range(3)])
record('B1 current witness satisfies 2.12d & 2.13b', ok_212d and ok_213b, 'static, rho = 0')
# E'_x = c * Bx ; Faraday real part requires curl_x E'_x = -dB'_x/dt = 0 (B'_x = -Ex/c = 0 here)
cEp = [sp.simplify(c * e) for e in curl(Bx_j, X)]
record('B1 curl_x Eprime_x = c mu0 J != 0', sp.simplify(cEp[2] - c * mu0 * J0) == 0,
       f'curl_x E\'_x = {cEp}; numeric J0=9,eps0=2,c=3: {cEp[2].subs({J0: 9, mu0: sp.Rational(1, 18), c: 3})}')

# ---------------- B2: second continuity equation from Eq. 2.13b + 2.13c ----------------
rho = sp.Function('rho')(*X, *T, t)
Jg = [sp.Function('J%d' % i)(*X, *T, t) for i in range(3)]
Btf = [sp.Function('BT%d' % i)(*X, *T, t) for i in range(3)]
def second_continuity(sign):
    # Eq 2.13b: curl_t Et = sign*(1/eps0) J - c dBt/dt; take div_t (div curl = 0), use 2.13c div_t Bt = rho/eps0
    # 0 = sign*(1/eps0) div_t J - c d/dt(div_t Bt)  [assumes d/dt commutes with d/dt_j]
    expr = sign / eps0 * div(Jg, T) - c * sp.diff(rho / eps0, t)
    return sp.simplify(expr * eps0)
sc = second_continuity(-1)
record('B2 derived relation', sp.simplify(sc + (div(Jg, T) + c * sp.diff(rho, t))) == 0,
       f'0 = {sc}  i.e. (1/c) div_t J + d rho/dt = 0')
# example: rho = rho0 sin(k x1 - w t), J = (w/k) rho e1 (no t-space dependence)
rh = rho0 * sp.sin(k * x1 - w * t)
Je = [w / k * rh, 0, 0]
r_cont = sp.simplify(div(Je, X) + sp.diff(rh, t))
t_cont = sp.simplify(div(Je, T) / c + sp.diff(rh, t))
val = t_cont.subs({rho0: 6, w: 6}).subs(sp.cos(k * x1 - 6 * t), sp.Rational(4, 5))
record('B2 example: r-continuity 0, t-continuity nonzero', r_cont == 0 and val == sp.Rational(-144, 5),
       f'r: {r_cont}; t: {t_cont}; at rho0=6,w=6,cos=4/5 -> {val}')
# negative control: flip sign of J term in 2.13b
sc_bad = second_continuity(+1)
record('B2 control sign flip changes relation', sp.simplify(sc_bad - (div(Jg, T) - c * sp.diff(rho, t))) == 0,
       f'flipped -> 0 = {sc_bad}')

# ---------------- C1: plane wave Eq. 4.4 with Eq. 4.1a ----------------
kv = sp.symbols('kk', positive=True)
def c1_ratio(cos_theta, independent=False):
    # E = E0 e^{i phi}, phi = k.x - w.tvec, |w| = c k. LHS of 4.1a = -k^2 E (Eq. 4.6).
    lhs = -kv ** 2
    if independent:
        dphidt = 0
    else:
        dphidt = -(c * kv) * cos_theta   # -w . u_hat with |u_hat| = 1
    rhs = -(dphidt ** 2) / c ** 2
    return sp.simplify(rhs / lhs)
record('C1 independent variables: RHS/LHS', c1_ratio(None, True) == 0, 'ratio 0 -> not a solution')
record('C1 fixed u_hat, cos=3/5', c1_ratio(sp.Rational(3, 5)) == sp.Rational(9, 25), f'ratio {c1_ratio(sp.Rational(3, 5))}')
record('C1 control cos=1 (Eq. 4.7 choice)', c1_ratio(1) == 1, 'ratio 1 -> solution')

# ---------------- D1: Eq. 3.17 at rest ----------------
vx, vtau = sp.symbols('v_x v_tau', nonnegative=True)
s317 = sp.solve(sp.Eq(vx ** 2 + vtau ** 2, c ** 2).subs(vx, 0), vtau)
record('D1 Eq. 3.17 with v_x = 0', s317 == [c], f'v_tau = {s317}')

# ---------------- E1: Fresnel normal incidence ----------------
def R(er, mr):
    nn = sp.sqrt(er * mr)
    Zr = sp.sqrt(sp.Rational(mr) / sp.Rational(er))   # relative impedance
    return nn, sp.nsimplify(((Zr - 1) / (Zr + 1)) ** 2)
n1, R1 = R(sp.Rational(9, 4), 1)
n2, R2 = R(sp.Rational(16, 9), sp.Rational(81, 64))
n3, R3 = R(sp.Rational(3, 2), sp.Rational(3, 2))
record('E1 control nonmagnetic n=3/2 -> R=1/25', n1 == sp.Rational(3, 2) and R1 == sp.Rational(1, 25), f'n={n1}, R={R1}')
record('E1 eps_r=16/9, mu_r=81/64 -> R=25/3481', n2 == sp.Rational(3, 2) and R2 == sp.Rational(25, 3481),
       f'n={n2}, R={R2} = {float(R2):.6%}')
record('E1 impedance matched -> R=0', R3 == 0, f'n={n3}, R={R3}')

fails = [r for r in results if not r[1]]
print(f'\n{len(results) - len(fails)}/{len(results)} checks behaved as expected')
sys.exit(1 if fails else 0)
