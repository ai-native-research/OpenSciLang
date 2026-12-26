"""(a) 核对实方程组 (2)-(3) 是否等价于复方程 (1)；
(b) 把孤子 (22)-(23) 代入 (2)-(3)（排除"只在方程组形式下成立"的解释）；
(c) 手推的带载波亮孤子族 w = A sech(B(x-ct)) exp(i(kap x - Om t)) 的条件，代入式 (1) 数值核验。"""
import sympy as sp, mpmath as mp
t, x = sp.symbols('t x', real=True)
eps, k1, k2 = sp.symbols('epsilon k1 k2', real=True)
U = sp.Function('u', real=True)(t, x); V = sp.Function('v', real=True)(t, x)

def eq1(u, v):
    w = u + sp.I*v; wc = u - sp.I*v; W2 = u**2 + v**2
    return (sp.I*sp.diff(w, t) + sp.diff(w, x, 2) + W2*w
            + sp.I*eps*(sp.diff(w, x, 3) + k1*W2*sp.diff(w, x) + k2*w**2*sp.diff(wc, x)))

def eq2(u, v):
    D = sp.diff
    return D(u,t) + D(v,x,2) + (u**2+v**2)*v + eps*(D(u,x,3) + k1*(u**2+v**2)*D(u,x) + k2*((u**2-v**2)*D(u,x) + 2*u*v*D(v,x)))
def eq3(u, v):
    D = sp.diff
    return D(v,t) - D(u,x,2) - (u**2+v**2)*u + eps*(D(v,x,3) + k1*(u**2+v**2)*D(v,x) + k2*((v**2-u**2)*D(v,x) + 2*u*v*D(u,x)))

R1 = sp.expand(eq1(U, V))
E2 = sp.expand(eq2(U, V)); E3 = sp.expand(eq3(U, V))
# 把 u, v 及其各阶导数换成实符号，再取实部虚部
atoms = sorted((R1.atoms(sp.Derivative) | E2.atoms(sp.Derivative) | E3.atoms(sp.Derivative)), key=str)
jet = {a: sp.Symbol('J%d' % i, real=True) for i, a in enumerate(atoms)}
jet[U] = sp.Symbol('U0', real=True); jet[V] = sp.Symbol('V0', real=True)
R1j, E2j, E3j = (sp.expand(e.xreplace(jet)) for e in (R1, E2, E3))
print("(a) Im(1) - (2) =", sp.simplify(sp.im(R1j) - E2j))
print("(a) -Re(1) - (3) =", sp.simplify(-sp.re(R1j) - E3j))

# (b) 孤子代入 (2)-(3)
z = x - eps*t; S = sp.sech(z)
u = S*sp.cos(t) - S*sp.sin(t); v = S*sp.sin(t) + S*sp.cos(t)
f2 = sp.lambdify((t, x, eps, k1, k2), eq2(u, v), 'mpmath')
f3 = sp.lambdify((t, x, eps, k1, k2), eq3(u, v), 'mpmath')
mp.mp.dps = 30
for name, a, b in [("(1,-2) 在 k2=k1-3 上", 1, -2), ("(9/2,3/2) 在 k2=k1-3 上", 4.5, 1.5), ("(3,0)", 3, 0), ("(1,2) k1+k2=3", 1, 2)]:
    m = max(max(abs(f2(tt, xx, ee, a, b)), abs(f3(tt, xx, ee, a, b))) for tt, xx, ee in [(0.3,0.7,0.5),(1.1,-0.4,2.0),(2.0,1.5,-0.8)])
    print(f"(b) 方程组 (2)-(3), {name}: max 残差 = {float(m):.3e}")

# (c) 手推条件:
#   B^2/A^2 = (k1+k2)/6, c = 2 kap + eps B^2 - 3 eps kap^2,
#   Om = kap^2 - eps kap^3 - B^2 (1 - 3 eps kap),
#   1 - (k1+k2)/3 + 2 eps kap k2 = 0
def family_residual(e, a1, a2, Bv, kapv, pts):
    Av = mp.sqrt(6*Bv**2/(a1+a2))
    cv = 2*kapv + e*Bv**2 - 3*e*kapv**2
    Omv = kapv**2 - e*kapv**3 - Bv**2*(1 - 3*e*kapv)
    w = Av*sp.sech(Bv*(x - cv*t))*sp.exp(sp.I*(kapv*x - Omv*t))
    wc = Av*sp.sech(Bv*(x - cv*t))*sp.exp(-sp.I*(kapv*x - Omv*t))
    W2 = Av**2*sp.sech(Bv*(x - cv*t))**2
    R = (sp.I*sp.diff(w, t) + sp.diff(w, x, 2) + W2*w
         + sp.I*e*(sp.diff(w, x, 3) + a1*W2*sp.diff(w, x) + a2*w**2*sp.diff(wc, x)))
    f = sp.lambdify((t, x), R, 'mpmath')
    return max(abs(f(tt, xx)) for tt, xx in pts), (Av, cv, Omv)

pts = [(0.3, 0.7), (1.1, -0.4), (2.0, 1.5), (-0.7, 2.2)]
e = mp.mpf('0.5')
print("(c) 原文直线 k2=k1-3 上取 kap = 1/(3 eps):")
for a1 in [mp.mpf(2), mp.mpf('4.5'), mp.mpf(5)]:
    a2 = a1 - 3
    kapv = (a1 + a2 - 3)/(6*e*a2)
    r, (Av, cv, Omv) = family_residual(e, a1, a2, mp.mpf('0.8'), kapv, pts)
    print(f"   k1={float(a1)}, k2={float(a2)}: kap={float(kapv):.6f} (1/(3eps)={float(1/(3*e)):.6f}), A={float(Av):.6f}, c={float(cv):.6f}, Om={float(Omv):.6f}, max|R|={float(r):.2e}")
# 负对照: 直线上 k1=2 但取 kap = 0（即原文无载波形式, 自由 A,B）
r, _ = family_residual(e, mp.mpf(2), mp.mpf(-1), mp.mpf('0.8'), mp.mpf(0), pts)
print(f"(c) 负对照 k1=2,k2=-1, kap=0: max|R|={float(r):.3e} (应非零)")
# 负对照: 错一点 kap
r, _ = family_residual(e, mp.mpf('4.5'), mp.mpf('1.5'), mp.mpf('0.8'), 1/(3*e) + mp.mpf('0.01'), pts)
print(f"(c) 负对照 k1=4.5, kap=1/(3eps)+0.01: max|R|={float(r):.3e} (应非零)")
# 不在原文直线上的点: 一般公式 kap = (k1+k2-3)/(6 eps k2)
print("(c) 不在 k2=k1-3 上，用一般公式 kap=(k1+k2-3)/(6 eps k2):")
for a1, a2 in [(mp.mpf(2), mp.mpf(5)), (mp.mpf(-1), mp.mpf(2)), (mp.mpf(1), mp.mpf(2))]:
    kapv = (a1 + a2 - 3)/(6*e*a2)
    r, (Av, cv, Omv) = family_residual(e, a1, a2, mp.mpf('1.3'), kapv, pts)
    print(f"   k1={float(a1)}, k2={float(a2)}: kap={float(kapv):.6f}, A={float(Av):.6f}, max|R|={float(r):.2e}")
