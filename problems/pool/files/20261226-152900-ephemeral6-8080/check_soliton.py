"""独立复核 Benia, Ruggieri, Scapellato (Mathematics 2019, 7, 908) 中式 (22)-(23) 的孤子解。
直接代入原始复方程 (1)，不经过约化 ODE (16)-(17)。
(1): i w_t + w_xx + |w|^2 w + i eps (w_xxx + k1 |w|^2 w_x + k2 w^2 conj(w)_x) = 0
"""
import sympy as sp

t, x = sp.symbols('t x', real=True)
eps, k1, k2, c1, c2 = sp.symbols('epsilon k1 k2 c1 c2', real=True)

def residual_of(u, v):
    w = u + sp.I*v
    wc = u - sp.I*v
    W2 = u**2 + v**2
    R = (sp.I*sp.diff(w, t) + sp.diff(w, x, 2) + W2*w
         + sp.I*eps*(sp.diff(w, x, 3) + k1*W2*sp.diff(w, x) + k2*w**2*sp.diff(wc, x)))
    return sp.expand(R)

# ---- 1. 原文式 (22)-(23): c1 = eps, c2 = -1 ----
z = x - eps*t
S = sp.sech(z)
u = S*sp.cos(t) - S*sp.sin(t)
v = S*sp.sin(t) + S*sp.cos(t)
R = residual_of(u, v)
# w = sech(z)(1+i) e^{i t}; 除以 (1+i) e^{i t}
w_factor = (1+sp.I)*sp.exp(sp.I*t)
Rn = sp.simplify((R/w_factor).rewrite(sp.exp))
Rn = sp.simplify(Rn)
# 与手推式 -2i eps (k1+k2-3) sech^3 tanh 比较
cand = -2*eps*(k1+k2-3)*sp.sech(z)**3*sp.tanh(z)
diff_ = sp.simplify((Rn - sp.I*cand).rewrite(sp.exp))
print("R/((1+i)e^{it}) =", Rn)
print("R/((1+i)e^{it}) - (-2i eps)(k1+k2-3)sech^3 tanh =", diff_)

# 数值抽查 (不依赖化简)
import mpmath as mp
fR = sp.lambdify((t, x, eps, k1, k2), R, 'mpmath')
fC = sp.lambdify((t, x, eps, k1, k2), sp.I*cand*w_factor, 'mpmath')
mp.mp.dps = 30
cases = [
  ("原文直线 k2=k1-3 上 (1,-2)", 1, -2),
  ("Sasa-Satsuma 点 (9/2,3/2)", sp.Rational(9,2), sp.Rational(3,2)),
  ("Hirota 点 (3,0)", 3, 0),
  ("k1+k2=3 但不在 k2=k1-3 上 (1,2)", 1, 2),
  ("k1+k2=3, (0,3)", 0, 3),
  ("一般点 (2,5)", 2, 5),
]
for name, a, b in cases:
    vals = []
    for (tt, xx, ee) in [(0.3, 0.7, 0.5), (1.1, -0.4, 2.0), (2.0, 1.5, -0.8)]:
        r = fR(tt, xx, ee, float(a), float(b))
        c = fC(tt, xx, ee, float(a), float(b))
        vals.append((float(abs(r)), float(abs(r-c))))
    print(f"{name}: max|R| = {max(p[0] for p in vals):.3e}, max|R - 预测| = {max(p[1] for p in vals):.3e}")

# ---- 2. 正对照: 周期解 (19)-(20), c2 = c1 + eps[(k2-k1)+1] ----
u2 = sp.cos(x-c1*t)*sp.sin(c2*t) + sp.sin(x-c1*t)*sp.cos(c2*t)
v2 = sp.cos(x-c1*t)*sp.cos(c2*t) - sp.sin(x-c1*t)*sp.sin(c2*t)
R2 = residual_of(u2, v2)
R2s = sp.simplify(R2.subs(c2, c1 + eps*((k2-k1)+1)).rewrite(sp.exp))
print("周期解 (19)-(20) 在原文条件下残差:", R2s)
R2g = sp.simplify(R2.rewrite(sp.exp))
print("周期解一般 c2 的残差:", sp.factor(R2g))

# ---- 3. 负对照: 去掉 eps 项 (eps=0) 时 (22)-(23) 应为 NLS 孤子 ----
print("eps=0 时原文孤子残差:", sp.simplify(Rn.subs(eps, 0)))

