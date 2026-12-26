"""独立复算 Chen 等 2019, Mathematics 7(6):559 第 5 节的有限时间估计 T。
只用标准库。运行: python check_math7060559.py
"""
import math

p, k = 0.9, 0.6
d = (0.1, 0.6, 0.9)      # x1(0), y1(0), z1(0)
r = (0.5, 1.6, 1.9)      # x2(0), y2(0), z2(0)
e0 = [a + b for a, b in zip(r, d)]   # 式 (8)/(20): e = 响应 + 驱动
H = sum(x * x for x in e0)
G = math.gamma

def T_int(V0):            # 引理 1: V' <= -2k V^((1+p)/2)  ->  T = V0^((1-p)/2)/(k(1-p))
    return V0 ** ((1 - p) / 2) / (k * (1 - p))

def T_frac(a, V0, expo="a-(1+p)/2"):   # 式 (32)
    ex = a - (1 + p) / 2 if expo == "a-(1+p)/2" else (a - 1 + p) / 2
    inner = V0 ** ex * G(2) / (k * G(2 + a)) * G((1 - p) / 2) * G(1 + a) / G(a + (1 - p) / 2)
    return inner ** (1 / a)

print("e(0) =", e0, " H =", H)
print("== 原文报告: 18.9501 (alpha=1), 19.2284 (0.96), 19.6110 (0.9)")
print("V(0)=H        : T_int =", round(T_int(H), 4), " T_frac(1) =", round(T_frac(1, H), 4))
for a in (0.96, 0.9):
    print(f"   alpha={a}: (32) 读作 H^(a-(1+p)/2): {T_frac(a, H):.4f};  读作 H^((a-1+p)/2): {T_frac(a, H, 'other'):.4f}")
print("V(0)=H/2 (式 12/23 字面) : T_int =", round(T_int(H / 2), 4))
print("逐分量 V_i=e_i^2/2       :", [round(T_int(x * x / 2), 4) for x in e0])
print("逐分量 V_i=e_i^2         :", [round(T_int(x * x), 4) for x in e0])
print("图 4 范围: T(0.8) =", round(T_frac(0.8, H), 4), " T(0.89) =", round(T_frac(0.89, H), 4))
mono = [T_frac(0.8 + i * 0.001, H) for i in range(201)]
print("alpha in [0.8,1] 上 (32) 单调递减:", all(x > y for x, y in zip(mono, mono[1:])))

# 负对照 / 错误注入：误差若定义为 x2-x1（同步而非反同步），T 值是否会变？
e_sync = [a - b for a, b in zip(r, d)]
print("错误注入 e=x2-x1: H =", round(sum(x*x for x in e_sync), 4), " T_int =", round(T_int(sum(x*x for x in e_sync)), 4))

# 整数阶精确解：e' = -e - k e^p，令 w=e^(1-p)，w' = -(1-p)(w+k)
def t_exact(x0):
    w0 = x0 ** (1 - p)
    return math.log((w0 + k) / k) / (1 - p)
print("整数阶精确到零时间:", [round(t_exact(x), 4) for x in e0])

# Caputo 分数阶 ABM 预估-校正（Diethelm, Ford, Freed 2002），标量方程逐分量独立
def f(e):
    return -e - k * math.copysign(abs(e) ** p, e)

def abm(alpha, x0, h, tend):
    n = int(round(tend / h))
    y = [x0]; fy = [f(x0)]
    ga1, ga2 = G(alpha + 1), G(alpha + 2)
    b = [((j + 1) ** alpha - j ** alpha) for j in range(n + 1)]
    for m in range(n):            # 求 y_{m+1}
        # 预估
        sp = 0.0
        for j in range(m + 1):
            sp += b[m - j] * fy[j]
        yp = x0 + h ** alpha / ga1 * sp
        # 校正
        a0 = m ** (alpha + 1) - (m - alpha) * (m + 1) ** alpha
        sc = a0 * fy[0]
        for j in range(1, m + 1):
            q = m + 1 - j
            sc += ((q + 1) ** (alpha + 1) - 2 * q ** (alpha + 1) + (q - 1) ** (alpha + 1)) * fy[j]
        yn = x0 + h ** alpha / ga2 * (f(yp) + sc)
        y.append(yn); fy.append(f(yn))
    return y

def at(y, h, t):
    return y[int(round(t / h))]

import sys
if "--sim" in sys.argv:
    # 正对照：alpha=1 时 ABM 应给出接近精确解的过零时间
    for h in (0.01,):
        y = abm(1.0, e0[2], h, 12)
        tz = next((i * h for i, v in enumerate(y) if v < 1e-6), None)
        ex5 = ((e0[2] ** (1 - p) + k) * math.exp(-(1 - p) * 5) - k) ** (1 / (1 - p))
        print(f"正对照 alpha=1, h={h}: e3(5)={at(y,h,5):.6f}（精确 {ex5:.6f}），e3 首次 <1e-6 于 t={tz:.2f}；精确到零 {t_exact(e0[2]):.4f}")
    for alpha, Tc in ((0.96, T_frac(0.96, H)), (0.9, T_frac(0.9, H))):
        for h in (0.02, 0.01):
            y = abm(alpha, e0[2], h, 30)
            neg = next((i * h for i, v in enumerate(y) if v < 1e-6), None)
            print(f"alpha={alpha}, h={h}: e3(T={Tc:.4f})={at(y,h,Tc):.6f}, e3(10)={at(y,h,10):.6f}, e3(20)={at(y,h,20):.6f}, e3(30)={at(y,h,30):.6f}, 首次<1e-6: {neg}")
