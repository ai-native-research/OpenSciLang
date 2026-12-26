"""检查控制器 (21)/(27) 代入误差系统 (20)/(26) 后是否得到 -e - k e^p（随机数代入）。"""
import random
random.seed(1)
k, p = 0.6, 0.9
def res(fracform):
    s, r, g, s1, r1, g1 = [random.uniform(1, 30) for _ in range(6)]
    x1, y1, z1, x2, y2, z2 = [random.uniform(0.1, 3) for _ in range(6)]
    e1, e2, e3 = x2 + x1, y2 + y1, z2 + z1
    if not fracform:   # 式 (21)
        u1 = -s1*(y2-x2) - s*(y1-x1) - e1 - k*e1**p
        u2 = -r1*x2 - r*x1 + x2*z2 + x1*z1 - k*e2**p
        u3 = g1*z2 + g*z1 - x2*y2 - x1*y1 - e3 - k*e3**p
    else:              # 式 (27) 原样
        u1 = -s1*y2 + s*x2 - s*y1 + s1*x2 - e1 - k*e1**p
        u2 = x2*z2 + x1*z1 - r1*x2 - r*x1 - k*e2**p
        u3 = -x2*y2 - x1*y1 + g1*z2 + g*z2 - e3 - k*e3**p
    # 误差系统 (20)=(26) 右端
    d1 = s1*(y2-x2) + s*(y1-x1) + u1
    d2 = r1*x2 + r*x1 - x2*z2 - x1*z1 - e2 + u2
    d3 = x2*y2 + x1*y1 - g1*z2 - g*z1 + u3
    want = [-e1 - k*e1**p, -e2 - k*e2**p, -e3 - k*e3**p]
    resid = [a - b for a, b in zip((d1, d2, d3), want)]
    return resid, [s*(x2-x1), 0.0, g*(z2-z1)]
for ff in (False, True):
    rs, pred = res(ff)
    print("式(27)" if ff else "式(21)", "残差:", [round(v, 6) for v in rs], " 预测残差 σ(x2-x1),0,γ(z2-z1):", [round(v, 6) for v in pred] if ff else "-")
