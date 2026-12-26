"""复算 Energies 2024, 17, 5089 式 (14) 的行距 D，并做正、负对照（错误注入）。
只用标准库。运行：python -I spacing.py"""
from math import radians, degrees, sin, cos, tan, asin, atan

def D_eq14(Hc, beta, phi, delta0):
    """式 (14): D = Hc sin(beta) / tan[asin(cos(phi - delta0))]，角度为度。"""
    a = asin(cos(radians(phi - delta0)))
    return Hc * sin(radians(beta)) / tan(a), degrees(a)

def Hcsh_eq5(Hc, beta, D, alpha, gs=0.0, gc=0.0):
    """式 (5) 第二排影高，正午 gs=gc=0。"""
    b = radians(beta); a = radians(alpha)
    return Hc * (1 - (D + Hc*cos(b)) / (Hc*cos(b) + Hc*sin(b)*cos(radians(gs-gc))/tan(a)))

Hc, beta = 2.12, 20.0
phi = 32 + 6/60          # 32°6′N，第 7 页 / 文献[16]第 4 页
d0 = -23.45              # 文献[16]第 3 页
D, alpha = D_eq14(Hc, beta, phi, d0)
print(f"主算例 phi=32.1, delta0=-23.45: alpha={alpha:.4f} deg, D={D:.5f} m, 两位小数 {D:.2f}")
print(f"式(5) 在 D=1.05 m 处的正午影高 = {Hcsh_eq5(Hc,beta,1.05,alpha)*1000:.2f} mm")
print(f"式(5) 在 D={D:.5f} m 处的正午影高 = {Hcsh_eq5(Hc,beta,D,alpha)*1000:.4f} mm (应为 0)")

print("\n替代解释扫描：")
for p, dd, tag in [(32.1,-23.45,'论文参数'),(32.1,-23.44,'delta0=-23.44'),(32.1,-23.5,'delta0=-23.5'),
                   (32.0,-23.45,'phi=32.0'),(32.06,-23.45,'phi=32.06 (32°6′误作32.06°)'),
                   (32.1,-23.0,'delta0=-23.0'),(32.1,-23.45-0.0,'同主算例')]:
    v,_=D_eq14(Hc,beta,p,dd); print(f"  {tag:32s} D={v:.5f} -> {v:.2f}")
# 求 D=1.055 的临界纬度
lo,hi=31.0,33.0
for _ in range(60):
    m=(lo+hi)/2
    if D_eq14(Hc,beta,m,d0)[0]<1.055: lo=m
    else: hi=m
print(f"  D<1.055 m (四舍五入为 1.05) 需要 phi < {lo:.4f} deg")
lo,hi=-30.0,-20.0
for _ in range(60):
    m=(lo+hi)/2
    if D_eq14(Hc,beta,phi,m)[0]<1.055: hi=m
    else: lo=m
print(f"  或 delta0 > {hi:.4f} deg (phi=32.1)")
Hcrit = 1.055*tan(radians(alpha))/sin(radians(beta))
print(f"  或 Hc < {Hcrit:.4f} m (phi=32.1, delta0=-23.45)")

print("\n正对照：已知解析算例 phi-delta0 = 45 deg -> alpha=45 deg, tan=1, D=Hc sin(beta)")
v,a=D_eq14(1.0,30.0,21.55,-23.45); print(f"  Hc=1,beta=30: D={v:.6f} (应 0.5), alpha={a:.4f} (应 45)")
assert abs(v-0.5)<1e-12
print("正对照：文献[16]同参数（H=2.12, beta=20, 32°6′N）与本文共用同一公式，复算值相同 =", round(D,5))

print("\n负对照（错误注入）：")
inj = {
 '把 32°6′ 当 32.6°': D_eq14(Hc,beta,32.6,d0)[0],
 'delta0 取 +23.45（夏至）': D_eq14(Hc,beta,phi,23.45)[0],
 '用 sin 代 tan': Hc*sin(radians(beta))/sin(radians(alpha)),
 '漏掉 sin(beta)（Hc/tan alpha）': Hc/tan(radians(alpha)),
 '用 cos(beta) 代 sin(beta)': Hc*cos(radians(beta))/tan(radians(alpha)),
}
for k,v in inj.items():
    flag = '可检出' if abs(round(v,2)-1.05)>=0.01 else '未检出'
    print(f"  {k:30s} D={v:.4f} -> {v:.2f}  与 1.05 比较: {flag}")
