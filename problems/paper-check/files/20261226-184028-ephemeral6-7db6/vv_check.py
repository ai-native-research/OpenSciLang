"""独立复算：U(DOTA)(H2O) 文中 169/427 cm^-1 与 2.3/1.7 muB 能否给出图 4a 的从头算 chi。
只用 numpy/scipy 和 CODATA 常数；图 4a 数值为本记录作者从出版版 PDF 自行数字化（dig2.py）。"""
import numpy as np
from scipy.constants import N_A, physical_constants as pc, k, h, c, mu_0
muB = pc['Bohr magneton'][0]           # J/T
cm1 = h*c*100                          # J per cm^-1
# SI 摩尔磁化率 chi = mu0 N_A dM/dB, 单位 m^3/mol；报告单位 1e-8 m^3/mol
def vv0(m, d):   # 两能级、T=0 的 Van Vleck: chi = 2 mu0 N_A (m muB)^2 / Delta
    return 2*mu_0*N_A*(m*muB)**2/(d*cm1)/1e-8
def vvT(m, d, T, levels=(0,169,427)):  # chi(T) = 2 mu0 N_A m^2 (p0 - pn)/Delta, 三能级 Boltzmann
    E = np.array(levels)*cm1; p = np.exp(-E/(k*T)); p/=p.sum()
    n = list(levels).index(d)
    return vv0(m, d)*(p[0]-p[n])
def numeric(m, d, T, B=1e-3, levels=(0,169,427), axis_pair=(0,1)):
    """正对照：数值对角化塞曼哈密顿量，chi = mu0 N_A <M>/B，不用微扰公式。"""
    E = np.diag(np.array(levels, float)*cm1)
    H = E.copy(); i, j = axis_pair
    H[i, j] = H[j, i] = -m*muB*B
    w, v = np.linalg.eigh(H)
    dH = np.zeros_like(H); dH[i, j] = dH[j, i] = -m*muB
    M = -np.array([v[:, a] @ dH @ v[:, a] for a in range(len(w))])
    p = np.exp(-(w-w.min())/(k*T)); p /= p.sum()
    return mu_0*N_A*(p@M)/B/1e-8
# 常数正对照：S=1/2,g=2 的居里常数应为 0.3751 cm^3 K/mol
C_cgs = N_A*4*(muB**2)*0.75/(3*k)*mu_0/(4*np.pi*1e-6)
print('Curie constant S=1/2 g=2 (cm3 K/mol) =', round(C_cgs, 4))
# 图 4a 从头算点（自行数字化；2 K 处 2/5/10 K 三点重叠取其合并质心，标为 "2"）
fig = {'x': {2:19.60, 25:19.58, 50:19.29, 100:16.63, 150:13.44, 200:10.95, 260:8.81},
       'y': {2:3.99, 25:3.99, 50:3.97, 100:3.72, 150:3.43, 200:3.20, 260:3.04}}
print('\n[1] T->0 两能级估算 vs 图 4a')
for ax, m, d in (('x', 2.3, 169), ('y', 1.7, 427)):
    lo, hi = vv0(m-0.05, d), vv0(m+0.05, d)
    print(f' chi_{ax}: {vv0(m,d):.2f}  (m 舍入区间 {lo:.2f}-{hi:.2f})  numeric={numeric(m,d,2.0,levels=(0,d)):.2f}  fig={fig[ax][2]}')
    print(f'   反推所需 |<0|M|n>| = {np.sqrt(fig[ax][2]/vv0(1,d)):.3f} muB')
print('\n[2] 有限场修正（两能级精确解，M/B）：')
for B in (5, 9):
    print(f' B={B} T chi_x(M/B, 2K) = {numeric(2.3,169,2.0,B=B,levels=(0,169)):.2f}')
print('\n[3] 温度依赖：模型/图 归一化到 2 K，及由图反推的 Delta_x')
for T in (50, 100, 150, 200, 260):
    r_model = vvT(2.3, 169, T)/vvT(2.3, 169, 2.0)
    r_fig = fig['x'][T]/fig['x'][2]
    kT = k*T/cm1
    d_impl = 2*kT*np.arctanh(r_fig)       # 纯两能级：chi(T)/chi(0)=tanh(Delta/2kT)
    ry_m = vvT(1.7, 427, T)/vvT(1.7, 427, 2.0); ry_f = fig['y'][T]/fig['y'][2]
    print(f' T={T:3d}  x: model {r_model:.3f} fig {r_fig:.3f} 反推Delta={d_impl:6.1f} cm-1 | y: model {ry_m:.3f} fig {ry_f:.3f}')
print('\n[4] 错误注入（负对照），对比 chi_x(2K) 图值 19.60，判据 |偏差|>10%')
inj = {'正确公式': vv0(2.3,169),
       '漏因子2': vv0(2.3,169)/2,
       'x 与 y 耦合对调 (1.7 @169)': vv0(1.7,169),
       'x 用 427 cm-1': vv0(2.3,427),
       '耦合按 2|<0|M|1>| 理解': vv0(2.3/2,169),
       'cm-1 当作 K 不换算': vv0(2.3,169)*1.438777,
       '漏 4pi (cgs 数值当 SI)': vv0(2.3,169)/(4*np.pi),
       'Delta 取 179 cm-1 (+10 cm-1)': vv0(2.3,179)}
for kname, v in inj.items():
    dev = (v-19.60)/19.60*100
    print(f' {kname:28s} {v:8.3f}  偏差 {dev:+7.1f}%  {"检出" if abs(dev)>10 else "未检出"}')
