"""Wall-curvature, wall-pressure and centreline tests; compare flowprop with profile- and tke-derived values.
Usage: python gap3.py DATA_DIR"""
import sys, os, numpy as np
D = sys.argv[1]
def load(p):
    rows = []
    for ln in open(os.path.join(D, p), encoding='utf-8', errors='replace'):
        s = ln.strip()
        if not s or s[0] in '%#*': continue
        try: rows.append([float(x) for x in s.split()])
        except ValueError: pass
    return np.array(rows)
names = ['B','C','C-FY','C-L','C-LL','D','E','F','G']
prof = {'B':'stat_new/Pipe_profiles_Retau500.dat','C':'stat_new/Pipe_profiles_Retau1140.dat',
 'C-FY':'stat_2025/Retau1140_FY/Pipe_profile_Retau1140_FY.dat','C-L':'stat_2025/Retau1140_L/Pipe_profile_Retau1140_L.dat',
 'C-LL':'stat_2025/Retau1140_LL/Pipe_profile_Retau1140_LL.dat','D':'stat_new/Pipe_profiles_Retau2000.dat',
 'E':'stat_new/Pipe_profiles_Retau3000.dat','F':'stat_new/Pipe_profiles_Retau6000.dat','G':'stat_new/Pipe_profiles_Retau12000.dat'}
tke = {'B':'500','C':'1140','D':'2000','E':'3000','F':'6000','G':'12000'}
fp = []
for ln in open(os.path.join(D,'stat_2025/flowprop_2025.dat')):
    if ln.startswith('#') or not ln.strip(): continue
    fp.append([float(x) if x!='-' else np.nan for x in ln.split()])
fp = np.array(fp)
def a2(y, q, n=3):
    # least-squares q = a2 y^2 + a3 y^3 + ... (n terms) on first n points -> leading coefficient
    A = np.vstack([y[:n]**(2+j) for j in range(n)]).T
    return np.linalg.solve(A, q[:n])[0]
def q0(y,q):
    # value at wall by quadratic extrapolation in y through first 3 points
    c=np.polyfit(y[:3],q[:3],2); return c[-1]
print('case | col12 fp, a2(uz2) prof [ratio] | col13 fp, a2(2k) prof, a2(2k) tke | col30 fp, p0 prof | col5 fp, U axis extrap')
for k,n in enumerate(names):
    a=load(prof[n]); y=a[:,0]
    c12=a2(y,a[:,3]); kk=a[:,3]+a[:,4]+a[:,5]; c13=a2(y,kk)
    s=f'{n:5s} {fp[k,11]:.6f} {c12:.6f} [{fp[k,11]/c12:.5f}] | {fp[k,12]:.6f} {c13:.6f} [{fp[k,12]/c13:.5f}]'
    if n in tke:
        t=load('tke_2024/pipe_tke_budget_Retau%s.dat'%tke[n]); c13t=a2(t[:,0],2*t[:,5])
        s+=f' tke {c13t:.6f} [{fp[k,12]/c13t:.5f}]'
    else: s+=' tke   -     '
    p0=q0(y,a[:,7]); 
    # centreline: U vs r^2 with r=Re-y, quadratic through last 3 points
    r2=(fp[k,1]-y[-3:])**2; cU=np.polyfit(r2,a[-3:,1],1)
    s+=f' | {fp[k,29]:.5f} {p0:.5f} [{fp[k,29]-p0:+.1e}] | {fp[k,4]:.4f} {cU[-1]:.4f} [{fp[k,4]-cU[-1]:+.4f}]'
    print(s)
