"""Search simple rules for flowprop col12 (d2<uz'^2>/dy+^2 at wall) using the 7 consistent rows.
Usage: python gap5.py DATA_DIR"""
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
fp=[]
for ln in open(os.path.join(D,'stat_2025/flowprop_2025.dat')):
    if ln.startswith('#') or not ln.strip(): continue
    fp.append([float(x) if x!='-' else np.nan for x in ln.split()])
fp=np.array(fp)
def rules(y,q):
    r={}
    for j in range(3): r[f'2q{j}/y{j}^2']=2*q[j]/y[j]**2
    # second difference on nonuniform grid using wall (y=0,q=0) and first two cells
    x=np.r_[0,y[:2]]; v=np.r_[0,q[:2]]; c=np.polyfit(x,v,2); r['parab(0,y0,y1)']=2*c[0]
    x=np.r_[y[:3]]; c=np.polyfit(x,q[:3],2); r['parab(y0..y2)']=2*c[0]
    x=np.r_[0,y[:3]]; v=np.r_[0,q[:3]]; c=np.polyfit(x,v,2); r['lsq(0,y0..y2)']=2*c[0]
    # sqrt form: u_rms ~ b y -> b = sqrt(q)/y, d2 q = 2 b^2
    return r
R={n:rules(load(prof[n])[:,0],load(prof[n])[:,3]) for n in names}
for key in R['B']:
    print(f'{key:16s}', ' '.join(f'{n}:{fp[k,11]/R[n][key]:.5f}' for k,n in enumerate(names)))
print('\ncol12, col13 vs c0 of parabola through (0,0),(y0,q0),(y1,q1); col13 from profile and from tke (tke lacks the first cell: uses (0,0),(y1,q1),(y2,q2))')
tk={'B':'500','C':'1140','D':'2000','E':'3000','F':'6000','G':'12000'}
def c0(x,v):
    c=np.polyfit(np.r_[0,x[:2]],np.r_[0,v[:2]],2); return c[0]
for k,n in enumerate(names):
    a=load(prof[n]); y=a[:,0]; kk=a[:,3]+a[:,4]+a[:,5]
    s=f'{n:5s} col12 fp {fp[k,11]:.9f} rule {c0(y,a[:,3]):.9f} d={fp[k,11]-c0(y,a[:,3]):+.1e} | col13 fp {fp[k,12]:.9f} rule {c0(y,kk):.9f} d={fp[k,12]-c0(y,kk):+.1e}'
    s+= f' | same rule on rows 2-3 of profile {c0(y[1:],kk[1:]):.6f}'
    if n in tk:
        t=load('tke_2024/pipe_tke_budget_Retau%s.dat'%tk[n]); s+=f' tke {c0(t[:,0],2*t[:,5]):.6f}'
    print(s)
