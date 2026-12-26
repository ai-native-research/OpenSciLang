"""Compare flowprop_2025.dat peaks with peaks extracted from the profile files.
Usage: python gap.py DATA_DIR"""
import sys, os, numpy as np
D = sys.argv[1]
def load(p, cm):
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
fp = []
for ln in open(os.path.join(D,'stat_2025/flowprop_2025.dat')):
    if ln.startswith('#') or not ln.strip(): continue
    fp.append([float(x) if x!='-' else np.nan for x in ln.split()])
fp = np.array(fp)
def para(x, y, i):
    """vertex of parabola through (x[i-1..i+1], y[...])"""
    c = np.polyfit(x[i-1:i+2], y[i-1:i+2], 2)
    xv = -c[1]/(2*c[0]); return np.polyval(c, xv), xv
def peak(y, q, lo=None, hi=None, mode='lin'):
    m = np.ones_like(y, bool)
    if lo is not None: m &= y >= lo
    if hi is not None: m &= y <= hi
    idx = np.where(m)[0]; i = idx[np.argmax(q[idx])]
    x = np.log(y) if mode=='log' else y
    v, xv = para(x, q, i)
    return v, (np.exp(xv) if mode=='log' else xv), i
def wallcurv(y, q):
    # q ~ a y^2 near wall -> d2q/dy2 = 2a ; use first point
    return 2*q[0]/y[0]**2
out = []
print('case | fp6 | prof3pt | diff | fp7 | yprof | i | ratio fp/prof')
P = {}
for k, n in enumerate(names):
    a = load(prof[n], None); P[n] = a
    y = a[:,0]; uz = a[:,3]
    v, yv, i = peak(y, uz, 5, 40)
    print(f'{n:5s} {fp[k,5]:.9f} {v:.9f} {fp[k,5]-v:+.2e} {fp[k,6]:.6f} {yv:.6f} {i} {fp[k,5]/v:.7f}')
print('\nOther peaks: col (fp index) vs profile column')
pairs = [(21,4,'ur2'),(23,5,'ut2'),(25,6,'uzur'),(30,7,'pp')]
for k,n in enumerate(names):
    a = P[n]; y=a[:,0]; s=[]
    for fc, pc, lab in pairs:
        v, yv, i = peak(y, a[:,pc])
        s.append(f'{lab}: fp={fp[k,fc]:.6f} pr={v:.6f} d={fp[k,fc]-v:+.1e} yfp={fp[k,fc+1]:.3f} ypr={yv:.3f}')
    print(n, ' | '.join(s))
print('\nWall values: col12 d2uz/dy2, col13 d2(2k)/dy2, col30 pp wall, col5 Ucl')
for k,n in enumerate(names):
    a=P[n]; y=a[:,0]
    c12 = wallcurv(y,a[:,3]); c13 = wallcurv(y, a[:,3]+a[:,4]+a[:,5])
    print(f'{n:5s} c12 fp={fp[k,11]:.6f} pr~{c12:.6f} | c13 fp={fp[k,12]:.6f} pr~{c13:.6f} | pw fp={fp[k,29]:.6f} pr0={a[0,7]:.6f} | Ucl fp={fp[k,4]:.5f} Ulast={a[-1,1]:.5f} | y_last={y[-1]:.3f} Re_fp={fp[k,1]:.3f}')

