"""Where do tke-file k+ and profile k+ differ; y+ grid ratio; precision of wall-pressure rule.
Usage: python gap4.py DATA_DIR"""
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
prof = {'B':'500','C':'1140','D':'2000','E':'3000','F':'6000','G':'12000'}
for n,r in prof.items():
    a=load('stat_new/Pipe_profiles_Retau%s.dat'%r); t=load('tke_2024/pipe_tke_budget_Retau%s.dat'%r)
    m=len(t); ya=a[1:1+m,0]; ratio=t[:,0]/ya
    kp=0.5*(a[1:1+m,3]+a[1:1+m,4]+a[1:1+m,5]); rel=(t[:,5]-kp)/kp
    def at(yy): i=np.argmin(abs(t[:,0]-yy)); return rel[i]
    print(f'{n}: y_tke/y_prof median {np.median(ratio):.6f} (min {ratio.min():.6f} max {ratio.max():.6f}); rel dk at y+~1: {at(1):+.2e}, 15: {at(15):+.2e}, 100: {at(100):+.2e}, y/R~0.5: {at(0.5*t[-1,0]):+.2e}')
