"""Controls for the rescaling test: apply a synthetic u_tau rescaling, or a u_z-only change, to the C-L profile
and check what the per-quantity ratio test reports. Usage: python control.py DATA_DIR"""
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
def para(x, y, i):
    c = np.polyfit(x[i-1:i+2], y[i-1:i+2], 2); xv = -c[1]/(2*c[0]); return np.polyval(c, xv)
def pk(y,q,lo,hi):
    idx=np.where((y>=lo)&(y<=hi))[0]; return idx[np.argmax(q[idx])]
def peaks(a):
    y=a[:,0]
    return [para(y,a[:,3],pk(y,a[:,3],5,40)), para(y,a[:,5],pk(y,a[:,5],0.5,y[-1])), para(y,a[:,7],pk(y,a[:,7],0.5,y[-1]))]
a=load('stat_2025/Retau1140_L/Pipe_profile_Retau1140_L.dat'); p0=peaks(a)
s=1.0003  # u_tau_new/u_tau_old
b=a.copy(); b[:,0]*=s; b[:,3:7]/=s**2; b[:,7]/=s**4
p1=peaks(b)
print('rescaling control (s=1.0003, expect all factors = 1/s^2 = %.7f):'%(1/s**2),
      'uz2 %.7f ut2 %.7f sqrt(pp) %.7f'%(p1[0]/p0[0], p1[1]/p0[1], np.sqrt(p1[2]/p0[2])))
c=a.copy(); c[:,3]*=1.00062
p2=peaks(c)
print('u_z-only control (x1.00062): uz2 %.7f ut2 %.7f sqrt(pp) %.7f  -> factors disagree, no single u_tau'%(p2[0]/p0[0], p2[1]/p0[1], np.sqrt(p2[2]/p0[2])))
