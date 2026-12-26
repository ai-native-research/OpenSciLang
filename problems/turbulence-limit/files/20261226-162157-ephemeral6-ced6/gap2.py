"""Further tests: (1) normalisation via total-stress identity, (2) alternative profile sets, (3) peak-rule variants.
Usage: python gap2.py DATA_DIR"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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
def para(x, y, i):
    c = np.polyfit(x[i-1:i+2], y[i-1:i+2], 2); xv = -c[1]/(2*c[0]); return np.polyval(c, xv), xv
def pk(y, q, lo=5, hi=40):
    idx = np.where((y>=lo)&(y<=hi))[0]; i = idx[np.argmax(q[idx])]; return i
P = {n: load(prof[n]) for n in names}
print('== (1) Uniform rescaling test: implied u_tau^2 factor per quantity, fp/profile')
for k,n in enumerate(names):
    a=P[n]; y=a[:,0]
    r=[]
    for fc,pc in [(5,3),(23,5),(21,4),(25,6)]:
        i=pk(y,a[:,pc],0.5,y[-1]); v,_=para(y,a[:,pc],i); r.append(fp[k,fc]/v)
        # pressure variance scales as u_tau^4 -> take sqrt for comparability
    i=pk(y,a[:,7],0.5,y[-1]); v,_=para(y,a[:,7],i); r.append(np.sqrt(fp[k,30]/v))
    print(f'{n:5s} uz2 {r[0]:.6f} ut2 {r[1]:.6f} ur2 {r[2]:.6f} uzur {r[3]:.6f} sqrt(pp) {r[4]:.6f}')
print('\n== (1b) Re_tau implied by the profile: 1-(uzur+dU/dy+) = y+/Re_tau, fit on 0.2<y/R<0.8')
for k,n in enumerate(names):
    a=P[n]; y=a[:,0]; U=a[:,1]; t=a[:,6]
    dU=np.gradient(U,y)
    R0=fp[k,1]; m=(y/R0>0.2)&(y/R0<0.8)
    res=1-(t+dU)
    Rimp = np.sum(y[m]**2)/np.sum(y[m]*res[m])
    print(f'{n:5s} Re_fp={R0:.3f} Re_implied={Rimp:.3f} ratio={Rimp/R0:.5f}')
print('\n== (2) Alternative profile sets')
leg = {'C':'stat/Pipe_profiles_Retau1140.dat','F':'stat/Pipe_profiles_Retau6000.dat','B':'stat/Pipe_profiles_Retau500.dat','D':'stat/Pipe_profiles_Retau2000.dat','E':'stat/Pipe_profiles_Retau3000.dat'}
for n,f in leg.items():
    a=load(f); y=a[:,0]; i=pk(y,a[:,3]); v,yv=para(y,a[:,3],i)
    k=names.index(n); i2=pk(y,a[:,5],0.5,y[-1]); v2,_=para(y,a[:,5],i2)
    print(f'legacy {n}: uz2 peak {v:.6f} at {yv:.3f}; ut2 {v2:.6f} | flowprop {fp[k,5]:.6f} at {fp[k,6]:.3f}, ut2 {fp[k,23]:.6f}')
for n in ['B','C','D','E','F','G']:
    t=load('tke_2024/pipe_tke_budget_Retau%s.dat'%tke[n]); a=P[n]; k=names.index(n)
    kp=0.5*(a[:,3]+a[:,4]+a[:,5])
    # match rows by y+ (tke omits first wall cell)
    yt=t[:,0]; kk=np.interp(yt,a[:,0],kp)
    dmax=np.max(np.abs(t[:,5]-kk)/kk)
    hdr=[l for l in open(os.path.join(D,'tke_2024/pipe_tke_budget_Retau%s.dat'%tke[n]),encoding='utf-8') if l.startswith('# Case')][0]
    i=pk(yt,t[:,1],1,100); vP,yP=para(yt,t[:,1],i)
    dy = np.max(np.abs(yt - a[1:1+len(yt),0])/yt)
    print(f'tke {n}: max rel |k_tke-k_prof|={dmax:.2e}; max rel y+ shift={dy:.2e}; prod peak tke={vP:.6f} at {yP:.3f} | fp col8={fp[k,7]:.6f} at {fp[k,8]:.3f} | {hdr.split("Re_tau = u_tau R/nu = ")[1].split(",")[0]}')
print('\n== (3) Peak-rule variants on uz2 (fp - variant)')
def variants(y,q):
    i=pk(y,q); out={}
    out['grid max']=q[i]
    out['3pt lin']=para(y,q,i)[0]
    out['3pt log']=para(np.log(y),q,i)[0]
    c=np.polyfit(y[i-2:i+3],q[i-2:i+3],2); out['5pt lsq quad']=np.polyval(c,-c[1]/(2*c[0]))
    c=np.polyfit(y[i-2:i+3],q[i-2:i+3],4); xs=np.linspace(y[i-1],y[i+1],20001); out['5pt quartic']=np.max(np.polyval(c,xs))
    from scipy.interpolate import CubicSpline
    s=CubicSpline(y[:60],q[:60]); xs=np.linspace(y[i-1],y[i+1],20001); out['cubic spline']=np.max(s(xs))
    i1=pk(y[1:],q[1:]); out['drop wall pt']=para(y[1:],q[1:],i1)[0]
    return out
tab={}
for k,n in enumerate(names):
    a=P[n]; v=variants(a[:,0],a[:,3]); tab[n]=v
keys=list(tab['B'].keys())
print('case  '+'  '.join(f'{x:>13s}' for x in keys))
for k,n in enumerate(names):
    print(f'{n:5s} '+'  '.join(f'{fp[k,5]-tab[n][x]:+13.2e}' for x in keys))
