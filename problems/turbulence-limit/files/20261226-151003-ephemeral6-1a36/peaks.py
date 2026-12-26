import numpy as np, sys, os, hashlib
D=sys.argv[1]
def load(fn):
    rows=[]
    for line in open(os.path.join(D,fn),encoding='utf-8',errors='replace'):
        p=line.split()
        try: rows.append([float(x) for x in p])
        except: pass
    return np.array([r for r in rows if len(r)>=4])
def peak(y,v,lo=5,hi=40):
    m=(y>=lo)&(y<=hi); idx=np.where(m)[0]; i=idx[np.argmax(v[idx])]
    x=y[i-1:i+2]; f=v[i-1:i+2]; c=np.polyfit(x,f,2); xv=-c[1]/(2*c[0])
    return y[i],v[i],xv,np.polyval(c,xv)
files={'B':'stat_new_Pipe_profiles_Retau500.dat','C':'stat_new_Pipe_profiles_Retau1140.dat','D':'stat_new_Pipe_profiles_Retau2000.dat','E':'stat_new_Pipe_profiles_Retau3000.dat','F':'stat_new_Pipe_profiles_Retau6000.dat','G':'stat_new_Pipe_profiles_Retau12000.dat',
'C-FY':'stat_2025_Retau1140_FY_Pipe_profile_Retau1140_FY.dat','C-L':'stat_2025_Retau1140_L_Pipe_profile_Retau1140_L.dat','C-LL':'stat_2025_Retau1140_LL_Pipe_profile_Retau1140_LL.dat',
'B21':'stat_Pipe_profiles_Retau500.dat','C21':'stat_Pipe_profiles_Retau1140.dat','D21':'stat_Pipe_profiles_Retau2000.dat','E21':'stat_Pipe_profiles_Retau3000.dat','F21':'stat_Pipe_profiles_Retau6000.dat'}
P={}
for k,f in files.items():
    a=load(f); y=a[:,0]; v=a[:,3]
    r=peak(y,v); P[k]=r[3]
    # sum of three variances
    s=a[:,3]+a[:,4]+a[:,5]; rs=peak(y,s)
    print(f"{k:5s} n={len(y):4d} grid y+={r[0]:.3f} P={r[1]:.5f}  3pt y+={r[2]:.3f} P={r[3]:.5f}  2k-peak(prof)={rs[3]:.5f} sha={hashlib.sha256(open(os.path.join(D,f),'rb').read()).hexdigest()[:12]}")
for k in ['C-FY','C-L','C-LL']: print(k,'-C',round(P[k]-P['C'],4))
print('C-LL - C-L', round(P['C-LL']-P['C-L'],4))
for k in 'BCDEF': print(k,'2021-cur',round(P[k+'21']-P[k],4))
# TKE files
for k,r in zip('BCDEFG',[500,1140,2000,3000,6000,12000]):
    a=load(f'tke_2024_pipe_tke_budget_Retau{r}.dat'); y=a[:,0]; k2=2*a[:,5]
    rr=peak(y,k2); print(k,'TKE 2k peak',round(rr[3],5))
np.save("P.npy",P)
