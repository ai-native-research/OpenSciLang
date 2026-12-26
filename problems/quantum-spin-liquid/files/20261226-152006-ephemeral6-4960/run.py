import sys, time, numpy as np
sys.path.insert(0, __file__.rsplit('/',1)[0] if '/' in __file__ else '.')
from myed import *
Lx, Ly = int(sys.argv[1]), int(sys.argv[2])
cases = sys.argv[3:]  # e.g. a=0,b=0  a=0.02,b=0
states, bonds, mats, perms = build(Lx, Ly)
print({k: len(v) for k,v in bonds.items()}, flush=True)
diagcls = ['xD','yD','xyD']
def evalF(g, a, b):
    cf = coeffs_of(g,a,b)
    ws, Vs, rs = solve(mats, perms, (1,1,1), cf, 3)
    wt, Vt, rt = solve(mats, perms, (-1,-1,-1), cf, 2)
    s = Vs[:,1]; t = Vt[:,0]
    ex = {c: (s @ (mats[c] @ s)) - (t @ (mats[c] @ t)) for c in mats}
    return ws, wt, rs, rt, ex
for case in cases:
    kv = dict(p.split('=') for p in case.split(','))
    a = float(kv.get('a',0)); b = float(kv.get('b',0)); g = float(kv.get('g0',0.52))
    t0=time.time()
    for it in range(int(kv.get("nit",6))):
        ws, wt, rs, rt, ex = evalF(g, a, b)
        F = ws[1]-wt[0]
        dFdg = ex['inD'] + b*sum(ex[c] for c in diagcls)
        print(f'it{it} g={g:.13f} F={F:.3e} E0={ws[0]:.10f} Es={ws[1]:.10f} Es2={ws[2]:.10f} Et={wt[0]:.10f} Et2={wt[1]:.10f} res={max(rs[:2]+rt[:1]):.1e} dFdg={dFdg:.6f} t={time.time()-t0:.0f}', flush=True)
        if abs(F) < 1e-12: break
        g = g - F/dFdg
    sens = {}
    for c in ['xNN','yNN']: sens[c] = -ex[c]/dFdg
    for c in diagcls: sens[c] = -g*ex[c]/dFdg
    print('ROOT', case, f'{g:.12f}', 'sens per unit a/b:', {k: round(v,5) for k,v in sens.items()},
          'a_tot', round(sens['xNN']+sens['yNN'],5), 'b_tot', round(sum(sens[c] for c in diagcls),5), flush=True)
