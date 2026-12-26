"""Mass-compensated variants of the kernels in kernels.csv (linear superposition, then checked
by direct perturbation). Variant M: the added mass is removed by a uniform dlnrho over the whole
mantle; variant C: removed uniformly over the outer core. Output: compensated.json"""
import json, numpy as np
from love import *
from scipy.integrate import quad
RC = 3480.0; RICB = 1221.5
m = Model(PREM)
def mass(r1, r2):  # nondimensional mass between radii (km)
    tot = 0.0
    for s in m.segs:
        a, b = max(s['lo'], r1*1e3/A), min(s['hi'], r2*1e3/A)
        if b > a: tot += 4*np.pi*quad(lambda r: m.props(s, r)[0]*r*r, a, b, epsabs=0, epsrel=1e-12)[0]
    return tot
e = 1e-3
def resp(r1, r2):
    rp = love(Model(PREM, pert=[(r1*1e3, r2*1e3, e)])); rn = love(Model(PREM, pert=[(r1*1e3, r2*1e3, -e)]))
    return {X: (rp[X]-rn[X])/(2*e) for X in 'hkl'}
Mm, Mc = mass(RC, 6371.0), mass(RICB, RC)
Dm, Dc = resp(RC, 6371.0), resp(RICB, RC)
data = np.genfromtxt('kernels.csv', delimiter=',', names=True)
out = dict(D_mantle=Dm, D_outer_core=Dc, M_mantle_over_M=Mm/m.M, M_core_over_M=Mc/m.M)
segs = [(0, 100), (0, 200), (0, 391), (0, 667), (100, 391)]
for name, (Mx, Dx) in dict(mantle=(Mm, Dm), outer_core=(Mc, Dc)).items():
    res = {}
    for X in 'hk':
        I = {}
        for a, b in segs:
            # uncompensated part from kernel table (eps 1e-3) + compensation term
            K = data[f'K{X}_eps0001'] if f'K{X}_eps0001' in data.dtype.names else data[f'K{X}_eps0.001']
            ov = np.clip(np.minimum(data['h_hi'], b)-np.maximum(data['h_lo'], a), 0, None)
            I[f'{a}-{b}'] = float(np.sum(K*ov) - mass(RC+a, RC+b)/Mx*Dx[X])
        I['w100'] = I['0-100']/I['0-391']; I['w200'] = I['0-200']/I['0-391']
        res[X] = I
    out[name] = res
# direct check of one compensated block: 0-100 km with mantle compensation
dm = mass(RC, RC+100)
fac = -dm/Mm  # uniform relative change in mantle that removes the mass (first order)
rp = love(Model(PREM, pert=[(RC*1e3, (RC+100)*1e3, e), (RC*1e3, 6371e3, fac*e)]))
rn = love(Model(PREM, pert=[(RC*1e3, (RC+100)*1e3, -e), (RC*1e3, 6371e3, -fac*e)]))
out['direct_0-100_mantle_comp'] = {X: (rp[X]-rn[X])/(2*e) for X in 'hk'}
json.dump(out, open('compensated.json', 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
