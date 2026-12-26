"""Positive and negative controls for love.py. Output: controls.json"""
import json, numpy as np
from love import *
from scipy.integrate import quad
out = {}
# 1 Kelvin homogeneous incompressible sphere
rows = []
for vs in [0.5, 3.0, 6.0]:
    rho = 5.5; vp = vs*30000
    m = Model(homog(rho, vp, vs)); r = love(m)
    mu = rho*1e3/RHO0*(vs*1e3/V0)**2; q = 1+19*mu/(2*rho*1e3/RHO0*G*m.M)
    rows.append(dict(vs=vs, vp_over_vs=30000, h=r['h'], h_kelvin=2.5/q, k=r['k'], k_kelvin=1.5/q, l=r['l'], l_kelvin=0.75/q))
out['kelvin'] = rows
# 2 neutral (incompressible, uniform) fluid core: Saito treatment vs small-mu solid core
rows = []
for vsc in [0.0, 0.1, 0.03, 0.01]:
    reg = [(0, 1221.5, [5.5], [10.], [5.]), (1221.5, 3480, [5.5], [1000.], [vsc]), (3480, 6371, [5.5], [10.], [5.])]
    r = love(Model(reg)); rb = love(Model(reg), wrong_bc=True) if vsc == 0 else None
    rows.append(dict(core_vs=vsc, h=r['h'], k=r['k'], l=r['l'], **({} if rb is None else dict(h_wrong_bc=rb['h'], k_wrong_bc=rb['k']))))
out['neutral_core'] = rows
# 3 PREM fluid Love number and MoI (Padovan et al. 2018 Table 1: k2=0.933406, MoI 0.330843, PREM_1s incl. ocean)
for name, R in [('prem_ocean', PREM_OCEAN), ('prem_crust_for_ocean', PREM)]:
    m = Model(R)
    I = sum(quad(lambda r: m.props(s, r)[0]*r**4, s['lo'], s['hi'], epsabs=0, epsrel=1e-12)[0] for s in m.segs)*8*np.pi/3
    out[name] = dict(M_kg=m.M*RHO0*A**3, g_surface=G_SI*m.M*RHO0*A, MoI=I/m.M, fluid_k2=fluid_love(m))
# 4 PREM elastic Love numbers
m = Model(PREM)
out['prem_elastic'] = love(m)
out['prem_elastic_wrong_bc'] = love(m, wrong_bc=True)
out['prem_elastic_r0_10km'] = love(m, r0=1e4/A)
for vsc in [0.3, 0.1, 0.03]:
    reg = [list(r) for r in PREM]; reg[1][4] = [vsc]
    out[f'prem_core_solid_vs{vsc}'] = love(Model([tuple(r) for r in reg]))
# 5 FD vs analytic derivative, homogeneous incompressible sphere, whole-sphere dln rho
vs = 3.0; rho = 5.5; vp = vs*30000
def kh(eps, fixed='vel'):
    if fixed == 'vel':
        m = Model(homog(rho, vp, vs), pert=[(0, A, eps)])
    else:  # moduli fixed: velocities scale as (1+eps)^-1/2
        f = (1+eps)**-0.5
        m = Model([(0.0, A/1e3, [rho*(1+eps)], [vp*f], [vs*f])])
    return love(m)['k']
m0 = Model(homog(rho, vp, vs)); mu = rho*1e3/RHO0*(vs*1e3/V0)**2; q = 1+19*mu/(2*rho*1e3/RHO0*G*m0.M)
k0 = 1.5/q
res = dict(analytic_vel_fixed=k0*(q-1)/q, analytic_moduli_fixed=2*k0*(q-1)/q)
for e in [1e-2, 1e-3]:
    res[f'fd_vel_fixed_eps{e}'] = (kh(e)-kh(-e))/(2*e)
    res[f'fd_moduli_fixed_eps{e}'] = (kh(e, 'mod')-kh(-e, 'mod'))/(2*e)
out['fd_homog'] = res
json.dump(out, open('controls.json', 'w'), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
