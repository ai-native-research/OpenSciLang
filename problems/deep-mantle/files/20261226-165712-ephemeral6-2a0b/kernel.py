"""Finite-difference radial density kernels of degree-2 static elastic Love numbers in PREM
(ocean replaced by crust). Velocities VP, VS fixed (lambda, mu scale with rho); g(r) and
total mass recomputed consistently. K_X(h) [1/km] with dX = int K_X(h) dlnrho(h) dh,
h = height above CMB (km). Output: kernels.csv, kernel_summary.json"""
import json, numpy as np
from love import *
RC = 3480.0
edges = np.concatenate([np.arange(0, 400, 2.0), np.arange(400, 1000, 10.0), np.arange(1000, 2891, 25.0), [2891.0]])
base = love(Model(PREM))
rows = []
for lo, hi in zip(edges[:-1], edges[1:]):
    row = dict(h_lo=lo, h_hi=hi)
    for eps in (1e-2, 1e-3):
        rp = love(Model(PREM, pert=[((RC+lo)*1e3, (RC+hi)*1e3, eps)]))
        rm = love(Model(PREM, pert=[((RC+lo)*1e3, (RC+hi)*1e3, -eps)]))
        for X in 'hkl':
            row[f'K{X}_eps{eps:g}'] = (rp[X]-rm[X])/(2*eps*(hi-lo))
    rows.append(row)
keys = list(rows[0].keys())
with open('kernels.csv', 'w') as f:
    f.write(','.join(keys)+'\n')
    for r in rows: f.write(','.join(f'{r[k]:.10g}' for k in keys)+'\n')
lo = np.array([r['h_lo'] for r in rows]); hi = np.array([r['h_hi'] for r in rows])
def I(X, eps, a, b):
    K = np.array([r[f'K{X}_eps{eps:g}'] for r in rows])
    ov = np.clip(np.minimum(hi, b)-np.maximum(lo, a), 0, None)
    return float(np.sum(K*ov))
summ = dict(base=base, segments={})
for X in 'hkl':
    for eps in (1e-2, 1e-3):
        d = {}
        for (a, b) in [(0, 100), (100, 391), (0, 200), (200, 391), (0, 391), (0, 667), (391, 667), (667, 1000), (0, 1000), (1000, 2891), (0, 2891)]:
            d[f'{a}-{b}'] = I(X, eps, a, b)
        d['w100'] = d['0-100']/d['0-391']; d['w200'] = d['0-200']/d['0-391']
        d['w100_of_667'] = d['0-100']/d['0-667']; d['w200_of_667'] = d['0-200']/d['0-667']
        summ['segments'][f'{X}_eps{eps:g}'] = d
# direct block perturbations (linearity check)
blocks = {}
for (a, b) in [(0, 100), (0, 391), (0, 667), (0, 2891)]:
    e = 1e-3
    rp = love(Model(PREM, pert=[((RC+a)*1e3, (RC+b)*1e3, e)])); rm = love(Model(PREM, pert=[((RC+a)*1e3, (RC+b)*1e3, -e)]))
    blocks[f'{a}-{b}'] = {X: (rp[X]-rm[X])/(2*e) for X in 'hkl'}
summ['direct_blocks_eps1e-3'] = blocks
json.dump(summ, open('kernel_summary.json', 'w'), indent=1, default=float)
print(json.dumps(summ, indent=1, default=float))
