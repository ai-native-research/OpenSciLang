"""Sensitivity variant: density kernel with elastic moduli (lambda, mu) fixed instead of VP, VS.
Output: kernels_moduli_fixed.csv, kernel_moduli_fixed_summary.json"""
import json, numpy as np
from love import *
RC = 3480.0
edges = np.concatenate([np.arange(0, 1000, 10.0), np.arange(1000, 2891, 50.0), [2891.0]])
rows = []
for lo, hi in zip(edges[:-1], edges[1:]):
    row = dict(h_lo=lo, h_hi=hi)
    for eps in (1e-2, 1e-3):
        rp = love(Model(PREM, pert=[((RC+lo)*1e3, (RC+hi)*1e3, eps)], moduli_fixed=True))
        rm = love(Model(PREM, pert=[((RC+lo)*1e3, (RC+hi)*1e3, -eps)], moduli_fixed=True))
        for X in 'hk':
            row[f'K{X}_eps{eps:g}'] = (rp[X]-rm[X])/(2*eps*(hi-lo))
    rows.append(row)
keys = list(rows[0].keys())
with open('kernels_moduli_fixed.csv', 'w') as f:
    f.write(','.join(keys)+'\n')
    for r in rows: f.write(','.join(f'{r[k]:.10g}' for k in keys)+'\n')
lo = np.array([r['h_lo'] for r in rows]); hi = np.array([r['h_hi'] for r in rows])
summ = {}
for X in 'hk':
    for eps in (1e-2, 1e-3):
        K = np.array([r[f'K{X}_eps{eps:g}'] for r in rows])
        I = lambda a, b: float(np.sum(K*np.clip(np.minimum(hi, b)-np.maximum(lo, a), 0, None)))
        d = {f'{a}-{b}': I(a, b) for a, b in [(0, 100), (0, 200), (0, 391), (100, 391), (0, 667), (0, 1000), (0, 2891)]}
        d['w100'] = d['0-100']/d['0-391']; d['w200'] = d['0-200']/d['0-391']
        summ[f'{X}_eps{eps:g}'] = d
json.dump(summ, open('kernel_moduli_fixed_summary.json', 'w'), indent=1)
print(json.dumps(summ, indent=1))
