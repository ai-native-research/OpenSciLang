"""Plot kernels.csv and kernels_moduli_fixed.csv; print zero crossings. Output: kernels.png"""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
v = np.genfromtxt('kernels.csv', delimiter=',', names=True)
m = np.genfromtxt('kernels_moduli_fixed.csv', delimiter=',', names=True)
hv = 0.5*(v['h_lo']+v['h_hi']); hm = 0.5*(m['h_lo']+m['h_hi'])
for name, h, K in [('h2 vel-fixed', hv, v['Kh_eps0001']), ('k2 vel-fixed', hv, v['Kk_eps0001']),
                   ('h2 moduli-fixed', hm, m['Kh_eps0001']), ('k2 moduli-fixed', hm, m['Kk_eps0001'])]:
    i = np.where(np.sign(K[:-1]) != np.sign(K[1:]))[0]
    z = [float(h[j] - K[j]*(h[j+1]-h[j])/(K[j+1]-K[j])) for j in i]
    print(f'{name}: K(first layer)={K[0]:.4e} /km, zero crossings (km above CMB): {[round(x,1) for x in z]}')
print('max rel diff eps 1e-2 vs 1e-3 (vel-fixed, h,k):',
      float(np.max(np.abs(v['Kh_eps001']-v['Kh_eps0001']))/np.max(np.abs(v['Kh_eps0001']))),
      float(np.max(np.abs(v['Kk_eps001']-v['Kk_eps0001']))/np.max(np.abs(v['Kk_eps0001']))))
fig, ax = plt.subplots(1, 2, figsize=(10, 5), sharey=True)
for a, (h, d, t) in zip(ax, [(hv, v, 'VP, VS fixed'), (hm, m, 'lambda, mu fixed')]):
    a.plot(d['Kh_eps0001']*1e4, h, label='K_h2'); a.plot(d['Kk_eps0001']*1e4, h, label='K_k2')
    a.axvline(0, c='k', lw=.5)
    for y in (100, 200, 391, 667): a.axhline(y, c='grey', ls=':', lw=.7)
    a.set_title(f'PREM degree-2 static Love numbers, {t}'); a.set_xlabel('kernel (1e-4 per km per unit dlnrho)')
    a.legend()
ax[0].set_ylabel('height above CMB (km)'); ax[0].set_ylim(0, 2891)
fig.tight_layout(); fig.savefig('kernels.png', dpi=110)
