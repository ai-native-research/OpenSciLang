# random convex polytopes: check Lemma 2 at c = 1/2, i.e. A(1+c^2/6) >= (36 pi)^(1/3) (V + c A^2/(6 Lambda))^(2/3)
import sys, io, contextlib, numpy as np
sys.argv = [sys.argv[0], sys.argv[1]]
with contextlib.redirect_stdout(io.StringIO()):
    from dih import poly
rng = np.random.default_rng(0); s0 = (36*np.pi)**(1/3); worst = 1e9; worstT = 1e9; c = 0.5; cnt = 0
for t in range(3000):
    k = rng.integers(4, 40); N = rng.normal(size=(k, 3)); N /= np.linalg.norm(N, axis=1)[:, None]
    sc = np.exp(rng.normal(size=3)*rng.uniform(0, 1.5)); N2 = N/sc; nn = np.linalg.norm(N2, axis=1); N2 /= nn[:, None]
    h = (1/nn)*rng.uniform(0.8, 1.2, size=k)
    try: r = poly(N2, h)
    except Exception: continue
    cnt += 1
    V, A, Lam = r['V'], r['A'], r['Lam']*r['V']**(1/3)
    worst = min(worst, A*(1+c*c/6)/(s0*(V + c*A*A/(6*Lam))**(2/3)))
    if r['D'] >= 0: worstT = min(worstT, r['S'])
print('polytopes', cnt, ' min ratio lemma2 (>=1 expected):', worst, ' min S among those with D>=0:', worstT)
