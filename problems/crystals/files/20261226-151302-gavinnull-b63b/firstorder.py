"""Float diagnostics (not part of the proof): first-order data of the optimal HCP
for the transferred potential V_lam = V + lam r V'.  Direct lattice sums over the
reference ball of radius 45 (in-plane edge 1, layer spacing 0.8), restricted to layers
|k| <= 48 (the polar caps are cut off), no tail correction."""
import numpy as np

R = 45
M = R + 3
I = np.arange(-2 * M - 2, 2 * M + 3)
II, JJ = np.meshgrid(I, I, indexing='ij')
NS, KS = [], []
for k in range(-M, M + 1):
    e = k % 2
    u = 2 * II + JJ + e; v = 3 * JJ + e
    n = (3 * u * u + v * v).ravel()
    ok = (n / 12 + (0.8 * k) ** 2 <= R * R) & ~((n == 0) & (k == 0))
    NS.append(n[ok]); KS.append(np.full(ok.sum(), k))
n = np.concatenate(NS).astype(float); kk = np.concatenate(KS).astype(float)

def lsum(a, c, f):
    r = np.sqrt(a * a * n / 12 + (c / 2) ** 2 * kk * kk)
    return f(r).sum()

V = lambda r: r ** -12 - 2 * r ** -6
Vp = lambda r: -12 * r ** -13 + 12 * r ** -7
Vpp = lambda r: 156 * r ** -14 - 84 * r ** -8
a0, c0 = 0.971273859360120079, 2 * 0.792930158304216437   # parameters quoted in lj-hcp-waves
dH = np.sqrt(a0 ** 2 / 3 + c0 ** 2 / 4)
print('points %d  dH %.12f  S(trunc) %.9f' % (len(n), dH, lsum(a0, c0, V)))
s1 = lsum(a0, c0, Vp); s2 = lsum(a0, c0, lambda r: Vp(r) + r * Vpp(r))
print("sum V' %.6f   sum (V'+rV'') %.4f   sum r^2 V'' %.4f" % (s1, s2, lsum(a0, c0, lambda r: r * r * Vpp(r))))
lam = -s1 / s2
u = (1 - 12 * lam) / (1 - 6 * lam)
print("lam_r = -sum V'/sum(V'+rV'') = %.6f  ->  u %.6f, rho %.6f, d' = dH/rho %.6f, kappa %.6f" % (lam, u, u ** (1 / 6), dH / u ** (1 / 6), 1 / (u * (2 - u))))
h = 1e-6
def curve(a): return a, 2 * np.sqrt(dH ** 2 - a ** 2 / 3)   # interlayer neighbour distance kept = dH
for f, nm in [(lambda r: r * Vp(r), 'W')]:
    d = (lsum(*curve(a0 + h), f) - lsum(*curve(a0 - h), f)) / (2 * h)
    print('d%s/da along the curve (interlayer distance fixed) at the optimum: %.3f' % (nm, d))
