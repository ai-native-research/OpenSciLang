import numpy as np, warnings
warnings.simplefilter("ignore")
from nearhalf import delta_duffy, delta_quad
c2 = 1/(2*np.pi**2); c1c = 1/(2*np.pi)
print("predicted: Neel  delta ~ ln^2(1/eps)/(2 pi^2), 1/(2pi^2) = %.10f" % c2)
print("           Col   delta ~ ln(1/eps)/(2 pi),     1/(2pi)   = %.10f" % c1c)
E = 10.0**-np.arange(2, 15.5, 0.5)
L = np.log(1/E); h = L[1] - L[0]
for st in ("neel", "col"):
    d1 = np.array([delta_duffy(st, e, 40, 12) for e in E])
    d2 = np.array([delta_quad(st, e) for e in E])
    print("\n== %s ==  eps, L=ln(1/eps), delta(duffy), |duffy-quad|" % st)
    for e, l, a, b in zip(E, L, d1, d2):
        print("%.1e  %7.4f  %.12f  %.1e" % (e, l, a, abs(a-b)))
    D1 = np.gradient(d1, h)          # d delta / dL (central)
    D2 = (d1[2:] - 2*d1[1:-1] + d1[:-2])/h**2   # d2 delta / dL2
    print(" L-mid   d(delta)/dL   (1/2) d2(delta)/dL2")
    for i in range(1, len(L)-1):
        print("%7.3f   %.8f   %.8f" % (L[i], D1[i], D2[i-1]/2))
    if st == "neel":
        r = d1 - c2*L**2
        for lo in (6, 12):
            sel = E <= 10.0**-lo if False else L >= np.log(10.0**lo)
            p = np.polyfit(L[sel], d1[sel], 2)
            print("free quadratic fit for eps<=1e-%d: c2=%.6f c1=%.6f c0=%.6f" % (lo, *p))
            q = np.polyfit(L[sel], r[sel], 1)
            print("  fixed c2=1/(2pi^2): c1=%.6f c0=%.6f max resid=%.1e" % (q[0], q[1], np.max(np.abs(np.polyval(q, L[sel]) - r[sel]))))
        print("for comparison: fit over eps in [1e-6,1e-2] (as in the earlier record):")
        sel = (L >= np.log(1e2)) & (L <= np.log(1e6)+1e-9); p = np.polyfit(L[sel], d1[sel], 2); print("  c2=%.5f c1=%.5f c0=%.5f" % tuple(p))
    else:
        for lo in (6, 12):
            sel = L >= np.log(10.0**lo)
            p = np.polyfit(L[sel], d1[sel], 1); pq = np.polyfit(L[sel], d1[sel], 2)
            print("linear fit eps<=1e-%d: c1=%.6f c0=%.6f ; quadratic fit c2=%.2e c1=%.6f" % (lo, p[0], p[1], pq[0], pq[1]))
