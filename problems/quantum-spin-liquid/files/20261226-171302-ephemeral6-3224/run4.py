import numpy as np
from scipy.optimize import brentq
from lsw import m1, mag
from nearhalf import delta_duffy
print("residuals against the conjectured closed forms (duffy n=40, levels=12):")
print("  Neel:      delta ~ ln^2(4/eps)/(2 pi^2) - 1/4")
print("  collinear: delta ~ ln(4/eps)/(2 pi)    - 1/2")
for e in 10.0**-np.arange(2, 16):
    dn, dc = delta_duffy("neel", e, 40, 12), delta_duffy("col", e, 40, 12)
    fn = np.log(4/e)**2/(2*np.pi**2) - 0.25; fc = np.log(4/e)/(2*np.pi) - 0.5
    print("eps=%.0e  Neel resid=% .3e  (resid/(eps ln^2)=% .3f)   col resid=% .3e  (resid/sqrt(eps)=% .3f)" % (e, dn-fn, (dn-fn)/(e*np.log(1/e)**2), dc-fc, (dc-fc)/np.sqrt(e)))
print("\nalternative hypothesis: extrapolating the free fit over eps in [1e-6,1e-2] (c2=0.0514) to eps=1e-12 misses by",
      "%.3f" % (delta_duffy("neel",1e-12,40,12) - (0.0514*np.log(1/1e-12)**2 + 0.12462*np.log(1e12) - 0.06727)))
print("\nzeros of m = S - delta(g) on both sides, generic code (m1 n=80):")
dN = lambda g: 0.5 - mag(m1("neel", g, n=80)); dC = lambda g: 0.5 - mag(m1("col", g, n=80))
for S in (0.5, 1.0, 1.5, 2.0):
    gN = brentq(lambda g: dN(g) - S, 0.0, 0.4999999, xtol=1e-14)
    gC = brentq(lambda g: dC(g) - S, 0.5000001, 5.0, xtol=1e-14)
    # asymptotic estimate of collinear zero: ln(4/eps)/(2pi) - 1/2 = S
    eC = 4*np.exp(-2*np.pi*(S + 0.5)); eN = 4*np.exp(-np.pi*np.sqrt(2*(S + 0.25)))
    print("S=%.1f  Neel zero %.10f (asympt. %.6f)   collinear zero %.10f (asympt. %.6f)   window %.6f" % (S, gN, 0.5 - eN, gC, 0.5 + eC, gC - gN))
