import numpy as np
from scipy.optimize import brentq
from lsw import *
np.set_printoptions(precision=12)
print("== positive controls ==")
r = m1("neel", 0.0, n=80); print("neel g=0  <A/w> =", repr(r), " m =", mag(r), " E/N =", ecl("neel",0)+m1("neel",0,"e",n=80)/2)
gcN = brentq(lambda g: mag(m1("neel", g, n=80)), 0.3, 0.45, xtol=1e-14); print("neel zero g_c =", repr(gcN))
for G in [10, 100, 1000, 1e4]:
    print("col g=%g  m=%.12f" % (G, mag(m1("col", G, n=80))))
print("== collinear scan: m1(n=40), m1(n=80), m2, m3 Richardson ==")
rows = []
for g in [0.505, 0.51, 0.52, 0.53, 0.54, 0.55, 0.6, 0.7, 0.8, 1.0, 1.5, 2.0, 5.0]:
    a40, a80 = m1("col", g, n=40), m1("col", g, n=80)
    b = m2("col", g)
    c1, c2 = m3("col", g, N=2000), m3("col", g, N=4000)
    rich = 2*c2 - c1
    e = ecl("col", g) + m1("col", g, "e", n=80)/2
    d = max(abs(a40-a80), abs(a80-b), abs(a80-rich))
    print("g=%.3f  m=%.12f  E/N=%.10f  |m40-m80|=%.1e |m80-dblquad|=%.1e |m80-grid|=%.1e" % (
        g, mag(a80), e, abs(a40-a80)/2, abs(a80-b)/2, abs(a80-rich)/2))
for nn in (40, 80, 120):
    gc = brentq(lambda g: mag(m1("col", g, n=nn)), 0.505, 0.7, xtol=1e-14)
    print("collinear zero (m1 n=%d): g_c2 = %.13f" % (nn, gc))
gcq = brentq(lambda g: mag(m2("col", g)), 0.505, 0.7, xtol=1e-13); print("collinear zero (dblquad): g_c2 = %.13f" % gcq)
