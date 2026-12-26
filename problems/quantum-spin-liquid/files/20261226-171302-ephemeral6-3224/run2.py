import numpy as np
from lsw import m1, mag
from nearhalf import delta_gl, delta_quad
print("cross-check against generic code (lsw.m1, n=80):")
for st, g, e in [("neel", 0.49, 0.01), ("neel", 0.45, 0.05), ("col", 0.51, 0.01), ("col", 0.6, 0.1)]:
    print(st, g, " generic delta=%.12f  nearhalf GL=%.12f  quad=%.12f" % (0.5 - mag(m1(st, g, n=80)), delta_gl(st, e), delta_quad(st, e)))
