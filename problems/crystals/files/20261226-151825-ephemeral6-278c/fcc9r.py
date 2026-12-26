import math, numpy as np
from lat import *
seq='ABABCBCAC'; print('Hagg symbols of 9R', hagg(seq), '(minimal period should be 3)')
Rc = 40.0
# FCC, nn distance 1: lattice basis
B = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]) / math.sqrt(2)
S6, S12, dmin, c = sums(B, [[0, 0, 0]], Rc)
t = tail6(Rc, dmin / 2)
print('FCC Rc=%g: S6_trunc=%.10f S12_trunc=%.10f dmin=%.6f tail6<=%.3e' % (Rc, S6, S12, dmin, t))
print('  float energy (trunc) %.10f' % (-S6**2/(2*S12)))
Elo = -(S6 + t)**2 / (2 * S12)
print('  rigorous-ish lower bound E_FCC >= %.10f' % Elo)
for H in [math.sqrt(2/3)]:
    B9, X9 = ninerR(H)
    S6, S12, dmin, c = sums(B9, X9, Rc)
    print('ideal 9R H=%.9f: S6=%.10f S12=%.10f, trunc energy (upper bound, Rc*s>1) %.10f, s=%.6f' % (H, S6, S12, -S6**2/(2*S12), (S12/S6)**(1/6)))
