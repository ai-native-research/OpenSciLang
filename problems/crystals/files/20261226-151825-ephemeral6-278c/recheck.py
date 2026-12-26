import json, math, numpy as np, sys
from fractions import Fraction as Fr
from scipy.optimize import minimize
from lat import sums, ninerR, tail6
D = sys.argv[1]
def E(B, X, Rc, corr=True):
    B = np.asarray(B, float); S6, S12, dmin, c = sums(B, X, Rc)
    if corr:  # continuum tail estimate (not rigorous), density n = m/vol
        n = len(X) / abs(np.linalg.det(B)); S6 += 4*math.pi*n/(3*Rc**3); S12 += 4*math.pi*n/(9*Rc**9)
    return -S6*S6/(2*S12)
# 1) author's rational 9R
j = json.load(open(D + '/9r.json'))
B = np.array([[float(Fr(x)) for x in r] for r in j['cell']]); F = np.array([[float(Fr(x)) for x in r] for r in j['atoms']])
print('9r.json: trunc Rc=30 (upper bound) %.10f ; with tail est %.10f' % (E(B, F @ B, 30, False), E(B, F @ B, 30)))
# 2) relaxed 9R in my parametrisation: layer step H, h-layer displacement d (h layers: index i with seq[i-1]==seq[i+1])
seq = 'ABABCBCAC'
def nine(p, Rc=12):
    H, d = p; B9, X9 = ninerR(H)
    X9 = np.array(X9)
    for i in range(9):
        if seq[i-1] == seq[(i+1) % 9]:  # h-type
            # displace towards the nearer c layer: sign by which neighbour is c-type
            pass
    return E(B9, X9, Rc)
r = minimize(lambda p: nine([p[0], 0]), [math.sqrt(2/3)], method='Nelder-Mead', options={'xatol':1e-9,'fatol':1e-13})
print('9R relax H only (Rc=12, tail est): H=%.9f E=%.10f; at Rc=30: %.10f' % (r.x[0], r.fun, nine([r.x[0],0], 30)))
# 3) run11 endpoints
R = json.load(open(D + '/run11.json')); R.sort(key=lambda t: t['e'])
for t in R[:3] + R[36:38] + R[-2:]:
    x = t['x']; cell = np.array([[x[0],0,0],[x[1],x[2],0],[x[3],x[4],x[5]]]); fr = np.array([[0,0,0], x[6:9], x[9:12]])
    print('%-7s author e=%.10f  mine(Rc=20,tail est)=%.10f' % (t['tag'], t['e'], E(cell, (fr % 1) @ cell, 20)))
