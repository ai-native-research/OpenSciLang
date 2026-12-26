import json, math, numpy as np
from lat import sums
from search import reduce
R = json.load(open('search.json'))
def acc(p, Rc=25):
    L = np.array([[p[0],0,0],[p[1],p[2],0],[p[3],p[4],p[5]]]); f = np.vstack([[0,0,0], np.reshape(p[6:], (2,3))])
    X = (f % 1) @ L; B = reduce(L)
    S6, S12, dmin, c = sums(B, X, Rc)
    n = 3/abs(np.linalg.det(B)); S6 += 4*math.pi*n/(3*Rc**3); S12 += 4*math.pi*n/(9*Rc**9)
    E = -S6*S6/(2*S12); s = (S12/S6)**(1/6)
    # neighbour distances at optimal scale (first 14 of atom 0)
    return E, s*dmin
for seed, e, p in R[:8]:
    E, d = acc(p); print(seed, 'search(Rc=3.2) %.7f  accurate(Rc=25, tail est) %.9f  nn at opt scale %.5f' % (e, E, d))
