# Independent periodic power (Laguerre) diagram: cells via HalfspaceIntersection, volumes/areas via ConvexHull
import numpy as np, itertools
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import brentq

def cells(sites, weights, L, rng=1):
    """sites in fractional coords of lattice L (rows). returns list of (vol, area, nfaces, facehist)"""
    X = np.array(sites) @ L
    out = []
    shifts = np.array(list(itertools.product(range(-rng, rng+1), repeat=3))) @ L
    for i, xi in enumerate(X):
        hs = []
        for j, xj in enumerate(X):
            for s in shifts:
                y = xj + s
                if i == j and np.allclose(s, 0): continue
                # power bisector: |x-xi|^2 - wi <= |x-y|^2 - wj -> 2(y-xi).x <= |y|^2-|xi|^2 - wj + wi
                nrm = 2*(y - xi); off = -(y@y - xi@xi - weights[j] + weights[i])
                hs.append(np.r_[nrm, off])
        hs = np.array(hs)
        h = HalfspaceIntersection(hs, xi)
        P = h.intersections
        ch = ConvexHull(P)
        # count faces: merge coplanar triangles
        eqs = np.round(ch.equations, 9)
        uniq = {}
        for k, e in enumerate(eqs):
            uniq.setdefault(tuple(e), []).append(k)
        fh = {}
        for key, tris in uniq.items():
            vs = set(ch.simplices[tris].ravel())
            fh[len(vs)] = fh.get(len(vs), 0) + 1
        out.append((ch.volume, ch.area, len(uniq), dict(sorted(fh.items()))))
    return out

def S_of(res, detL):
    n = len(res); V = detL / n
    A = np.mean([r[1] for r in res])
    return A / V**(2/3), [r[0] for r in res]
