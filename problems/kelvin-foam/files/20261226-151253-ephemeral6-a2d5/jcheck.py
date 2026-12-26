import json, sys, numpy as np
from scipy.spatial import ConvexHull, Delaunay
def polyarea(P):
    c = P.mean(0); a = np.zeros(3)
    for k in range(len(P)): a += np.cross(P[k]-c, P[(k+1)%len(P)]-c)
    return np.linalg.norm(a)/2, a/2, c
for fn in sys.argv[1:]:
    d = json.load(open(fn)); L = np.array(d['lattice']); X = np.array(d['vertices_xyz']); n = d['cells']
    det = abs(np.linalg.det(L)); F = 0; planar = 0
    best = None
    for sign in [+1, -1]:
        faces = {i: [] for i in range(n)}; F = 0; planar = 0
        for f in d['films']:
            P = np.array([X[i] + np.array(s)@L for i, s in f['verts']])
            ar, av, c = polyarea(P); F += ar
            nn = av/np.linalg.norm(av); planar = max(planar, np.abs((P-c)@nn).max())
            i, j = f['cells']; sh = np.array(f['shift'])@L
            faces[i].append((P, ar)); faces[j].append((P - sign*sh, ar))
        vols = []; areaerr = 0; nf = []
        for i in range(n):
            pts = np.vstack([p for p, _ in faces[i]]); ch = ConvexHull(pts)
            vols.append(ch.volume); areaerr = max(areaerr, abs(ch.area - sum(a for _, a in faces[i])))
            nf.append(len(faces[i]))
        if best is None or areaerr < best[0]: best = (areaerr, sign, vols, nf, F, planar)
    areaerr, sign, vols, nf, F, planar = best
    vols = np.array(vols); V = det/n
    S = (2*F/n)/V**(2/3)
    from collections import Counter
    # MC coverage: random points; count cells containing (via hull of each cell + lattice images)
    print(fn, 'n', n, 'sign', sign, 'S %.13f' % S, 'vol rel spread %.1e' % ((vols.max()-vols.min())/V), 'sum-det %.1e' % (vols.sum()-det),
          'hull-vs-film area err %.1e' % areaerr, 'planarity %.1e' % planar, 'faces', Counter(nf))
