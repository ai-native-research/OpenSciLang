import sys, numpy as np, json, itertools, mpmath as mp
from scipy.spatial import HalfspaceIntersection, ConvexHull
def poly(normals, h):
    N = np.array(normals, float); h = np.array(h, float)
    hs = np.c_[N, -h]; P = HalfspaceIntersection(hs, np.zeros(3)).intersections
    ch = ConvexHull(P); V = ch.volume; A = ch.area
    on = [np.where(np.abs(P@N[i]-h[i]) < 1e-9)[0] for i in range(len(N))]
    Lam = 0; D = 0; M = 0; ne = 0; angs = []
    for i, j in itertools.combinations(range(len(N)), 2):
        common = np.intersect1d(on[i], on[j])
        if len(common) < 2: continue
        Q = P[common]; l = max(np.linalg.norm(a-b) for a in Q for b in Q)
        if l < 1e-9: continue
        alpha = np.pi - np.arccos(np.clip(N[i]@N[j], -1, 1))
        ne += 1; Lam += l; D += l*(2*np.pi/3 - alpha); M += 0.5*l*(np.pi-alpha); angs.append(np.degrees(alpha))
    nf = sum(1 for o in on if len(o) >= 3)
    s = V**(1/3)
    return dict(S=A/V**(2/3), D=D/s, faces=nf, edges=ne, Lam=Lam/s, M=M/s, minang=min(angs), maxang=max(angs), V=V, A=A)
def show(name, r): print(f"{name:22s} F={r['faces']:3d} E={r['edges']:3d} S={r['S']:.6f} D/V^1/3={r['D']:+.4f} ang[{r['minang']:.2f},{r['maxang']:.2f}]  S^2/3-M={r['S']**2/3-r['M']:.4f}")
perm = lambda v: set(itertools.permutations(v))
signs = lambda v: {tuple(s*x for s, x in zip(sg, v)) for sg in itertools.product([1,-1], repeat=3)}
cube = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
show('cube', poly(cube, [1]*6))
to = cube + [tuple(np.array(v)/np.sqrt(3)) for v in signs((1,1,1))]
show('trunc octahedron', poly(to, [2]*6 + [3/np.sqrt(3)]*8))
rd = [tuple(np.array(v)/np.sqrt(2)) for p in perm((1,1,0)) for v in signs(p)]; rd = list(set(rd))
show('rhombic dodecahedron', poly(rd, [1]*len(rd)))
g = (1+5**.5)/2
dd = list({tuple(np.array(v)/np.linalg.norm(v)) for p in [(0,1,g),(1,g,0),(g,0,1)] for v in signs(p)})
show('regular dodecahedron', poly(dd, [1]*12))
hexp = [(np.cos(k*np.pi/3), np.sin(k*np.pi/3), 0) for k in range(6)] + [(0,0,1),(0,0,-1)]
show('hex prism h=2*apothem', poly(hexp, [1]*8))
d = json.load(open(sys.argv[1]))
print([k for k in d])
r = poly(d['normals'], d.get('h', d.get('offsets', d.get('heights'))))
show('13-face (attachment)', r); 
ch = ConvexHull(HalfspaceIntersection(np.c_[np.array(d['normals']), -np.array(d.get('h', d.get('offsets', d.get('heights'))))], np.zeros(3)).intersections)
print('hull V', ch.volume, 'nverts', len(ch.vertices))
mp.mp.dps = 30
s0 = mp.cbrt(36*mp.pi)
dome = lambda c: s0*(1+c*mp.pi/12)**(mp.mpf(2)/3)/(1+c**2/6)
tent = lambda c: s0*(1+c*mp.pi/8)**(mp.mpf(2)/3)/mp.sqrt(1+c**2)
print('dome c=1/2', dome(mp.mpf(1)/2)); cs = mp.findroot(lambda c: mp.diff(dome, c), 0.48); print('dome opt c', cs, dome(cs))
print('tent c=1/4', tent(mp.mpf(1)/4)); ct = mp.findroot(lambda c: mp.diff(tent, c), 0.25); print('tent opt', ct, tent(ct))
# long box
for Lb in [10., 100.]:
    e = Lb**-0.5; r = poly(cube, [Lb/2, Lb/2, e/2, e/2, e/2, e/2]); print('box', Lb, r['S'], 4*Lb**.5+2/Lb, r['D'], 2*np.pi/3*Lb+4*np.pi/3*Lb**-.5)
