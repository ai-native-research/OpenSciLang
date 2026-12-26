import json,sys,numpy as np
from myfoam import setup,evaluate
from collections import Counter
for p in sys.argv[1:]:
    d=json.load(open(p)); M=setup(d,1)
    V0=abs(np.linalg.det(np.array(d['lattice'])))/M['n']
    area,V,*_=evaluate(M['Q0'],M['L0'],M,-1,1)
    # cell composition: faces per cell by polygon size
    comp=[Counter() for _ in range(d['cells'])]
    for f in d['films']:
        for c in f['cells']: comp[c][len(f['verts'])]+=1
    kinds=Counter(tuple(sorted(c.items())) for c in comp)
    print(d['name'],d['cells'],'S_flat=%.7f'%(area*2/M['n']/V0**(2/3)),'max|V/V0-1|=%.1e'%np.abs(V/V0-1).max(),dict(kinds))
