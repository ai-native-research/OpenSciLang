"""Optional interval check of classification, using ice-charge-window.
Requires python-flint (tested 0.9.0). No NumPy needed. dainuofei, CC BY 4.0.
"""
import hashlib
import sys

from sources import stored, FILES, verify_tools, require

verify_tools()
PREV = FILES/'ice-charge-window'
for name, expected in (
    ('bank.py', '920a4d52265a5e05c2ae6d3f6d152e95548730f20e23ee4b6a31dad32dda4f96'),
    ('cores.py', '204fc9615ae62f4a159c3568573b8c6c4cb9dc1414d7e3d99df2d3371fe3df43')
):
    require(hashlib.sha256((PREV/name).read_bytes()).hexdigest()==expected, name)
sys.path.insert(0, str(PREV))
from bank import frames
from cores import verify, B, integer, UNIT


def connected(atoms):
    """Check both water.py geometry tests with a 0.0001 A margin.
    Moving two endpoints by 1e-5 per component changes distance by less.
    """
    p = [tuple(map(integer, r)) for r in atoms[::3]]
    dmin = (23*UNIT//10 + UNIT//10000)**2
    dmax = (4*UNIT - UNIT//10000)**2
    links = [[] for _ in p]
    for i, (x, y, z) in enumerate(p):
        for j, (a, b, c) in enumerate(p[:i]):
            d2 = (x-a)**2 + (y-b)**2 + (z-c)**2
            require(d2 > dmin, 'too close')
            if d2 < dmax:
                links[i].append(j)
                links[j].append(i)
    queue = [0]
    visited = {0}
    for i in queue:
        for j in links[i]:
            if j not in visited:
                visited.add(j)
                queue.append(j)
    require(len(visited)==len(p), 'not connected')


def main():
    print('file,frame,source,width,core,edges,refined,ambiguous')
    for filename in ('frames','exchange'):
        text = stored('data/'+filename+'.xyz').read_text(encoding='utf8')
        for row, (meta, atoms) in enumerate(frames(text), 1):
            connected(atoms)
            for width in ('1e-5','1e-6','1e-7','1e-8'):
                try:
                    _, core, n, r, u = verify(atoms,B(width))
                except ValueError:
                    if width=='1e-8':
                        raise
                    continue
                break
            if 'core' in meta:
                require(len(core)==int(meta['core']),'different core')
            print(filename,row,meta.get('source',meta.get('oxygen')),width,len(core),
                  n,r,u,sep=',')


if __name__ == '__main__':
    main()
