#!/usr/bin/env python3
"""Audit 150-water XYZ coverage in a clean snapshot with this contribution overlaid.
Only read data. Extra inputs in a later tree are reported, never silently included.
dainuofei, CC BY 4.0.
"""
from collections import Counter
from hashlib import sha256
from sources import FILES, HERE, frames, require, rows, stored, verify_tools, raw_paths

R297 = '20261226-115759-gavinnull-f546'
LATE = '20261226-161604-ephemeral6-a5b6'
R388 = '20261226-181827-ephemeral6-5432'
REPEAT = 'ice-charge-window/xyz/inputs.xyz'


def main():
    verify_tools()
    coords = {}
    for path in sorted(FILES.rglob('*.xyz')):
        if HERE in path.parents:
            continue
        for k,block in enumerate(frames(path),1):
            if block.startswith('450\n'):
                coords[path.relative_to(FILES).as_posix(),k] = block
    print('all 450-atom frames outside this contribution',len(coords),
          Counter(p.split('/')[0] for p,_ in coords))
    needed = {}
    for r in rows('data/inputs.csv'):
        if r['stage'] in ('old','recent'):
            needed[r['path'],int(r['frame'])] = r['sha256']
    require(len(needed)==27,'main starts')
    pieces = []
    for r in rows('data/extra/inputs.csv'):
        src = R297+'/'+r['path']
        needed[src,1] = r['sha256']
        pieces.append((FILES/src).read_bytes())
    joined = b''.join(pieces)
    require(len(needed)==41 and joined==stored('data/extra/inputs.xyz').read_bytes(),
            'concatenation of original 14 files')
    print('14 unchanged files joined',sha256(joined).hexdigest())
    late = rows('data/extra/duplicates.csv')
    require(len(late)==42,'later checks')
    for j,r in enumerate(late):
        key = LATE+'/'+r['input'],int(r['frame'])
        if j<14:
            needed[key] = r['sha256_lf']
        require(needed[key]==r['sha256_lf'],'late input')
    require(len(needed)==55,'public starts')
    for key,digest in needed.items():
        require(sha256(coords[key].encode()).hexdigest()==digest,key)
    for k in range(13,25):
        lines = coords[REPEAT,k].splitlines()
        name, = [v[6:] for v in lines[1].split() if v.startswith('input=')]
        require((name,1) in needed and lines[2:]==coords[name,1].splitlines()[2:],
                ('repeat',k,name))
    for r in rows('data/recent/origins.csv'):
        key = R388+'/'+r['path'],1
        require(sha256(coords[key].encode()).hexdigest()==r['sha256_lf'],key)
        needed[key] = r['sha256_lf']
    require(len(needed)==61,'including six additional public starts')
    extra = set(coords)-set(needed)-{(REPEAT,k) for k in range(13,25)}
    print('other 150-water frames beyond this snapshot',sorted(extra))
    require(len(raw_paths())==59 and len(rows('data/extra/runs.csv'))==4,'search outputs')
    print('27 + 14 + 14 + 6 public, 12 repackaged, 59 + 4 selected by search')


if __name__=='__main__':
    main()
