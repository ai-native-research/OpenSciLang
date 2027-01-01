"""python replicate.py ../starter_data/ZL3b-n.txt (Python 3.10+, standard library)"""
import sys, re, hashlib
from pathlib import Path
from collections import defaultdict, Counter
from math import lcm, prod
from itertools import permutations, product
from bisect import bisect_left

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == 'bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc'
meta, tokens = {}, defaultdict(list)
for line in raw.decode().splitlines():
    m = re.match(r'^<f(\d+)([rv])(\.\d+,.P[^>]*)?>\s+(.*)', line)
    if not m:
        continue
    num, side, locus, body = m.groups()
    page = int(num), side
    if not locus:
        meta[page] = dict(re.findall(r'\$([A-Z])=([^\s>]+)', body))
        continue
    body = re.sub(r'<![^>]*>', '', body)
    body = re.sub(r'\[([^:\]]*)(?::[^\]]*)?\]', r'\1', body)
    for piece in re.split(r'<[^>]+>|[., ]+', body):
        word = re.sub('[^a-z]', '', piece)
        if word:
            tokens[page].append(word)

groups = {'HA1':'ABCDEFG', 'BB2':'M', 'SB3':'T'}
def sample(skip):
    out = {}
    for label, quires in groups.items():
        for q in quires:
            order = sorted(i for (i,s),t in meta.items() if s=='r' and t['Q']==q)
            sheets = defaultdict(list)
            for i in order:
                b = meta[i,'r']['B']
                assert (meta[i,'v']['Q'],meta[i,'v']['B']) == (q,b)
                sheets[b].append(i)
            pairs = []
            for leaves in sheets.values():
                if len(leaves)!=2:
                    continue
                a,b = leaves
                if skip and order.index(b)==order.index(a)+1:
                    continue
                if all(len(tokens[p])>=20 and ''.join(meta[p].get(k,'') for k in 'ILH')==label
                       for p in product(leaves,'rv')):
                    pairs.append((a,b))
            if len(pairs)>=2:
                out[q] = pairs
    return out

strict, reduced = sample(False), sample(True)
assert [sum(map(len,s.values())) for s in (strict,reduced)] == [28,18]
pages = {p for pairs in strict.values() for pair in pairs for p in product(pair,'rv')}

def contrasts(normalized):
    # One common integer scale keeps every comparison exact.
    scale = lcm(*(len(tokens[p]) for p in pages))
    if normalized:
        scale *= lcm(*(len(w)+1 for p in pages for w in tokens[p]))
    vectors = defaultdict(Counter)
    for i,s in pages:
        words = tokens[i,s]
        unit = (1 if s=='r' else -1)*(scale//len(words))
        for w,n in Counter(words).items():
            weight = n*unit//(len(w)+1 if normalized else 1)
            for pair in zip('^'+w,w+'$'):
                vectors[i][pair] += weight
    return vectors, 2*scale**2

def score(x,y):
    # D = -(early r-v) dot (late r-v) / 2
    parts = [0,0,0]
    for k,v in x.items():
        j = 0 if k[0]=='^' else 1 if k[1]=='$' else 2
        parts[j] -= v*y[k]
    return [sum(parts),*parts]

def assignments(pairs):
    left,right = zip(*pairs)
    table = {(a,b):score(vec[a],vec[b]) for a,b in product(left,right)}
    return list(zip(*[tuple(map(sum,zip(*(table[t] for t in zip(left,perm)))))
                      for perm in permutations(right)]))

def report(name,blocks):
    n = sum(map(len,blocks.values()))
    arrays = sorted([assignments(v) for v in blocks.values()],key=lambda a:-len(a[0]))
    for part,columns in zip(('total','initial','final','internal'),zip(*arrays)):
        obs = sum(c[0] for c in columns)
        count = prod(map(len,columns))
        avg_num = sum(sum(c)*(count//len(c)) for c in columns)
        # Count all Cartesian sums >= identity, retaining duplicate scores.
        a,b = [0],[0]
        for c in columns:
            if len(a)>len(b):
                a,b = b,a
            a = [u+v for u in a for v in c]
        a.sort()
        hits = sum(len(a)-bisect_left(a,obs-v) for v in b)
        d = divisor*n
        print(name,n,part,f'{obs/d:.10f}',f'{avg_num/(count*d):.10f}',
              f'{(obs*count-avg_num)/(count*d):.10f}',f'{hits}/{count}')

for normalized in (False,True):
    vec,divisor = contrasts(normalized)
    print('equal word mass' if normalized else 'counts per word')
    print('group n component D mean excess upper')
    for subset in (strict,reduced):
        report('all',subset)
        for label,qs in groups.items():
            report(label,{q:v for q,v in subset.items() if q in qs})
