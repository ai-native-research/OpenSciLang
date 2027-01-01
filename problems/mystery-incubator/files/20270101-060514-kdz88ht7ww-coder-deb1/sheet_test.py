"""Re-evaluate c706 sheet attribution without splitting leaves.
Python 3.10+, standard library. python sheet_test.py ZL3b-n.txt > sheet_results.json
"""
import collections as co
import hashlib
import itertools as it
import json
import math
from pathlib import Path
import re
import statistics as st
import sys

def parse(path):
    data = Path(path).read_bytes()
    assert hashlib.sha256(data).hexdigest() == 'bf5b6d4ac1e3a51b1847a9c388318d609020441ccd56984c901c32b09beccafc'
    meta, words = {}, co.defaultdict(co.Counter)
    for line in data.decode().splitlines():
        head = re.match(r'^<(f\d+[rv]\d*)>', line)
        if head:
            meta[head[1]] = dict(re.findall(r'\$([A-Z])=([^\s>]+)', line))
        m = re.match(r'^<(f\d+[rv]\d*)\.\d+,.P[^>]*>\s+(.*)$', line)
        if m:
            s = re.sub(r'<![^>]*>', '', m[2])
            s = re.sub(r'\[[^\]]*\]', lambda a: a[0][1:].split(':')[0], s)
            s = re.sub(r'<[^>]+>', ' ', s)
            words[m[1]].update(filter(None, (re.sub('[^a-z]', '', part)
                                             for part in re.split(r'[., ]', s))))
    return meta, words

def expected(pages, words):
    """Expected sum over pages and types of x log2(x), conditional on pool.
    x ~ Hypergeom(pool size N, type count k, side size n); terms x=0,1 vanish.
    All other MI terms cancel when page lengths and total type counts are fixed.
    """
    pool = co.Counter()
    for p in pages:
        pool.update(words[p])
    N = pool.total()
    sizes = co.Counter(words[p].total() for p in pages)
    def moment(k, n):
        den = math.comb(N, k)
        return math.fsum(x * math.log2(x) *
                         (math.comb(n, x) * math.comb(N-n, k-x) / den)
                         for x in range(max(2, k+n-N), min(k,n)+1))
    return math.fsum(a*b*moment(k,n) for k,a in co.Counter(pool.values()).items()
                     if k > 1 for n,b in sizes.items())

def audit(meta, words, block, mode):
    bysheet = co.defaultdict(list)
    extant = sorted({int(re.match(r'f(\d+)', f)[1]) for f in meta})
    for f, m in meta.items():
        if tuple(m.get(i) for i in 'ILH') == tuple(block) and words[f].total() >= 20:
            bysheet[m['Q'],m['B']].append(f)
    fixed, pairs = [], co.defaultdict(list)
    for (q,b), sides in bysheet.items():
        leaves = sorted({int(re.match(r'f(\d+)', f)[1]) for f in sides})
        if len(leaves) == 2 and set(sides) == {f'f{i}{s}' for i in leaves for s in 'rv'}:
            if mode != 'nonadjacent' or extant.index(leaves[1])-extant.index(leaves[0]) > 1:
                pairs[q].append(tuple(leaves))
        elif mode == 'full':
            fixed.append(sides)
    if mode != 'full':
        pairs = {q:ps for q,ps in pairs.items() if len(ps) >= 2}
    def pages(i,j):
        return [f'f{a}{s}' for a in (i,j) for s in 'rv']
    sides = list(it.chain.from_iterable(fixed)) + [
        f for ps in pairs.values() for i,j in ps for f in pages(i,j)]
    n = sum(words[f].total() for f in sides)
    obs = math.fsum(x*math.log2(x) for p in sides for x in words[p].values())
    glob = expected(sides, words)
    offset = math.fsum(expected(ps,words) for ps in fixed) - glob
    scores = []
    for ps in pairs.values():
        left,right = zip(*ps)
        assert max(left) < min(right)
        matrix = {(i,j):expected(pages(i,j),words) for i in left for j in right}
        scores.append([math.fsum(matrix[a] for a in zip(left,perm))
                       for perm in it.permutations(right)])
    # First permutation is observed. Total inter-leaf distance stays fixed.
    fractions = [(offset+math.fsum(combo))/(obs-glob) for combo in it.product(*scores)]
    real = fractions[0]
    avg = st.mean(fractions)
    return dict(block=block,mode=mode,sides=len(sides),tokens=n,pairs=pairs,
                fixed=fixed,total_excess_bits=(obs-glob)/n,
                real=real,null_mean=avg,delta=real-avg,
                delta_bits=(real-avg)*(obs-glob)/n,
                null_min=min(fractions),null_max=max(fractions),
                assignments=len(fractions),
                p_upper=sum(x>=real-1e-12 for x in fractions)/len(fractions))

if __name__ == '__main__':
    meta, words = parse(sys.argv[1])
    rows = [audit(meta,words,b,m) for b in ('HA1','BB2','SB3')
            for m in ('full','complete','nonadjacent')]
    for row in rows[:3]:
        quires = set(row['pairs']) | {meta[side]['Q'] for group in row['fixed'] for side in group}
        row['omit_quire'] = {}
        for q in sorted(quires):
            partial = {f:v for f,v in meta.items() if v['Q'] != q}
            result = audit(partial,words,'HA1',row['mode'])
            keys = ('tokens','sides','delta','delta_bits','assignments','p_upper')
            row['omit_quire'][q] = {k:result[k] for k in keys}
    print(json.dumps(rows, indent=2))
