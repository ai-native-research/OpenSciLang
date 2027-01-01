"""python -B partial.py ../starter_data/proto_elamite.atf
Extraction adapted from release113/predict.py with corrected D."""
import sys, re, hashlib
from pathlib import Path
from itertools import permutations
from collections import Counter

def digest(x):
    return hashlib.sha256(x).hexdigest()
EXPECTED = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'

def table(keys, values):
    return dict(zip(('N' + k for k in keys.split()), values))
S = table('08A 01 14 34 48 45', [60, 120, 1200, 7200, 72000, 432000])
D = table('01 14 23 51 51G 54G', [120, 1200, 12000, 120000, 120000, 600000])
B = table('01 14 34 51 54', [120, 1200, 7200, 14400, 144000])
C = table('39C 30D 30C 24 39B 01 14 45 34 48 46', [1, 2, 4, 12, 24, 120, 720, 7200, 21600, 216000, 1296000])
tables = [S, D, B, C, {k + 'B': v for k, v in B.items()}, {k + '@b': v for k, v in C.items() if k not in ('N39C', 'N48', 'N46')}]

def value(q, t):
    total = 0
    for token in q.split():
        m = re.fullmatch('\\[?(\\d+)\\((N[\\w@]+)\\)[#?!\\]]*', token)
        if not m or m[2] not in t:
            return 0
        total += int(m[1]) * t[m[2]]
    return total

def records(raw):
    """Replicate ledger109 field extraction and retrospective split."""
    seen = set()
    for block in re.split(b'(?m)^&', raw)[1:]:
        key = block.split()[0]
        if int(digest(key)[:8], 16) % 100 >= 65 or key in [b'P008212', b'P009204']:
            continue
        if key in seen:
            raise ValueError('Duplicate ID')
        seen.add(key)
        rows = {'@obverse': [], '@reverse': []}
        side = None
        for l in block.decode().splitlines():
            l = l.strip()
            if l.startswith('@') and (not l.startswith('@column')):
                side = l.split()[0]
            if side not in rows or not re.match('^\\d', l):
                continue
            body = l.partition(' ')[2]
            a, c, b = body.partition(',')
            if not c:
                match = re.search('(?<!\\S)\\[?\\d+\\(N', body)
                if not match:
                    continue
                a, b = (body[:match.start()], body[match.start():])
            if b.strip():
                rows[side].append((a.strip(), b.strip()))
        o, r = rows.values()
        if o and len(r) >= 1:
            yield (key.decode(), len(o), o + r)
    if len(seen) != 1016:
        raise ValueError('Unexpected split')



raw=Path(sys.argv[1]).read_bytes()
if digest(raw)!=EXPECTED or not __debug__:sys.exit('Check digest and disable optimization')
from fractions import Fraction as F
from itertools import combinations
from math import factorial, prod

def tokens(label):
    return re.sub(r'[#!?\[\]]', '', label).split()

def terminal(label, compounds):
    x = (tokens(label) or ['-'])[-1]
    if re.fullmatch(r'M\d+\S*', x) or (compounds and re.fullmatch(r'\|M\d+.*\|', x)):
        return x
    return '-'

def assignments(pool, sizes):
    # All placements of distinct destination classes. Every placement
    # represents the same product of within-class factorials.
    if not sizes:
        yield ()
        return
    for group in combinations(pool, sizes[0]):
        for rest in assignments(tuple(i for i in pool if i not in group), sizes[1:]):
            yield (group,) + rest

def distribution(counts):
    d = Counter({0:1})
    for c in counts:
        out = Counter()
        for i,a in d.items():
            for j,b in c.items():
                out[i+j] += a*b
        d = out
    return d

def report(name, counts, observed):
    d = distribution(counts)
    total = sum(d.values())
    mean = F(sum(i*a for i,a in d.items()),total)
    p = F(sum(a for i,a in d.items() if i>=observed),total)
    print(name, 'observed',observed,'mean',mean,float(mean),'upper',p,float(p),
          'ways',dict(sorted((+d).items())))

def ids(group):
    return ','.join(str(i+1) for i in group) or '-'

def matches(groups, vectors, n):
    return {t: tuple(j for j,g in enumerate(groups)
                     if g and sum(v[i] for i in g)==v[n+j])
            for t,v in vectors.items()}

def evaluate(groups, vectors, n):
    # Filter after permutation so each group carries its size to its new R.
    good = matches(groups,vectors,n)
    return (max(map(len,good.values())),
            max(sum(len(groups[j])>=2 for j in js) for js in good.values()))

def tablet(k,n,f,compounds):
    m = len(f)-n
    if m<2:
        return
    vectors = {}
    for t,table0 in zip(('S','D','B','C','B#','C#'),tables):
        v = tuple(value(q,table0) for a,q in f)
        if min(v)>0:
            vectors[t] = v
    if not vectors:
        return
    equal = [t for t,v in vectors.items() if sum(v[:n])==sum(v[n:])]
    reverse = [tokens(a) for a,q in f[n:]]
    ends = [terminal(a,compounds) for a,q in f[:n]]
    links = [tuple(j for j,r in enumerate(reverse) if x!='-' and x in r) for x in ends]
    groups = tuple(tuple(i for i,b in enumerate(links) if b==(j,)) for j in range(m))
    sizes = tuple(map(len,groups))
    obs = evaluate(groups,vectors,n)
    good = matches(groups,vectors,n)
    print('\n',k,'O',n,'R',m,'equal',equal,'sizes',sizes,'scores',obs)
    for j,g in enumerate(groups):
        if g:
            print(' r'+str(j+1),'O',ids(g),'ends',*[ends[i] for i in g],
                  'hit',[t for t in good if j in good[t]],
                  ' '.join(f'{t}={sum(v[i] for i in g)}/{v[n+j]}' for t,v in vectors.items()))
    hist = {}
    for side,options,count in [
        ('R',permutations(groups),factorial(m)),
        ('O',assignments(tuple(range(n)),sizes),
         factorial(n)//(factorial(n-sum(sizes))*prod(map(factorial,sizes))))]:
        hist[side] = [Counter(),Counter()]
        for g in options:
            for h,x in zip(hist[side],evaluate(g,vectors,n)):
                h[x] += 1
        for h,x in zip(hist[side],obs):
            assert sum(h.values())==count and h[x]
        print(' ',side,'ways',count,*[dict(sorted(h.items())) for h in hist[side]])
    predictions = []
    hits = []
    for minimum in (1,2):
        predictions.append([f'{k}.r{j+1}' for j,g in enumerate(groups) if len(g)>=minimum])
        hits.append([f'{k}.r{j+1}' for j,g in enumerate(groups)
                     if len(g)>=minimum and any(j in js for js in good.values())])
    # On observed data all individually hit fields are jointly achievable.
    assert tuple(map(len,hits))==obs
    return k,bool(equal),m,predictions,hits,hist

def run(compounds):
    print('\nINCLUDE INTACT COMPOUNDS',compounds,'units 1/120 N01',
          'scores and histograms ordered bestHits then merged')
    rows = [r for args in sorted(records(raw)) if (r:=tablet(*args,compounds))]
    unequal = [r for r in rows if not r[1]]
    for label,sample,size in [('all',rows,26),('unequal',unequal,21),
                              ('unequal-minus-P009365',[r for r in unequal if r[0]!='P009365'],20)]:
        assert len(sample)==size
        print('\nSAMPLE',label,size,'R fields',sum(r[2] for r in sample),*[r[0] for r in sample])
        for i,metric in enumerate(('bestHits','merged')):
            print(metric)
            for col,name in [(3,'predictions'),(4,'hits')]:
                fields = [x for r in sample for x in r[col][i]]
                print(name,len(fields),'on',sum(bool(r[col][i]) for r in sample),'tablets',*fields)
            for side in 'RO':
                report(side,[r[5][side][i] for r in sample],len(fields))

if __name__=='__main__':
    run(False)
    run(True)
