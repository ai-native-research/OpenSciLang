"""python -B strata.py ../starter_data/proto_elamite.atf
Extraction adapted from release114/partial.py with corrected D."""
import sys, re, hashlib
from pathlib import Path
from itertools import product, combinations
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
        layout = []
        column = 0
        for l in block.decode().splitlines():
            l = l.strip()
            if l.startswith('@') and (not l.startswith('@column')):
                side = l.split()[0]
                column = 0
            elif l.startswith('@column'):
                column += 1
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
                if side == '@obverse':
                    layout.append((column, l.split()[0]))
        o, r = rows.values()
        if o and len(r) >= 1:
            yield (key.decode(), len(o), o + r, layout)
    if len(seen) != 1016:
        raise ValueError('Unexpected split')



raw=Path(sys.argv[1]).read_bytes()
if digest(raw)!=EXPECTED or not __debug__:sys.exit('Check digest and disable optimization')
from fractions import Fraction as F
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

def tablet(k,n,f,layout):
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
    if equal:
        return
    reverse = [tokens(a) for a,q in f[n:]]
    ends = [terminal(a,False) for a,q in f[:n]]
    links = [tuple(j for j,r in enumerate(reverse) if x!='-' and x in r) for x in ends]
    groups = tuple(tuple(i for i,b in enumerate(links) if b==(j,)) for j in range(m))
    # Singletons and unassigned labels are equivalent for the merged statistic.
    merged = tuple(g if len(g)>=2 else () for g in groups)
    def score(g):
        return max(map(len,matches(g,vectors,n).values()))
    obs = score(merged)
    suffix = [re.fullmatch(r"[0-9]+'?([a-z]*)\.",line)[1] for _,line in layout]
    features = dict(
        col=[c for c,_ in layout],
        depth=list(map(len,suffix)),
        slot=suffix, ordinal=[x or "a" for x in suffix],
        denom=[tuple(re.findall(r'\((N[\w@]+)\)',q)) for _,q in f[:n]])
    assert all(len(x)==n for x in features.values())
    print('\n',k,'O',n,'R',m,'tables',*vectors,'merged',sum(map(bool,merged)),'hits',obs)
    print('columns',*features['col'],'lines',*[l for _,l in layout])
    print('denom',*['+'.join(d) for d in features['denom']])
    for j,g in enumerate(merged):
        if g:
            print('r'+str(j+1),'O',ids(g),'ends',*[ends[i] for i in g],
                  *[f'{t}={sum(v[i] for i in g)}/{v[n+j]}' for t,v in vectors.items()])
    cache = {}
    stats = {}
    for name,keys in models:
        blocks = {}
        for i in range(n):
            blocks.setdefault(tuple(features[key][i] for key in keys),[]).append(i)
        pools = tuple(map(tuple,blocks.values()))
        if pools not in cache:
            choices = []
            ways = 1
            movable = set()
            positions = 0
            for pool in pools:
                sizes = tuple(len(set(pool).intersection(g)) for g in merged)
                rem = len(pool)-sum(sizes)
                ways *= factorial(len(pool))//(factorial(rem)*prod(map(factorial,sizes)))
                changing = [j for j,x in enumerate(sizes) if 0<x<len(pool)]
                if changing:
                    positions += len(pool)
                    movable.update(changing)
                choices.append(assignments(pool,sizes))
            hist = Counter()
            for placement in product(*choices):
                g = tuple(tuple(i for part in parts for i in part) for parts in zip(*placement))
                hist[score(g)] += 1
            assert sum(hist.values())==ways and hist[obs] and bool(movable)==(ways>1)
            cache[pools] = (positions,len(movable),hist)
        stats[name] = cache[pools]
    for pools,(positions,num,h) in cache.items():
        print('blocks','/'.join(map(ids,pools)),'movingO',positions,'movingRgroups',num,
              'ways',dict(sorted(h.items())),'models',*[a for a,b in stats.items() if b is cache[pools]])
    return k,n,sum(map(bool,merged)),obs,stats

# Exact suffix already determines depth. Include an ordinal sensitivity
# where unsuffixed lines share the first slot with a.
models = [('+'.join(keys) or 'free',keys)
          for c in [(),('col',)] for s in [(),('depth',),('slot',),('ordinal',)]
          for d in [(),('denom',)] for keys in [c+s+d]]

if __name__=='__main__':
    print('release114 split 1016; corrected D; merged O only; units 1/120 N01')
    rows = [r for args in sorted(records(raw)) if (r:=tablet(*args))]
    for sample,size in [(rows,21),([r for r in rows if r[0]!='P009365'],20)]:
        assert len(sample)==size
        obs = sum(r[3] for r in sample)
        pred = sum(r[2] for r in sample)
        assert (obs,pred)==((4,10) if size==21 else (3,9))
        print('\nSAMPLE',size,'O',sum(r[1] for r in sample),'merged',pred,'hits',obs)
        for name,_ in models:
            stats = {k:data[name] for k,n,p,o,data in sample}
            moving = [k for k,(x,y,h) in stats.items() if y]
            variable = [k for k,(x,y,h) in stats.items() if len(h)>1]
            counts = [h for x,y,h in stats.values()]
            print(name,'movingO',sum(x for x,y,h in stats.values()),
                  'movingGroups',sum(y for x,y,h in stats.values()),
                  'movingTablets',len(moving),*moving,'variable',len(variable),*variable,
                  'forcedHits',sum(map(min,counts)))
            report(name,counts,obs)
            if name=='free':
                dist = distribution(counts)
                assert F(sum(v for x,v in dist.items() if x>=obs),sum(dist.values())) == (
                    F(41,396900) if size==21 else F(109,51975))

