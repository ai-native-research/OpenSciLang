"""python -B transfer.py ../starter_data/proto_elamite.atf
Standalone from release114/partial.py and extend115/extend.py with corrected D."""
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


# Ellipsis extraction and grouping from extend115/extend.py
p=sys.modules[__name__]
faces = ('@obverse','@reverse')
def vectors(fields):
    for name,t in zip('S D B C B# C#'.split(),p.tables):
        v = tuple(p.value(q,t) for a,q in fields)
        if v and min(v)>0:
            yield name,v

# Use release114 itself for baseline and split validation.
base = {k:(n,dict(vectors(f))) for k,n,f in p.records(p.raw) if dict(vectors(f))}
assert len(base)==98
samples = {'ellipsis':[], 'bare-n':[], 'partial':[]}
seen=set()
checked=set()
for block in re.split(b'(?m)^&',p.raw)[1:]:
    key=block.split()[0]
    if int(p.digest(key)[:8],16)%100>=65 or key in (b'P008212',b'P009204'):
        continue
    k=key.decode()
    seen.add(k)
    rows={s:[] for s in faces}
    omitted=[]
    audit=[]
    side=None
    for line in block.decode().splitlines():
        l=line.strip()
        if l.startswith('@') and not l.startswith('@column'):
            side=l.split()[0]
        if not re.match(r'^\d',l):
            continue
        body=l.partition(' ')[2]
        a,c,q=body.partition(',')
        if not c:
            m=re.search(r'(?<!\S)\[?(?:\d+|n)\([Nn]',body)
            if not m:
                audit.append((side,'no-field',l))
                continue
            a,q=body[:m.start()],body[m.start():]
        q=q.strip()
        if not q or side not in faces:
            audit.append((side,'outside' if q else 'empty',l))
        elif not all(re.fullmatch(r'\[?\d+\(N[\w@]+\)[#?!\]]*',x) for x in q.split()):
            omitted.append(q)
            audit.append((side,'OMIT',l))
        else:
            rows[side].append((a.strip(),q))
            audit.append((side,side[1].upper()+str(len(rows[side])),l))
    o,r=rows.values()
    n,m=len(o),len(r)
    f=o+r
    v=dict(vectors(f))
    if not n or not m or not v:
        continue
    if k in base:
        assert base[k]==(n,v)
        checked.add(k)
        continue
    assert omitted
    tier='partial' if any(re.search(r'\([Nn]',q) for q in omitted) else 'bare-n' if 'n' in omitted else 'ellipsis'
    assert tier=='partial' or set(omitted)<={'[...]','n'}
    samples[tier].append((k,n,f,v,audit))
assert len(seen)==1016 and checked==base.keys()
assert list(map(len,samples.values()))==[93,2,64]

def groups_for(n,f):
    reverse=[p.tokens(a) for a,q in f[n:]]
    ends=[p.terminal(a,False) for a,q in f[:n]]
    links=[tuple(j for j,r in enumerate(reverse) if x!='-' and x in r) for x in ends]
    return tuple(tuple(i for i,b in enumerate(links) if b==(j,)) for j in range(len(reverse)))


from itertools import permutations, combinations
from math import comb
from functools import cache


from itertools import product

def ways(pool, sizes):
    return factorial(len(pool))//factorial(len(pool)-sum(sizes))//prod(map(factorial,sizes))

def intersections(blocks, active, w, n):
    """Single-table exact factorial moments. Draw only groups required to hit.
    Unrestricted remaining groups fill the residual positions multinomially."""
    values=[]
    pools=[]
    for pool,sizes in blocks:
        val,cnt=zip(*sorted(Counter(w[i] for i in pool).items(),reverse=True))
        values.append(val)
        pools.append(cnt)

    def draws(b,c,s,target,i=0):
        if not s:
            yield c,target,1
            return
        v=values[b]
        if i==len(c) or target<s*v[-1] or sum(c[i:])<s:
            return
        for x in range(min(c[i],s)+1):
            left=c[:i]+(c[i]-x,)+c[i+1:]
            for rest,t,z in draws(b,left,s-x,target-x*v[i],i+1):
                yield rest,t,z*comb(c[i],x)

    @cache
    def joint(pool,req):
        if not req:
            return 1
        j=req[0]
        def fill(b,t,rest):
            if b==len(pool):
                return joint(rest,req[1:]) if t==0 else 0
            return sum(z*fill(b+1,u,rest+(c,)) for c,u,z in draws(b,pool[b],blocks[b][1][j],t))
        return fill(0,w[n+active[j]],())
    h=Counter()
    for r in range(len(active)+1):
        for req in combinations(range(len(active)),r):
            count=joint(tuple(pools),req)
            for pool,sizes in blocks:
                count*=ways(range(len(pool)-sum(sizes[i] for i in req)),
                            [x for i,x in enumerate(sizes) if i not in req])
            for i in range(r+1):
                h[i]+=count*comb(r,i)*(-1)**(r-i)
    assert min(h.values())>=0
    return +h

def law(n,f,v,g):
    active=[j for j,x in enumerate(g) if len(x)>=2]
    pools={}
    for i,(_,q) in enumerate(f[:n]):
        pools.setdefault(tuple(re.findall(r'\((N[\w@]+)\)',q)),[]).append(i)
    blocks=[(tuple(x),tuple(len(set(x)&set(g[j])) for j in active)) for x in pools.values()]
    total=prod(ways(*b) for b in blocks)
    moving={j for pool,sizes in blocks for j,s in zip(active,sizes) if 0<s<len(pool)}
    if active:
        for key,(pool,sizes) in zip(pools,blocks):
            print(' block','+'.join(key),ids(pool),'sizes',sizes)
    if total<=200000:
        h=Counter()
        for placement in product(*(assignments(*b) for b in blocks)):
            groups=[() for _ in g]
            for j,parts in zip(active,zip(*placement)):
                groups[j]=sum(parts,())
            h[evaluate(groups,v,n)[1]]+=1
        if len(v)==1 and active:
            assert h==intersections(blocks,active,next(iter(v.values())),n)
    else:
        assert len(v)==1
        h=intersections(blocks,active,next(iter(v.values())),n)
    assert sum(h.values())==total and h[evaluate(g,v,n)[1]]
    return h,len(moving)

print('SHA256',EXPECTED,'split',len(seen),'baseline',len(base),'tiers',[(k,len(x)) for k,x in samples.items()],'D',D)
print('Retained O/R indexed from 1. Units 1/120 N01. Block sizes follow merged R order.')
stable=[]
rows={}
multi=[]
omits=Counter()
for k,n,f,v,audit in sorted(samples['ellipsis']):
    m=len(f)-n
    if m<2: continue
    multi.append(m)
    if any(sum(w[:n])==sum(w[n:]) for w in v.values()):
        print('equal excluded',k,m)
        continue
    g=groups_for(n,f)
    obs=evaluate(g,v,n)
    print('\n',k,'O',n,'R',m,'tables',*v,'scores',obs)
    extra={s:[] for s in faces}
    for s,t,l in audit:
        if t=='OMIT':
            label,sep,q=l.partition(' ')[2].partition(',')
            assert sep and q.strip()=='[...]'
            extra[s].append((label.strip(),q))
            omits[s]+=1
        if t=='OMIT' or obs[1]: print(s,t,l)
    oo,rr=extra.values()
    augmented=groups_for(n+len(oo),f[:n]+oo+f[n:]+rr)
    for j,x in enumerate(augmented):
        if j>=m:
            print(' omitted R',j-m+1,'receives retained O',ids(i for i in x if i<n))
        elif x!=g[j]:
            print(' changed R',j+1,'lost O',ids(sorted(set(g[j])-set(x))),
                  'added omitted O',ids(i-n for i in x if i>=n))
    for j,x in enumerate(g):
        if x:
            print(' prediction R',j+1,f[n+j][0],'O',ids(x),'ends',*[terminal(f[i][0],False) for i in x],
                  'unchanged',x==augmented[j],*[f'{t}={sum(w[i] for i in x)}/{w[n+j]}' for t,w in v.items()])
    fixed=tuple(x if x==augmented[j] else () for j,x in enumerate(g))
    h,moving=law(n,f,v,g)
    hs=h if fixed==g else law(n,f,v,fixed)[0]
    stable.append((sum(map(bool,fixed)),sum(len(x)>=2 for x in fixed),*evaluate(fixed,v,n),hs))
    print('moving groups',moving,'placements',sum(h.values()),'hist',dict(sorted(h.items())))
    rows[k]=(n,m,sum(map(bool,g)),obs[0],sum(len(x)>=2 for x in g),obs[1],moving,h)
print('multi',len(multi),sum(multi),'single',93-len(multi),'unequal',len(rows),'omitted',omits)
totals=tuple(map(sum,list(zip(*rows.values()))[:-1]))
print('O R predictions hits merged hits moving',totals)
assert (len(multi),sum(multi),len(rows),totals[1:6])==(42,154,40,(149,33,10,18,4))
print('merged tablets',*[k for k,x in rows.items() if x[4]])
print('variable',*[k for k,x in rows.items() if len(x[-1])>1])
for drop in ('none','P008233','P008315'):
    subset=[x for k,x in rows.items() if k!=drop]
    report('drop '+drop,[x[-1] for x in subset],sum(x[5] for x in subset))

print('unchanged predictions, merged, hits, merged hits',tuple(map(sum,list(zip(*stable))[:-1])))
report('unchanged only',[x[-1] for x in stable],sum(x[3] for x in stable))
assert totals==(363,149,33,10,18,4,16)
assert [k for k,x in rows.items() if x[5]]==['P008233','P008315']
assert omits=={'@obverse':94,'@reverse':30}
