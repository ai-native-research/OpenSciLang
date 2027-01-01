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
from collections import defaultdict
from math import gcd,prod
from fractions import Fraction
from math import factorial

def readings(rows):
    d={}
    for name,t in zip('S D B C B# C#'.split(),tables):
        v=tuple(value(q,t) for a,q in rows)
        if min(v)>0:d[name]=v
    return d

O,R,L={},{},{}
groups=defaultdict(list)
for p,n,rows in sorted(records(raw)):
    o,r=readings(rows[:n]),readings(rows[n:])
    if o.keys() & r.keys():
        O[p],R[p]=o,r
        L[p]=([a for a,q in rows[:n]],[a for a,q in rows[n:]])
        groups[tuple(o),tuple(r),len(rows)-n].append(p)
def ties(i,j):
    return sorted(t for t in O[i].keys() & R[j].keys() if sum(O[i][t])==sum(R[j][t]))
E={(i,j) for g in groups.values() for i in g for j in g if ties(i,j)}
A={i for i,j in E if i==j}
assert len(O)==98 and len(A)==36
H={}
for block in re.split(b'(?m)^&',raw)[1:]:
    p=block.split()[0].decode()
    if p not in O:continue
    H[p]=[]
    face=''
    for line in block.decode().splitlines():
        line=line.strip()
        if line.startswith('@') and not line.startswith('@column'):face=line.split()[0]
        if face!='@obverse' or not re.match(r'^\d',line):continue
        body=line.partition(' ')[2]
        a,c,b=body.partition(',')
        if b.strip() or (not c and re.search(r'(?<!\S)\[?\d+\(N',body)):break
        H[p].append(a.strip())

def lexical(lines):
    words=[re.sub(r'[#!?\[\]]','',' '.join(s.split())) for s in lines]
    whole={s for s in words if re.search(r'M\d',s) and not re.search(r'[xX.]',s)}
    def known(t):
        return re.fullmatch(r'M\d+[\w~@]*|\|[^xX. ]*M\d[^xX. ]*\|',t)
    signs={t for s in words for t in s.split() if known(t)}
    ends={s.split()[-1] for s in words if s.split() and known(s.split()[-1])}
    return whole,signs,ends
names='header_exact header_sign line_exact line_end line_sign shared_types all_reverse_signs readable'.split()
def features(i,j):
    h,u,_=lexical(H[i])
    a,b,c=lexical(L[i][0])
    d,e,f=lexical(L[j][1])
    return tuple(map(int,[bool(h&d),bool(u&e),bool(a&d),bool(c&f),bool(b&e),
                          len(b&e),bool(e) and e<=b,bool(b and e)]))
allties={(i,j) for i in O for j in R if ties(i,j)}
F={k:features(*k) for k in allties}
own={(i,i) for i in A}
assert len(E)==72 and sum(len(L[i][1])==1 for i in A)==31
print('SHA256',EXPECTED,'records',len(O),'groups',len(groups))
print(*names)
for title,edges in [('actual',own),('matched false',E-own),('all false ignoring strata',allties-own),
                    ('matched false both equal', (E-own)&{(i,j) for i in A for j in A})]:
    print(title,len(edges),*map(sum,zip(*(F[k] for k in sorted(edges)))))
print('matched ties: O R tables scores')
for i,j in sorted(E):print(i,j,','.join(ties(i,j)),*F[i,j])
print('header / obverse labels / reverse labels')
for i in sorted({x for k in E for x in k}):print(i,H[i],*L[i])

from functools import cache
def restricted(rows,cols):
    if not rows:
        yield ()
        return
    i=rows[0]
    for j in sorted(cols):
        if (i,j) in E:
            for rest in restricted(rows[1:],cols-{j}):yield ((i,j),)+rest
assign=list(restricted(sorted(A),A))
movable=sorted({i for a in assign for i,j in a if i!=j})
print('fixed faces assignments',len(assign),'movable',len(movable),*movable)

from itertools import product

labels, spelling = {}, {}
for p,n,rows in records(raw):
    if p in O:
        a = [re.sub(r'[#!?\[\]]','',' '.join(s.split())) for s,q in rows]
        b = [tuple(re.findall(r'\d+\(N[\w@]+\)',q)) for s,q in rows]
        labels[p] = a[:n],a[n:]
        spelling[p] = b[:n],b[n:]

def partitions(x,y):
    # Each indexed obverse field goes to one labelled reverse bin.
    left = list(y)
    bins = [[] for _ in y]
    def visit(i):
        if i == len(x):
            assert not any(left) and all(bins)
            yield tuple(map(tuple,bins))
            return
        for j,z in enumerate(left):
            if z >= x[i]:
                left[j] -= x[i]
                bins[j].append(i)
                yield from visit(i+1)
                bins[j].pop()
                left[j] += x[i]
    yield from visit(0)

def contiguous(w):
    return all(g[-1]-g[0]+1 == len(g) for g in w)

def ordered(w):
    return contiguous(w) and w[0][0]==0 and list(w)==sorted(w)

def agreements(a,b):
    end = a.split()[-1] if a else ''
    token = bool(re.fullmatch(r'M\d+\S*',end))
    return (bool(a==b and re.search(r'M\d',a) and not re.search(r'[xX.]',a)),
            token and b.split()[-1:]==[end], token and end in b.split())

def scores(p,w,r):
    return tuple(map(sum,zip(*(agreements(labels[p][0][i],r[j])
                               for j,g in enumerate(w) for i in g))))

def display(w):
    return '/'.join('+'.join(str(i+1) for i in g) for g in w)

print('forced',len(A)-len(movable))
for k,name in enumerate(names):
    d=Counter(sum(F[x][k] for x in a) for a in assign)
    obs=sum(F[x][k] for x in own)
    print(name,obs,sum(t*w for t,w in d.items())/len(assign),sum(w for t,w in d.items() if t>=obs),d)
old=D.copy()
D.update(N23=7200,N51=72000,N51G=72000,N54G=432000)
prior={p for p,n,rows in records(raw) if any(sum(v[:n])==sum(v[n:]) for v in readings(rows).values())}
D.update(old)
print('new',sorted(A-prior),'lost',sorted(prior-A))
for p in sorted(A-prior):
    print(p,O[p]['D'],R[p]['D'],p not in movable,F[p,p])
for p in sorted(A):
    if len(L[p][1])<2:continue
    maps={w for t in ties(p,p) for w in partitions(O[p][t],R[p][t])}
    score=lambda w:scores(p,w,labels[p][1])[2]
    best=max(map(score,maps))
    print(p,[(t,R[p][t]) for t in ties(p,p)],len(maps),sum(map(contiguous,maps)),[score(w) for w in maps if ordered(w)],best,[display(w) for w in sorted(maps) if score(w)==best],labels[p],spelling[p])
