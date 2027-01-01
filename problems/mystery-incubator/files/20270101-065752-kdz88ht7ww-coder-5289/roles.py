"""Run with Python 3 and one ATF path. Integer units of 1/120."""
import sys, re, hashlib
from pathlib import Path
from itertools import product
from collections import Counter

def digest(x):
    return hashlib.sha256(x).hexdigest()
EXPECTED = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'

def table(keys, values):
    return dict(zip(('N' + k for k in keys.split()), values))
S = table('08A 01 14 34 48 45', [60, 120, 1200, 7200, 72000, 432000])
D = table('01 14 23 51 51G 54G', [120, 1200, 7200, 72000, 72000, 432000])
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
from collections import defaultdict
from itertools import combinations
from math import gcd,prod
from functools import cache

def words(v,n,H):
    # Maximum gross receipts at a fixed balance dominates smaller histories.
    if 2*max(v)>sum(v):return set() # even gross closure requires two disjoint sums >= max
    front={0:0}
    for x in v[:n]:
        nxt=defaultdict(lambda:-1)
        for b,h in front.items():
            nxt[b+x]=max(nxt[b+x],h+x)
            if b>=x:nxt[b-x]=max(nxt[b-x],h)
            if (h if H else b)>=x:nxt[b]=max(nxt[b],h)
        front=nxt
    # Suffix requires exactly b balance and at least h gross at entry.
    tails=[(0,0,'')]
    for x in reversed(v[n:]):
        out=[]
        for b,h,w in tails:
            out.append((b+x,h,'D'+w))
            if b>=x:out.append((b-x,max(0,h-x),'I'+w))
            if H or b>=x:out.append((b,max(h,x) if H else 0,'R'+w))
        tails=out
    return {w for b,h,w in tails if front.get(b,-1)>=h}

def independent(v,n,H):
    # Backward balance-only superset, then forward recursion with full history.
    if v[-1]>sum(v[:-1]):return set() # neither D nor R possible at end
    possible=[{0}]
    for x in reversed(v):
        a=possible[-1]
        possible.append(a|{s+x for s in a}|{s-x for s in a if s>=x})
    @cache
    def visit(i,b,h):
        if b not in possible[len(v)-i]:return frozenset()
        if i==len(v):return frozenset([''])
        x=v[i]
        moves=[('I',b+x,h+x)]
        if b>=x:moves.append(('D',b-x,h))
        if (h if H else b)>=x:moves.append(('R',b,h))
        return frozenset((c if i>=n else '')+w for c,y,z in moves for w in visit(i+1,y,z if H else 0))
    ans=visit(0,0,0)
    visit.cache_clear()
    return ans

data={}
def fmt(ws):return ','.join(sorted(ws)) or '-'
for p,n,rows in sorted(records(raw)):
    vs=defaultdict(list)
    for name,t in zip('S D B C B# C#'.split(),tables):
        v=tuple(value(q,t) for a,q in rows)
        if min(v)>0:vs[tuple(x//gcd(*v) for x in v)].append(name)
    if not vs:continue
    aa=[a for a,q in rows[n:]]
    sets=[set(),set()]
    for v,names in vs.items():
        for H in (0,1):
            w=words(v,n,H)
            assert w==independent(v,n,H),(p,names,H)
            sets[H]|=w
        if p in ('P008238','P009103','P009381','P009341'):print('tables',p,names,'H',fmt(w))
    assert sets[0]<=sets[1]
    data[p]=aa,*sets
    print(p,aa,'T',fmt(sets[0]),'H',fmt(sets[1]))
assert len(data)==98
T={p:t for p,(a,t,h) in data.items() if t}
H={p:h for p,(a,t,h) in data.items() if h}
assert (len(T),len(H))==(51,62)
print('new',sorted(H.keys()-T.keys()))
P='P009341'
for label,test in [('free',lambda w:True),('equal',lambda w:w[3]==w[5]),('r4D',lambda w:w[3]=='D'),('r6D',lambda w:w[5]=='D'),('bothD',lambda w:w[3]==w[5]=='D')]:
    z=[w for w in H[P] if test(w)]
    print('local',label,len(z),sorted(Counter(w[0] for w in z).items()),fmt(w for w in z if w[0]=='R'))

