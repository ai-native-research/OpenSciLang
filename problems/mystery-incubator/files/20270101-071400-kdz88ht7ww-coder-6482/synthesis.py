"""python -B synthesis.py ../starter_data/proto_elamite.atf
Extraction, search and replay from release112/delay.py.
"""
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



def solve(v,n,mode,reset=False):
    # At fixed stock and reverse prefix retain the best scalar cap, or
    # each distinct vector of rolling maxima for ages 0..k.
    if max(v)*2>sum(v):return {}
    front={(0,''):{(0,):''}}
    remaining=sum(v)
    for i,x in enumerate(v):
        remaining-=x
        out=defaultdict(dict)
        for (b,w),histories in front.items():
            for h,path in histories.items():
                if i==n and reset:h=(b,)
                for c,y in [('I',b+x),('D',b-x),('R',b)]:
                    if y<0 or y>remaining or (c=='R' and x>h[-1]):continue
                    if mode=='gross':z=(h[0]+x*(c=='I'),)
                    elif mode=='peak':z=(max(h[0],y),)
                    elif mode=='last':z=(b if c=='D' else max(h[0],y),)
                    else:z=(y,)+tuple(max(y,t) for t in h[:mode])
                    bucket=out[y,w+c if i>=n else w]
                    if isinstance(mode,str) and bucket:
                        if next(iter(bucket))>=z:continue
                        bucket.clear()
                    bucket.setdefault(z,path+c)
        front=out
    return {w:next(iter(d.values())) for (b,w),d in front.items() if b==0}

def replay(v,n,path,mode,reset):
    stocks=[0]
    gross=0
    notes=[]
    start=last=0
    for i,(x,c) in enumerate(zip(v,path)):
        if reset and i==n:start=last=i
        b=stocks[-1]
        if c=='D':last=i
        if c=='R':
            j=max((j for j in range(start,i+1) if stocks[j]>=x),default=-1)
            if mode=='gross':assert gross>=x
            elif mode=='last':assert max(b,stocks[last])>=x
            elif mode=='peak':assert j>=0
            else:assert j>=0 and i-j<=mode
            notes.append(('%s%d'%('o' if i<n else 'r',i+1 if i<n else i-n+1),x,b,i-j if j>=0 else None))
        gross+=x*(c=='I')
        stocks.append(b+x*((c=='I')-(c=='D')))
    assert len(path)==len(v) and min(stocks)>=0 and stocks[-1]==0
    return notes

data={}
for p,n,rows in sorted(records(raw)):
    vs=defaultdict(list)
    for name,t in zip('S D B C B# C#'.split(),tables):
        v=tuple(value(q,t) for a,q in rows)
        if min(v)>0:vs[tuple(x//gcd(*v) for x in v)].append(name)
    if vs:data[p]=(n,vs)
assert len(data)==98 and sum(len(vs) for n,vs in data.values())==136
print('ATF',EXPECTED,'records',len(data))

# From bound.py
def signed(v):
    # difference -> maximum receipts, certificate
    f={0:(0,'')}
    for x in v:
        g={}
        for d,(p,w) in f.items():
            for c,t in zip('IDR',(x,-x,0)):
                a=p+max(t,0)
                if d+t not in g or g[d+t][0]<a:
                    g[d+t]=(a,w+c)
        f=g
    return f


def equal_sum(v):
    mid=len(v)//2
    a,b=signed(v[:mid]),signed(v[mid:])
    return max(p+b[-d][0] for d,(p,_) in a.items() if -d in b)

def relocated(v,n):
    words=set()
    for d in range(min(2,len(v)-1)+1):
        order=list(range(len(v)))
        order.insert(len(v)-1-d,order.pop())
        u=tuple(v[i] for i in order)
        # Keep every suffix role from the earliest reverse field onward.
        start=min(n,len(v)-1-d)
        for path in solve(u,start,0).values():
            replay(u,start,path,0,False)
            words.add(''.join(path[order.index(i)] for i in range(n,len(v))))
    return words

groups=['closed','order','arithmetic','dominant']
counts=Counter()
lag=set()
move=set()
for p,(n,vs) in data.items():
    gross_ok=False
    rank=3
    for v in vs:
        e,m=equal_sum(v),max(v)
        paths=solve(v,n,2)
        for path in paths.values():replay(v,n,path,2,False)
        alt=relocated(v,n)
        assert bool(paths)==bool(alt)
        gross_ok |= bool(words(v,n,True))
        assert not paths or e>=m
        level=0 if paths else 1 if e>=m else 2 if 2*m<=sum(v) else 3
        rank=min(rank,level)
        lag.update((p,w) for w in paths)
        move.update((p,w) for w in alt)
    assert gross_ok==(rank==0),p
    counts[groups[rank]]+=1
    print(p,groups[rank],*(sorted(w for q,w in s if q==p) for s in (lag,move)))
assert counts==dict(closed=62,order=2,arithmetic=10,dominant=24)
assert (len(lag),len(move),len(lag&move))==(202,182,145)
assert {p for p,w in lag}-{p for p,w in lag&move}=={'P009028'}
print(counts,'lag2 relocation shared',len(lag),len(move),len(lag&move))
n,vs=data['P009028']
v=(180,5,1,1,90,2,2,1,180,18,12)
assert n==9 and 'C' in vs[v]
assert [r[0] for p,_,rows in records(raw) if p=='P009028' for r in rows[n:]]==['M243~f','M297']
for s,expected,path,k in [(lag,{'RD','RR'},'IIIIRIIID/RD',2),(move,{'DI'},'IIIIRIDDD/DI',0)]:
    assert {w for p,w in s if p=='P009028'}==expected
    order=list(range(len(v)))
    if not k:order[-2:]=order[-2:][::-1]
    u=tuple(v[i] for i in order)
    roles=''.join(path.replace('/','')[i] for i in order)
    notes=replay(u,n,roles,k,False)
    balances=[0]
    for x,c in zip(u,roles):balances.append(balances[-1]+x*({'I':1,'D':-1,'R':0}[c]))
    assert balances[-4:]==([192,12,12,0] if k else [186,6,18,0])
    print('P009028',path,'executed',u,roles,'stocks',balances,'reports',notes)

