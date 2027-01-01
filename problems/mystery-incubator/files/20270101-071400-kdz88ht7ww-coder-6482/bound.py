"""python -B bound.py ../starter_data/proto_elamite.atf
Extraction and lag solver adapted from release112/delay.py.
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

def free(v):
    m=max(v)
    if sum(v)//gcd(*v)>100000:
        # Meet in the middle for E. Dominance settles the cost.
        assert 2*m>sum(v)
        k=len(v)//2
        l,r=signed(v[:k]),signed(v[k:])
        e,z=max((p+r[-d][0],w+r[-d][1]) for d,(p,w) in l.items() if -d in r)
        w=''.join('D' if x==m else 'I' for x in v)
        return e,z,(2*m-sum(v),2*m-sum(v),0,w)
    f=signed(v)
    def candidate(d,p,w):
        q=p-d
        h=max(m,p,q)
        return (2*h-p-q,h-p,h-q,w)
    return *f[0],min(candidate(d,p,w) for d,(p,w) in f.items())

def fixed(v):
    # Relative stock, most recent two changes -> least opening, word.
    f={(0,0,0):(0,'')}
    for x in v:
        g={}
        for (d,u,t),(a,w) in f.items():
            for c,s in zip('IDR',(x,-x,0)):
                b=max(a,-d-s)
                if c=='R':
                    b=max(b,x-max(d,d-u,d-u-t))
                key=(d+s,s,u)
                if key not in g or b<g[key][0]:
                    g[key]=(b,w+c)
        f=g
    return min((2*a+d,a,a+d,w) for (d,_,_),(a,w) in f.items())

def check(v,answer,sort):
    cost,a,b,w=answer
    assert cost==a+b and min(a,b)>=0 and len(w)==len(v)
    order=range(len(v))
    if sort:order=sorted(order,key=lambda i:'IRD'.index(w[i]))
    h=[a]
    for i in order:
        x,c=v[i],w[i]
        if c=='R':assert x<=(h[-1] if sort else max(h[-3:]))
        h.append(h[-1]+{'I':x,'D':-x,'R':0}[c])
    assert min(h)>=0 and h[-1]==b

def brute(v):
    # Independently try every opening through 2M and every word.
    best=sum(v)
    e=0
    for w in product('IDR',repeat=len(v)):
        p=sum(x for x,c in zip(v,w) if c=='I')
        q=sum(x for x,c in zip(v,w) if c=='D')
        if p==q:e=max(e,p)
        for a in range(2*max(v)+1):
            h=[a]
            for x,c in zip(v,w):
                if c=='R' and max(h[-3:])<x:break
                if c=='D' and h[-1]<x:break
                h.append(h[-1]+{'I':x,'D':-x,'R':0}[c])
            else:
                best=min(best,a+h[-1])
                break
    return e,best

from itertools import permutations
toy={v:brute(v) for k in range(1,5) for v in product(range(1,4),repeat=k)}
for v,(e,c) in toy.items():
    E,z,F=free(v)
    assert E==e and fixed(v)[0]==c and F[0]==min(toy[y][1] for y in permutations(v))
print('toy tests',len(toy),'ATF SHA256',EXPECTED)
print('Amounts in ticks (120 per N01). E word uses R for unused. Costs are total/open/close/word. Sort free words I,R,D.')
counts=Counter()
vectors=Counter()
norm=0
extra=[]
for p,n,rows in sorted(records(raw)):
    vs=defaultdict(list)
    for name,t in zip('S D B C B# C#'.split(),tables):
        v=tuple(value(q,t) for a,q in rows)
        if min(v)>0:vs[v].append(name)
    if not vs:continue
    norm+=len({tuple(x//gcd(*v) for x in v) for v in vs})
    outcomes=[]
    for v,names in vs.items():
        m=max(v)
        e,z,F=free(v)
        assert sum(x for x,c in zip(v,z) if c=='I')==e==sum(x for x,c in zip(v,z) if c=='D')
        assert (F[0]==0)==(e>=m)
        delta=2*m-sum(v)
        if delta>0:assert F[0]==delta
        paths=solve(v,n,2)
        if paths:L=(0,0,0,next(iter(paths.values())))
        elif delta>0 and v[-1]==m:L=(delta,delta,0,'I'*(len(v)-1)+'D')
        elif delta>0 and v[0]==m:L=(delta,0,delta,'I'+'D'*(len(v)-1))
        else:L=fixed(v)
        check(v,F,True)
        check(v,L,False)
        assert F[0]<=L[0] and bool(paths)==(L[0]==0)
        rank=0 if not L[0] else 1 if not F[0] else 2 if delta<=0 else 3
        label=['closed','order','arithmetic','dominant'][rank]
        vectors[label]+=1
        outcomes.append((rank,F[0],L[0]))
        def face(w):return w[:n]+'/'+w[n:]
        def fmt(t):return '/'.join(map(str,t[:3]))+' '+face(t[3])
        print(p,','.join(names),label,'gcd',gcd(*v),v[:n],'/',v[n:],'M',m,'E',e,face(z),'free',fmt(F),'lag2',fmt(L),'extra',L[0]-F[0])
    rank,f,l=map(min,zip(*outcomes))
    label=['closed','order','arithmetic','dominant'][rank]
    counts[label]+=1
    if l:print('FAIL',p,label,f,l,l-f)
    if l>f:extra.append((p,f,l,l-f))
assert sum(counts.values())==98 and counts['closed']==62 and norm==136
print('normalized',norm,'raw vectors',vectors,'records',counts)
print('order premium (ID, free, lag2, difference)',extra)
# Extra face-preserving certificates in C, indices one-based within the obverse.
for key,order,w in [('P008004',(1,3,4,7,2,5,6,8),'IIIRDDDDD'),
                    ('P009486',(2,3,4,1),'IIIRD')]:
    n,rows=next((n,r) for p,n,r in records(raw) if p==key)
    assert sorted(order)==list(range(1,n+1)) and len(rows)==n+1
    v=tuple(value(rows[i-1][1],C) for i in (*order,n+1))
    assert min(v)>0
    check(v,(0,0,0,w),False)
    assert all(sum(x for x,c in zip(v[:i],w[:i]) if c=='I')-
               sum(x for x,c in zip(v[:i],w[:i]) if c=='D')>=v[i]
               for i,c in enumerate(w) if c=='R')
    print(key,'C obverse permutation',order,'then reverse',v,w)
assert counts==dict(closed=62,dominant=24,arithmetic=10,order=2) and len(extra)==10
