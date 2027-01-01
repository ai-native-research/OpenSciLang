"""python -B delay.py ../starter_data/proto_elamite.atf
Extraction and gross reference from release111/roles.py.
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
results={}
for p,(n,vs) in data.items():
    print('\n',p,'turn',n)
    allrules=defaultdict(dict)
    for v,names in vs.items():
        print('/'.join(names),v)
        def run(mode,reset=False):
            d=solve(v,n,mode,reset)
            if mode in (0,'gross'):assert set(d)==words(v,n,mode=='gross')
            for w,path in sorted(d.items()):
                assert path[n:]==w
                notes=replay(v,n,path,mode,reset)
                allrules[mode,reset].setdefault(w,('/'.join(names),path[:n]+'/'+w,notes))
            return set(d)
        e=run('gross')
        for reset in (False,True):
            peak=run('peak',reset)
            last=run('last',reset)
            prev=set()
            for k in range(len(v)):
                now=run(k,reset)
                assert prev<=now<=peak<=e
                if k==0:assert now<=last<=peak
                prev=now
                if now==peak:break
            assert prev==peak
            # Monotone sandwich proves every larger k without scanning histories.
            for j in range(k+1,22):
                for w in sorted(peak):
                    allrules[j,reset].setdefault(w,allrules[k,reset][w])
    results[p]=allrules
    for reset in (False,True):
        print('reset' if reset else 'carry')
        prev=set()
        for k in range(22):
            d=allrules[k,reset]
            for w in sorted(d.keys()-prev):print('minLag',k,w,*d[w])
            prev=set(d)
        for m in ('last','peak','gross'):
            if m=='gross' and reset:continue
            d=allrules[m,reset]
            print(m,','.join(sorted(d)) or '-')
            for w in sorted(d):
                if m=='last' or w not in allrules['peak',reset]:print('witness',w,*d[w])
    for m in ['peak','last',*range(22)]:
        assert allrules[m,True].keys()<=allrules[m,False].keys()

def pairs(m,r=False):
    return {(p,w) for p,a in results.items() for w in a[m,r]}
def ids(s):return {p for p,w in s}
F,E=pairs(0),pairs('gross')
assert (len(ids(F)),len(ids(E)))==(51,62)
print('\nSummary: rule records single multi words new-records-vs-f missing-words-vs-e')
def show(m,r=False):
    s=pairs(m,r)
    a=ids(s)
    multi=sum(len(next(iter(data[p][1])))-data[p][0]>1 for p in a)
    print(m,len(a),len(a)-multi,multi,len(s),','.join(sorted(a-ids(F))),len(E-s))
show('gross')
for r in (False,True):
    print('reset',r)
    for m in ['last','peak',*range(22)]:show(m,r)
    for m in ['last','peak',0,1,2,3]:
        print(m,'missing records',sorted(ids(E)-ids(pairs(m,r))))
        print(m,'missing words',sorted(E-pairs(m,r)))
        z={w for p,w in pairs(m,r) if p=='P009341'}
        print(m,'9341',len(z),sorted(w for w in z if w.startswith('R')),sum(w[3]==w[5] for w in z))

P='P009341'
assert E-pairs('peak')=={(P,'IDDRDD')}
assert ids(pairs(2))==ids(E) and ids(pairs(1))==ids(pairs('last'))==ids(E)-{'P008138'}
for r in [False,True]:
    print('reset',r,'last-only vs lag2',sorted(pairs('last',r)-pairs(2,r)))
    for m in [0,1,2,'last','peak','gross']:
        s=pairs(m,r if m!='gross' else False)
        print('roles',m,'r1 counts',sorted(Counter(w[0] for p,w in s if p==P).items()),
              'equal',sorted(set((w[0],w[3],w[5]) for p,w in s if p==P and w[3]==w[5])))
        def marginal(a):return {(p,i,c) for p,w in a for i,c in enumerate(w,1)}
        print('missing single roles vs gross',len(marginal(E)-marginal(s)))
    assert pairs(1,r)<=pairs('last',r)
    print('word saturation',next(k for k in range(22) if pairs(k,r)==pairs('peak',r)))
    print('record saturation',next(k for k in range(22) if ids(pairs(k,r))==ids(pairs('peak',r))))
    print('single role saturation',next(k for k in range(22) if marginal(pairs(k,r))==marginal(pairs('peak',r))))

# Exhaust r1=R gross solutions. The reverse fixes the required turn stock.
assert {w for p,w in E if p==P and w[0]=='R'}=={'RIIDRR'}
n,vs=data[P]
v=next(v for v in vs if v[n]==56)
assert sum(v[:n])==85
def prefixes(i,b,g,w):
    if b+sum(v[i:n])<83:return
    if i==n:
        if b==83:yield w
        return
    x=v[i]
    yield from prefixes(i+1,b+x,g+x,w+'I')
    if b>=x:yield from prefixes(i+1,b-x,g,w+'D')
    if g>=x:yield from prefixes(i+1,b,g,w+'R')
paths=list(prefixes(0,0,0,''))
assert len(paths)==21
for w in paths:
    for r in [False,True]:
        for m in [2,'last','peak','gross']:
            notes=replay(v,n,w+'RIIDRR',m,r)
            assert [a[-1] for a in notes[-3:]]==[0,1,2]
    print('lag2 and last both boundaries',w+'/RIIDRR')
print('Peak missing role',sorted(marginal(E)-marginal(pairs('peak'))))
for r in (False,True):
    print('lag2 vs last differences',len(pairs(2,r)-pairs('last',r)),len(pairs('last',r)-pairs(2,r)))
    for k in range(1,8):
        print('new roles',r,k,sorted(marginal(pairs(k,r))-marginal(pairs(k-1,r))))
