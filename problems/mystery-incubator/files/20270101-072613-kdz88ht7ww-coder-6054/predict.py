"""python -B predict.py ../starter_data/proto_elamite.atf
Extraction and solver from release112/delay.py."""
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
# P009371 ATF note: one N54G is 5(N51G), hence 5000 N01 under D.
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
from collections import defaultdict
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

def readings(rows):
    d={}
    for name,t in zip('S D B C B# C#'.split(),tables):
        v=tuple(value(q,t) for a,q in rows)
        if min(v)>0:d[name]=v
    return d

O,R={},{}
groups=defaultdict(list)
for p,n,rows in sorted(records(raw)):
    if len(rows)!=n+1:continue
    o,r=readings(rows[:n]),readings(rows[n:])
    if o.keys() & r.keys():
        O[p],R[p]=o,r
        groups[tuple(o),tuple(r)].append(p)
assert len(O)==72
@cache
def score(v):
    if sum(v[:-1])==v[-1]:return 3
    if solve(v,len(v)-1,0):return 2
    return int(bool(solve(v,len(v)-1,2)))

def cross(o,r):
    vs=set()
    for t in o.keys() & r.keys():
        v=o[t]+r[t]
        d=gcd(*v)
        vs.add(tuple(x//d for x in v))
    return max(map(score,sorted(vs)),default=-1)

M={(i,j):cross(O[i],R[j]) for i in O for j in R}
tests={'sum':{3},'current':{2,3},'lag2':{1,2,3},'current-sum':{2},'lag2-sum':{1,2},'lag2-current':{1}}
from math import factorial,comb
from fractions import Fraction

def distribution(g,s):
    # Count nonattacking placements on success cells, visiting sparse rows first.
    n=len(g)
    rows=sorted(g,key=lambda i:sum(M[i,j] in s for j in g))
    cols=tuple(sorted(sum((M[i,j] in s)<<k for k,i in enumerate(rows)) for j in g))
    @cache
    def rook(c):
        if not c:return (1,)
        tail=tuple(x>>1 for x in c if x>1)
        a=list(rook(tail))+[0]
        for x,count in Counter(c).items():
            if x&1:
                left=list(tail)
                if x>1:left.remove(x>>1)
                for k,v in enumerate(rook(tuple(left))):
                    a[k+1]+=count*v
        return tuple(a)
    r=rook(tuple(filter(bool,cols)))
    rook.cache_clear()
    # E[z^hits] * n! = sum r_k (n-k)! (z-1)^k
    a=[0]*(n+1)
    for k,v in enumerate(r):
        for h in range(k+1):
            a[h]+=v*factorial(n-k)*comb(k,h)*(-1)**(k-h)
    assert min(a)>=0 and sum(a)==factorial(n)
    assert sum(i*x for i,x in enumerate(a))==factorial(n-1)*sum(M[i,j] in s for i in g for j in g)
    if n<=7:
        direct=Counter(sum(M[i,j] in s for i,j in zip(g,perm)) for perm in permutations(g))
        assert a==[direct[h] for h in range(n+1)]
    return a

def convolution(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out

print('ATF',EXPECTED,'all cells',Counter(M.values()))
assert Counter(M[i,i] for i in O)=={3:31,2:7,1:6,0:28}
for drop in (False,True):
    G={k:[i for i in g if not drop or M[i,i]!=3] for k,g in groups.items()}
    G={k:g for k,g in G.items() if g}
    ids=sum(G.values(),[])
    print('\nDrop observed sum pairs',drop,'n',len(ids),'strata',len(G),'movable',sum(len(g) for g in G.values() if len(g)>1),'matched cells',sum(len(g)**2 for g in G.values()),'permutations',prod(factorial(len(g)) for g in G.values()))
    print('O R n distinct_reverse_vectors [observed/min-max] in order',*tests)
    ds={}
    for (o,r),g in G.items():
        print(','.join(o),','.join(r),len(g),len({tuple(R[i].values()) for i in g}),end=' ')
        for name,s in tests.items():
            a=ds[name,g[0]]=distribution(g,s)
            support=[h for h,x in enumerate(a) if x]
            print('%d/%d-%d'%(sum(M[i,i] in s for i in g),min(support),max(support)),end=' ')
        print()
    print('test observed mean upper_p varying_strata varying_records matched_offdiag_hits exact_p')
    for name,s in tests.items():
        obs=sum(M[i,i] in s for i in ids)
        total=[1]
        varying=[]
        for g in G.values():
            a=ds[name,g[0]]
            total=convolution(total,a)
            if max(a)<sum(a):varying.append(len(g))
        mean=Fraction(sum(i*x for i,x in enumerate(total)),sum(total))
        p=Fraction(sum(total[obs:]),sum(total))
        off=sum(M[i,j] in s for g in G.values() for i in g for j in g if i!=j)
        print(name,obs,'%.6f %.9g'%(mean,p),len(varying),sum(varying),off,p)
        if name=='lag2-current':
            support=[h for h,x in enumerate(total) if x]
            print('Gain support and exact permutation frequencies',[(h,total[h]) for h in support])
            print('Smallest attainable upper p',float(Fraction(total[max(support)],sum(total))))
print('\nColumns in row ID order. - incompatible, 0 fail, 1 lag only, 2 current except sum, 3 sum')
for i in O:
    print(i,M[i,i],''.join('-0123'[M[i,j]+1] for j in R))
