"""python -B multi.py ../starter_data/proto_elamite.atf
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
from fractions import Fraction
from math import factorial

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
    if len(rows)<=n+1:continue
    o,r=readings(rows[:n]),readings(rows[n:])
    if o.keys() & r.keys():
        O[p],R[p]=o,r
        groups[tuple(o),tuple(r)].append(p)
assert len(O)==26

def literal(v,n,k):
    """Independent check with actual balances instead of rolling maxima."""
    states={((0,), '')}
    left=sum(v)
    for i,x in enumerate(v):
        left-=x
        nxt=set()
        for h,w in states:
            b=h[-1]
            choices=[('I',b+x)]
            if b>=x:
                choices.append(('D',b-x))
            if max(h)>=x:
                choices.append(('R',b))
            for role,y in choices:
                if y<=left:
                    nxt.add(((h+(y,))[-(k+1):],w+role if i>=n else w))
        states=nxt
    return {w for h,w in states if h[-1]==0}

def cross(o,r):
    vectors=set()
    for t in o.keys() & r.keys():
        v=o[t]+r[t]
        d=gcd(*v)
        vectors.add(tuple(x//d for x in v))
    assert vectors
    n=len(next(iter(o.values())))
    hits=[False]*3
    for v in sorted(vectors):
        equal=sum(v[:n])==sum(v[n:])
        current=set(solve(v,n,0))
        lag=set(solve(v,n,2))
        assert current==literal(v,n,0) and lag==literal(v,n,2)
        assert current<=lag
        if equal:
            assert 'D'*(len(v)-n) in current
        for i,hit in enumerate([equal,current,lag]):
            hits[i] |= bool(hit)
    return tuple(map(int,hits)),len(vectors)

def length(p):
    return len(next(iter(R[p].values())))

M={}
checks=0
for g in groups.values():
    for i in g:
        for j in g:
            M[i,j],count=cross(O[i],R[j])
            checks+=count

def stats(g,perm):
    s,c,l=map(sum,zip(*(M[i,j] for i,j in zip(g,perm))))
    return s,c,l,c-s,l-s,l-c

names='sum current lag2 current-sum lag2-sum lag2-current'.split()
obs=stats(O,O)
assert obs[1:3]==(14,20)
assert {p for p in O if M[p,p]==(0,0,1)}==set(
    'P008259 P008984 P009028 P009196 P009524 P009526'.split())
print('ATF SHA256',EXPECTED)
print('Matched cells',len(M),'normalized vectors checked for both reverse word sets',checks)
print('ID O_tables R_tables reverse_length sum current lag2')
for i in O:
    print(i,','.join(O[i]),','.join(R[i]),length(i),*M[i,i])

def exact(condition):
    strata=defaultdict(list)
    for p in O:
        strata[tuple(O[p]),tuple(R[p]),length(p) if condition else '*'].append(p)
    N=prod(factorial(len(g)) for g in strata.values())
    print('\nCondition on reverse length',condition,'strata',len(strata),
          'movable',sum(len(g) for g in strata.values() if len(g)>1),'assignments',N)
    print('Stratum IDs and observed/min-max in order',*names)
    totals=[Counter({0:1}) for _ in names]
    for g in strata.values():
        # All labelled bijections. Gains use the same permutation for both rules.
        joint=Counter(stats(g,p) for p in permutations(g))
        assert sum(joint.values())==factorial(len(g))
        print(','.join(g),end='')
        for k,x in enumerate(stats(g,g)):
            local=Counter()
            for row,count in joint.items():
                local[row[k]]+=count
            print(' %d/%d-%d'%(x,min(local),max(local)),end='')
            out=Counter()
            for a,u in totals[k].items():
                for b,w in local.items():
                    out[a+b]+=u*w
            totals[k]=out
        print()
    print('test observed mean upper_p exact_mean exact_upper_p frequencies(hit:count)')
    for name,x,d in zip(names,obs,totals):
        assert sum(d.values())==N and d[x]>0
        mean=Fraction(sum(h*w for h,w in d.items()),N)
        p=Fraction(sum(w for h,w in d.items() if h>=x),N)
        print(name,x,'%.6f %.9g'%(mean,p),mean,p,
              ' '.join(f'{h}:{d[h]}' for h in sorted(d)))

exact(False)
exact(True)
