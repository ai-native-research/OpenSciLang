"""python -B duplicate.py ../starter_data/proto_elamite.atf
Standalone extraction from release112/delay.py and bitset rules from release112/tail.py.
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

def cumulative(v):
 # For each reachable stock keep the greatest total receipts.
 left=sum(v)
 d={0:0}
 for x in v:
  left-=x
  nxt={}
  for s,h in d.items():
   if s+x<=left and h+x>nxt.get(s+x,-1):nxt[s+x]=h+x
   if x<=s<=left+x and h>nxt.get(s-x,-1):nxt[s-x]=h
   if h>=x and s<=left and h>nxt.get(s,-1):nxt[s]=h
  d=nxt
 return 0 in d


names='f last1 last2 tail1 critical once_any any2 e'.split()
def live(b,x):
 return (b<<x)|(b>>x)|((b>>x)<<x)

def unrestricted(v):
 # Group reachable stocks by the last two signed changes a,b.
 # Prior stocks at current stock s are s-b and s-b-a.
 states={(0,0):1}
 for x in v:
  nxt={}
  for (a,b),bits in states.items():
   low=max(0,x+min(0,b,a+b))
   for delta,z in ((x,bits<<x),(-x,bits>>x),(0,(bits>>low)<<low)):
    if z:nxt[b,delta]=nxt.get((b,delta),0)|z
  states=nxt
 return int(any(z&1 for z in states.values()))

def solve(v,m):
 if 2*max(v)>sum(v):return (0,)*8
 pre=[1]
 for x in v:pre.append(live(pre[-1],x))
 if pre[-1]&1:return (1,)*8
 if not cumulative(v):return (0,)*8
 # All live edges are reversible. Match the live suffix to a prefix
 # ending with one or two live steps from a stock >= the report.
 n=len(v)
 suffix=1
 l1=l2=t1=t2=once=0
 for i in range(n-1,0,-1):
  x=v[i]
  one=live((pre[i-1]>>x)<<x,v[i-1])
  two=one
  if i>=2:two|=live(live((pre[i-2]>>x)<<x,v[i-2]),v[i-1])
  a,b=int(bool(one&suffix)),int(bool(two&suffix))
  if i==n-1:l1,l2=a,b
  if i>=max(m,n-2):t1|=a;t2|=b
  once|=b
  if once and i<=max(m,n-2):break
  suffix=live(suffix,x)
 return 0,l1,l2,t1,t2,once,once or unrestricted(v),1

data={}
for p,n,rows in sorted(records(raw)):
    vs=defaultdict(list)
    for name,t in zip('S D B C B# C#'.split(),tables):
        v=tuple(value(q,t) for a,q in rows)
        if min(v)>0:vs[tuple(x//gcd(*v) for x in v)].append(name)
    if vs:data[p]=(n,vs)
assert len(data)==98 and sum(len(vs) for n,vs in data.values())==136
print('ATF',EXPECTED,'records',len(data))

from fractions import Fraction
from math import comb

def close(v):
    if v and 2*max(v)>sum(v):return False
    b=1
    for x in v:b=live(b,x)
    return bool(b&1)

def match(rows,v,j,i):
    a,q=rows[j]; b,r=rows[i]
    def label(s):return re.sub(r'[#!?\[\]]','',' '.join(s.split()))
    def num(s):return tuple(re.findall(r'\d+\(N[\w@]+\)',s))
    def end(s):return s.split()[-1] if s else ''
    a,b=label(a),label(b)
    flags={'free'}
    if a==b and re.search(r'M\d',a) and not re.search(r'[xX.]',a):flags.add('label')
    if end(a)==end(b) and re.fullmatch(r'M\d+[^ ]*',end(a)):flags.add('end')
    if v[i]==v[j]:
        flags.add('amount')
        if num(q)==num(r):flags.add('spell')
        if q.split()==r.split():flags.add('literal')
        if 'end' in flags:flags.add('amountEnd')
        if 'label' in flags:flags.add('amountLabel')
        if {'spell','label'}<=flags:flags.add('full')
    return flags

keys='free amount spell literal label end amountEnd amountLabel full'.split()
hits=defaultdict(set)
groups=defaultdict(set)
sizes={}
pairs=defaultdict(set)
predecessors={}
for p,n,rows in sorted(records(raw)):
    if p not in data:continue
    vs=data[p][1]
    N=len(rows); last=N-1
    sizes[p]=(n,N-n)
    z=list(map(max,zip(*(solve(v,n) for v in vs))))
    group='live' if z[0] else 'gain' if z[4] else 'fail'
    groups[group].add(p)
    assert z[4]==z[6]==z[7]
    if z[1] and not z[0]:groups['last1'].add(p)
    if z[2] and not z[0]:groups['last2'].add(p)
    def pos(i):return 'o'+str(i+1) if i<n else 'r'+str(i-n+1)
    def mark(test,flags):
        for k in flags:hits[test,k].add(p)
    info=set()
    candidates=list(range(n,last)) if last>n else list(range(n))
    pred=set()
    for v in vs:
        assert close(v)==bool(solve(v,n)[0])
        optional={k:1 for k in ['amount','spell','full']}
        for i,x in enumerate(v):
            flags=set()
            ok=close(v[:i]+v[i+1:])
            scopes=['global']
            if i>=n:scopes.append('reverse')
            if i>=max(n,last-1):scopes.append('tail')
            if i==last:scopes.append('last')
            for j in range(i):
                f=match(rows,v,j,i)
                flags.update(f)
                dist='adj' if j+1==i else 'far'
                for k in f:
                    pairs[dist,k].add((p,j,i))
                for s in scopes:
                    mark(s+'-'+dist,f)
                    if ok:mark('delete-'+s+'-'+dist,f)
                if i==last and j in candidates and 'amount' in f:pred.add(j)
                if group=='gain' and 'tail' in scopes and len(f)>1:
                    info.add((pos(j),pos(i),','.join(sorted(f-{'free'})),ok,'/'.join(vs[v])))
            for s in scopes:
                mark(s,flags)
                if ok:mark('delete-'+s,flags)
            if group=='gain' and ok:
                info.add(('-',pos(i),'deletable',True,'/'.join(vs[v])))
            for k,b in optional.items():
                optional[k]=live(b,x)|(b if k in flags else 0)
        for k,b in optional.items():
            if b&1:mark('subset',[k])
        if N-n>=2 and close(v[:-2]):mark('dropBoth',['free'])
    predecessors[p]=Fraction(len(pred),len(candidates)) if candidates else Fraction(0)
    print(p,group,n,N-n,'last',rows[-1],'single deletions',[(s,[k for k in keys if p in hits['delete-'+s,k]]) for s in ['last','tail','global']],sorted(info))
L,G,F=[groups[g] for g in ['live','gain','fail']]
assert (len(L),len(G),len(F))==(51,11,36)
print('last1,last2',sorted(groups['last1']),sorted(groups['last2']))
print('pair counts adj far',[(k,len(pairs['adj',k]),len(pairs['far',k])) for k in keys])
print('test key all live gain fail live-union-test addedIDs')
for s in ['last','tail','reverse','global']:
    for prefix in ['', 'delete-']:
        for suffix in ['', '-adj','-far']:
            for k in keys:
                H=hits[prefix+s+suffix,k]
                print(prefix+s+suffix,k,len(H),len(L&H),len(G&H),len(F&H),len(L|H),*sorted(H-L) if prefix else [])
for s,k in [('subset','amount'),('subset','spell'),('subset','full'),('dropBoth','free')]:
    H=hits[s,k]
    print(s,k,len(H),len(L&H),len(G&H),len(F&H),len(L|H),sorted(H-L))
    if s=='subset':assert L|hits['delete-global',k]<=H

def exact(name,obs,polys):
    d=[1]
    for poly in polys:
        r=[0]*(len(d)+len(poly)-1)
        for i,a in enumerate(d):
            for j,b in enumerate(poly):r[i+j]+=a*b
        d=r
    total=sum(d)
    mean=Fraction(sum(i*a for i,a in enumerate(d)),total)
    lo,hi=[Fraction(sum(r),total) for r in (d[:obs+1],d[obs:])]
    print(name,'obs',obs,'mean',mean,float(mean),'lower',lo,float(lo),'upper',hi,float(hi),'support',min(i for i,a in enumerate(d) if a),max(i for i,a in enumerate(d) if a))

# Uniform within-face reorderings with the last fixed. Only its predecessor matters.
for name,S in [('all',set(data)),('gain-fixed',G)]:
    exact('adjacent amount '+name,len(S&hits['last-adj','amount']),
          [[1-predecessors[p],predecessors[p]] for p in sorted(S)])
# Conditional exchangeability of gain labels among current failures.
for strict in [False,True]:
    strata=defaultdict(set)
    for p in G|F:
        n,r=sizes[p]
        strata[(n if strict else None,r,p in hits['delete-last','free'])].add(p)
    print('match obverse length too',strict,'mixed strata',[(k,len(S),len(G&S)) for k,S in sorted(strata.items()) if G&S and F&S])
    for s,k in [('last','amount'),('last','label'),('delete-global','amount'),('delete-tail','amount'),('delete-global','full')]:
        H=hits[s,k]
        polys=[]
        for S in strata.values():
            a,b,c=len(S&H),len(S-H),len(S&G)
            polys.append([comb(a,i)*comb(b,c-i) for i in range(c+1)])
        exact(s+' '+k,len(G&H),polys)

# Independent cyclic shifts of obverse and nonfinal reverse. Keep ties weighted.
def shifts(a):
    return [a[i:]+a[:i] for i in range(max(1,len(a)))]
def repeated_drop(w):
    if max(w)*2>sum(w):return False # unique dominant cannot be a duplicate
    return any(x in w[:i] and close(w[:i]+w[i+1:]) for i,x in enumerate(w))
runs=defaultdict(list)
for p,(n,vs) in data.items():
    N=sum(sizes[p])
    tally=Counter()
    for a,b in product(shifts(tuple(range(n))),shifts(tuple(range(n,N-1)))):
        order=a+b+(N-1,)
        V=[tuple(v[i] for i in order) for v in vs]
        z=list(map(max,zip(*(solve(w,n) for w in V))))
        gain=bool(z[4] and not z[0])
        copy=gain and any(repeated_drop(w) for w in V)
        last=gain and any(w[-1] in w[:-1] for w in V)
        if order==tuple(range(N)):
            assert gain==(p in G) and copy==(p in G&hits['delete-global','amount'])
        tally.update(total=1,gain=gain,copy=copy,last=last)
    for k in ['gain','copy','last']:
        runs[k].append([tally['total']-tally[k],tally[k]])
    if p in G:runs['copy given gain'].append([tally['gain']-tally['copy'],tally['copy']])
for k,polys in runs.items():
    exact('cyclic '+k,len(G) if k=='gain' else len(G&hits['last' if k=='last' else 'delete-global','amount']),polys)
