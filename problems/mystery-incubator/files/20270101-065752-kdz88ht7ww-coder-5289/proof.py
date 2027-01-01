"""python -B proof.py ../starter_data/proto_elamite.atf"""
import sys,re,hashlib
from pathlib import Path
from collections import Counter
from functools import lru_cache
from itertools import product

raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
block,=[b for b in re.split(r'(?m)^&',raw.decode()) if b.startswith('P009341 ')]
def read(t,u):
    vals=[]
    for side in block.split('@obverse')[1].split('@reverse'):
        a=[]
        for q in re.findall(r'(?m)^\d+\..*?,(.*)$',side):
            a.append(sum(int(k)*{'01':1,'14':t,'34':u}[s]
                         for k,s in (re.fullmatch(r'(\d+)\(N(\d+)\)#?',z).groups() for z in q.split())))
        vals+=a
        print(a)
    assert len(vals)==22
    return vals

def solve(v):
    # s = stock needed, h = minimum cumulative receipts needed at this boundary.
    def back(i,s,h,w):
        if max(s,h)>sum(v[:i]):return
        if not i:
            yield w
            return
        x=v[i-1]
        if i!=17:
            if s>=x:yield from back(i-1,s-x,max(0,h-x),'I'+w)
            yield from back(i-1,s+x,h,'D'+w)
        yield from back(i-1,s,max(x,h),'R'+w)
    words=list(back(len(v),0,0,''))
    counts=Counter(w[16:] for w in words)
    # Independent forward counts, merged by stock, receipts and reverse prefix.
    pool=Counter({(0,0,''):1})
    for i,x in enumerate(v):
        nxt=Counter()
        for (s,g,p),n in pool.items():
            for k in ('R' if i==16 else 'IDR'):
                if (k=='D' and s<x) or (k=='R' and g<x):continue
                nxt[s+x*((k=='I')-(k=='D')),g+x*(k=='I'),p+(k if i>=16 else '')]+=n
        pool=nxt
    check=Counter()
    for (s,g,p),n in pool.items():
        if s==0:check[p]+=n
    assert check==counts
    print('suffixes',counts,'total',len(words))
    return words

assert not solve(read(6,180))
v=read(10,60)
words=solve(v)
def label(i):return 'o'+str(i+1) if i<16 else 'r'+str(i-15)
def intervals(t):
    return [(a,b) for a in range(16) for b in range(a+1,17) if sum(v[a:b])==t]
for t in (56,11,40):
    print(t,[(a+1,b,sum(set(w[a:b])=={'I'} for w in words)) for a,b in intervals(t)])
summary=Counter()
for w in sorted(words):
    ways=[1]+[0]*90
    bad=[]
    for i,(k,x) in enumerate(zip(w,v)):
        if k=='I':
            for j in range(90,x-1,-1):ways[j]+=ways[j-x]
        if k=='R' and not ways[x]:bad.append(label(i))
    summary[w[16:],tuple(bad),'D' in w[:16]]+=1
    print(w[:16],w[16:],'missing',bad)
print('suffix, missing exact reports, obverse D',summary)

# Minimize four metrics separately over all exact report assignments.
# Equal unit inputs are interchangeable for reverse reports. For two
# obverse unit reports it suffices to try one common or two distinct
# prior unit sources. Earliest available sources realize either pattern
# whenever that pattern is feasible.
@lru_cache(None)
def opt(items,a,b,c):
    if min(a,b,c)<0 or max(a,b,c)>sum(x for x,h in items):return (999,)*4
    if not items:return (0,)*4
    x,h=items[0]
    best=[999]*4
    for i,j,k in product(range(1 if x in (3,4) else 2),range(2),range(2)):
        q=h+i+j+k
        costs=(x*max(q-1,0),x*(q>=2),int(q>=2),x*i*k)
        tail=opt(items[1:],a-i*x,b-j*x,c-k*x)
        for m in range(4):best[m]=min(best[m],costs[m]+tail[m])
    return tuple(best)
mins=Counter()
for w in words:
    rr=[i for i in range(16) if w[i]=='R']
    units=[i for i in range(16) if w[i]=='I' and v[i]==1]
    options=[()] if not rr else [(units[0],units[0]),tuple(units[:2])]
    scores=[]
    for sources in options:
        if any(j>=i for j,i in zip(sources,rr)):continue
        items=tuple(sorted(((v[i],sources.count(i)) for i,k in enumerate(w) if k=='I'),reverse=True))
        scores.append(opt(items,56,11,40))
    if scores:mins[bool(rr),tuple(map(min,zip(*scores)))]+=1
print('obverse R, minima (excess mass, distinct repeated mass, repeated fields, intersection 56/40)',mins)
for missing in (1,2):
    items=tuple(sorted([(x,0) for x in v[:16]+[3,4]],reverse=True)[:-missing])
    print('reverse reports alone, omitted units',missing,opt(items,56,11,40))
