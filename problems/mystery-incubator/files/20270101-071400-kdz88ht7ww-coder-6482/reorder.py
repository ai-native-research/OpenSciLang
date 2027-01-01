"""python -B reorder.py ../starter_data/proto_elamite.atf
Extraction and replay adapted from release112/delay.py.
"""
import sys, re, hashlib
from pathlib import Path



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

from math import gcd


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


def solve(v,n,order,k=0):
    # Merge histories with identical stock, lag window and observed reverse
    # roles. A bit per original (position,role) preserves exact marginals.
    if 2*max(v)>sum(v):return {}
    front={((0,),'-'*(len(v)-n)):(0,'')}
    left=sum(v)
    for i in order:
        x=v[i]
        left-=x
        out={}
        for (h,w),(mask,path) in front.items():
            b=h[0]
            for j,y in enumerate((b+x,b-x,b)):
                if not 0<=y<=left or (j==2 and x>max(h)):continue
                c='IDR'[j]
                z=w if i<n else w[:i-n]+c+w[i-n+1:]
                key=((y,)+h[:k],z)
                old,example=out.get(key,(0,None))
                out[key]=(old|mask|(1<<(3*i+j)),example or path+c)
        front=out
    ans={}
    for (h,w),(mask,path) in front.items():
        replay(tuple(v[i] for i in order),n,path,k,False)
        original=''.join(path[order.index(i)] for i in range(len(v)))
        assert original[n:]==w and h[0]==0
        ans[w]=(mask|ans.get(w,(0,))[0],original)
    return ans

def move(a,i,d):
    b=list(a)
    b.insert(i-d,b.pop(i))
    return tuple(b)

W=defaultdict(set)
V=defaultdict(set)
M=defaultdict(set)
examples={}
single=set()
for p,(n,vs) in data.items():
    for v,names in vs.items():
        a=tuple(range(len(v)))
        t=len(v)-1
        if n==t:single.add(p)
        def run(label,order,k=0):
            for w,(mask,path) in solve(v,n,order,k).items():
                W[label].add((p,w))
                V[label].add((p,v,w))
                examples.setdefault((label,p,w),('/'.join(names),v,path[:n]+'/'+w,tuple(i+1 for i in order)))
                for i in a:
                    for j,c in enumerate('IDR'):
                        if mask & (1<<(3*i+j)):M[label].add((p,i,c))
        run('current',a)
        run('lag1',a,1)
        run('lag2',a,2)
        run('swapReverse',move(a,t,1) if t>n else a)
        for d in (1,2):
            run('last'+str(d),move(a,t,min(t,d)))
            run('inside'+str(d),move(a,t,min(t-n,d)))
            run('pen'+str(d),move(a,t-1,min(t-1,d)) if t>n else a)
        run('exact2',move(a,t,2) if t>=2 else a)
        run('pair',a[:-3]+a[-2:]+a[-3:-2] if t>n else a)

def union(label,*parts):
    for db in W,V,M:db[label]=set.union(*(db[x] for x in parts))
    for p,w in W[label]:
        x=next(x for x in parts if (p,w) in W[x])
        examples[label,p,w]=examples[x,p,w]
union('optReverse','current','swapReverse')
union('optInside','optReverse','inside2')
union('opt1','current','last1')
union('opt2','opt1','last2')
union('opt02','current','last2')
union('optTail','opt2','pen1','pen2')
union('optPair','optTail','pair')
for db in (W,V):
    db['reportOnly']=db['current']|{r for r in db['opt2'] if r[-1].endswith('R')}

# A moved report changes no stocks. Undoing it gives a legal lag2 path.
assert V['reportOnly']<=V['lag2']
reportW=W.pop('reportOnly')
reportV=V.pop('reportOnly')
def ids(s):return {x[0] for x in s}
def show(s):return ' '.join(sorted(s)) or '-'
def roles(s,p,i):return ''.join(sorted(c for q,j,c in s if (q,j)==(p,i)))
def loc(p,i):
    n=data[p][0]
    return 'o'+str(i+1) if i<n else 'r'+str(i-n+1)
L='lag2'
assert [(len(ids(W[x])),len(W[x])) for x in ('current','lag1',L)]==[(51,105),(61,161),(62,202)]
print('rule single multi records words vector-words lost/gained vs lag2: records words obverse-roles reverse-roles (roles on shared IDs)')
for x,s in W.items():
    a,b=ids(s),ids(W[L])
    m,l=({r for r in M[y] if r[0] in a&b} for y in (x,L))
    o=lambda z:{r for r in z if r[1]<data[r[0]][0]}
    print(x,len(a&single),len(a-single),len(a),len(s),len(V[x]),len(b-a),len(a-b),len(W[L]-s),len(s-W[L]),len(o(l-m)),len(o(m-l)),len((l-m)-o(l-m)),len((m-l)-o(m-l)))
for title,db in [('IDs',{x:ids(s) for x,s in W.items()}),('words',W),('vector-words',V),('roles',M)]:
    groups=defaultdict(list)
    for x,s in db.items():groups[frozenset(s)].append(x)
    print(title,'equal groups',[g for g in groups.values() if len(g)>1])
for x,s in W.items():
    print('\n',x)
    for y in ('current',L):
        print('vs',y,'lost',show(ids(W[y])-ids(s)),'gained',show(ids(s)-ids(W[y])))
    for p in sorted(ids(s)&ids(W[L])):
        n,vs=data[p]
        for i in range(len(next(iter(vs)))):
            r,u=roles(M[L],p,i),roles(M[x],p,i)
            if r!=u:print('change',p,loc(p,i),r,'->',u)
    for y,z in ((L,x),(x,L)):
        for p,w in sorted(W[y]-W[z]):
            print('only',y,p,w,*examples[y,p,w])
print('\nOriginal reverse words by ID')
for p in data:
    print(p,*[x+'='+show({w for q,w in W[x] if p==q}).replace(' ',',') for x in W])

print('report only',len(ids(reportW)),len(reportW),'missing IDs',show(ids(W[L])-ids(reportW)))
for x,y in [('opt1','lag1'),('opt2',L),('optReverse','optInside'),('last2','exact2'),('opt02',L)]:
    a,b=({(p,v) for p,v,w in V[z]} for z in (x,y))
    print(x,y,'vectors',len(a),len(b),'first only',sorted(a-b),'second only',sorted(b-a))
    print('word intersection',len(W[x]&W[y]),'IDs with different words',show(ids(W[x]^W[y])))
    print('disjoint on shared IDs',show((ids(W[x])&ids(W[y]))-ids(W[x]&W[y])))
    print('changed sites',len({(p,i) for p,i,c in M[x]^M[y]}))
assert ids(W['opt1'])==ids(W['lag1']) and ids(W['opt2'])==ids(W[L])
assert ids(W['last2'])-ids(W['current'])==ids(W[L])-ids(W['current'])
assert (len(W[L]-W['opt2']),len(W['opt2']-W[L]))==(57,37)
for x in ('last1','last2','lag2','opt2'):
    for p,w in sorted(W[x]):
        if p in ('P009028','P008138','P009296'):
            print(x,p,w,*examples[x,p,w])

for v,expected in [((1,2,1),(False,True)),((5,5,1,2),(True,False))]:
    a=tuple(range(len(v)))
    n=len(v)-1
    actual=(bool(solve(v,n,a,2)),any(solve(v,n,move(a,n,d)) for d in range(3)))
    assert actual==expected
    print('toy lag2 opt2',v,actual)
assert reportW==W[L]&W['opt2']
assert len({(p,i) for p,i,c in M[L]^M['opt2']})==53
assert len(ids(W[L]^W['opt2']))==19
assert ids(W[L])-ids(W[L]&W['opt2'])=={'P009028'}
for x,y in [('opt1','lag1'),('opt2',L),('opt02',L)]:
    assert {(p,v) for p,v,w in V[x]}=={(p,v) for p,v,w in V[y]}
for x in (L,'opt2'):
    print('P009341 r1=R',x,show(w for p,w in W[x] if p=='P009341' and w.startswith('R')))
