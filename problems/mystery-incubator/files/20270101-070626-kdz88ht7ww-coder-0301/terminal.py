"""python -B terminal.py INPUT.atf"""
import sys, re, hashlib
from pathlib import Path
from math import gcd
from collections import Counter

sha=lambda b:hashlib.sha256(b).hexdigest()
blob=Path(sys.argv[1]).read_bytes()
assert sha(blob)=="43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
D={}
for block in re.split(rb'(?m)^&',blob)[1:]:
 p=block.split()[0].decode('ascii')
 if p in ('P008212','P009204') or int(sha(p.encode())[:8],16)%100>=65:continue
 assert p not in D
 D[p]=block.decode()
assert len(D)==1016
print('records',len(D))

def rows(s):
 side=''
 out={'o':[],'r':[]}
 cuts=set()
 for l in map(str.strip,s.splitlines()):
  if l.startswith('@column') and side=='@reverse':cuts.add(len(out['r']))
  if l.startswith('@') and not l.startswith('@column'):side=l.split()[0]
  if side not in ('@obverse','@reverse') or not re.match(r'^\d',l):continue
  n,_,b=l.partition(' ')
  a,c,q=b.partition(',')
  if not c:
   m=re.search(r'(?<!\S)\[?\d+\(N',b)
   if not m:continue
   q=b[m.start():]
  if q.strip():out[side[1]].append(q.strip())
 return out['o'],out['r'],sorted(k for k in cuts if 0<k<len(out['r']))

S=dict(N08A=60,N01=120,N14=1200,N34=7200,N48=72000,N45=432000)
Decimal=dict(N01=120,N14=1200,N23=7200,N51=72000,N51G=72000,N54G=432000)
B=dict(N01=120,N14=1200,N34=7200,N51=14400,N54=144000)
C=dict(N39C=1,N30D=2,N30C=4,N24=12,N39B=24,N01=120,N14=720,N45=7200,N34=21600,N48=216000,N46=1296000)
tables={'S':S,'D':Decimal,'B':B,'C':C,'B#':{z+'B':v for z,v in B.items()},'C#':{z+'@b':v for z,v in C.items() if z not in ('N39C','N48','N46')}}
def parse(q,t):
 parts=[re.fullmatch(r'\[?(\d+)\((N[\w@]+)\)[#?!\]]*',x) for x in q.split()]
 if all(m and m[2] in t for m in parts):return sum(int(m[1])*t[m[2]] for m in parts)

def records():
 for p,s in sorted(D.items()):
  a,b,_=rows(s)
  if not a or not b:continue
  group='single' if len(b)==1 else 'multi'
  vectors=set()
  for t in tables.values():
   v=tuple(parse(q,t) for q in a+b)
   if all(x and x>0 for x in v):
    g=gcd(*v)
    vectors.add(tuple(x//g for x in v))
  if vectors:yield p,group,len(a),sorted(vectors)

# Extraction above reused from release111/past.py. Independent search below.

def closes(v,gross):
    # At equal stock larger receipts dominate all continuations.
    states={0:0}
    left=sum(v)
    if 2*max(v)>left:return False
    for x in v:
        left-=x
        nxt={}
        def push(s,h):
            if 0<=s<=left:nxt[s]=max(h,nxt.get(s,-1))
        for s,h in states.items():
            push(s+x,h+x)
            push(s-x,h)
            if x<=(h if gross else s):push(s,h)
        states=nxt
    return 0 in states

def words(v):
    # No dominance merging here. Track stock immediately BEFORE each field.
    def walk(i,s,h,w,b,exc):
        if s>sum(v[i:]):return
        if i==len(v):
            yield w,b,exc
            return
        x=v[i]
        a=b+(s,)
        yield from walk(i+1,s+x,h+x,w+'I',a,exc)
        if x<=s:yield from walk(i+1,s-x,h,w+'D',a,exc)
        if x<=h:yield from walk(i+1,s,h,w+'R',a,exc+((i,) if x>s else ()))
    yield from walk(0,0,0,'',(),())

def show(xs):return ','.join(map(str,sorted(xs))) or '-'

data=list(records())
F,E=set(),set()
for p,group,m,vs in data:
    if any(closes(v,False) for v in vs):F.add(p)
    if any(closes(v,True) for v in vs):E.add(p)
assert F<E and (len(data),sum(len(t[-1]) for t in data),len(F),len(E))==(98,136,51,62)
print('f',show(F))
print('e failures',show({p for p,*_ in data}-E))
hits={}
for p,group,m,vs in data:
    if p not in E-F:continue
    def loc(i):return 'o'+str(i+1) if i<m else 'r'+str(i-m+1)
    def labels(indices):return ','.join(loc(i) for i in sorted(indices)) or '-'
    W=[(v,w,b,j) for v in vs for w,b,j in words(v)]
    n=len(vs[0])
    k=min(len(j) for v,w,b,j in W)
    assert k>0
    print('\n',p,'vectors',vs,'turn',m,'end',dict(Counter(w[-1] for v,w,b,j in W)),
          'exceptions:words',dict(sorted(Counter(len(j) for v,w,b,j in W).items())))
    for title,A in [('min',[r for r in W if len(r[-1])==k]),('all',W)]:
        sets=[set(j) for v,w,b,j in A]
        print(title,'forced',labels(set.intersection(*sets)),'possible stock (Z=after last D, B=before last D)')
        for i in sorted(set.union(*sets)):
            print(loc(i),show({str(b[i])+('B' if 'D' in w[i+1:] else 'Z') for v,w,b,j in A if i in j}))
    print('reverse:words',dict(sorted(Counter(w[m:] for v,w,b,j in W).items())))
    seen=set()
    for v,w,b,j in W:
        if (v,j) not in seen and (len(j)==k or (len(j)==2 and j==(n-2,n-1))) and all(v[i]<=max(b[:i+1]) for i in j):
            print('witness',vs.index(v)+1,w[:m]+'/'+w[m:],labels(j),tuple(b[i] for i in j),'peaks',tuple(max(b[:i+1]) for i in j))
            seen.add((v,j))
        scopes={'terminal':j==(n-1,), 'one':len(j)==1,'reverse':min(j)>=m,
                'oneReverse':len(j)==1 and min(j)>=m,'oneLast2':len(j)==1 and min(j)>=n-2,
                'last2':min(j)>=n-2,'last2reverse':min(j)>=max(m,n-2),
                'postclose':'D' not in w[min(j):], 'zero':all(b[i]==0 for i in j),'any':True}
        bounds={'gross':True,'peak':all(v[i]<=max(b[:i+1]) for i in j),
                'prevAmount':all(v[i]<=v[i-1] for i in j),
                'prevStock':all(v[i]<=b[i-1] for i in j)}
        for a,ok in scopes.items():
            for c,valid in bounds.items():
                h=hits.setdefault((a,c),set())
                if ok and valid:h.add(p)

single={p for p,g,*_ in data if g=='single'}
print('\nscope bound single/72 multi/26 total/98 gains over f')
for (a,c),h in [(('f','-'),set()),*hits.items()]:
    t=F|h
    print(a,c,len(t&single),len(t-single),len(t),show(h))
assert hits['any','gross']==E-F

