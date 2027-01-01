"""Relaxed stock controls. Reader and six valuation tables from ledger109."""
import sys, re, hashlib
from pathlib import Path
from math import gcd
from functools import cache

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

from itertools import product
from collections import defaultdict
# A bit per earlier field. Each mask is one possible reference.
def refs(v,i,h,mode):
 out=[]
 for b in range(i):
  if not h>>b&1:continue
  s=z=0
  for a in range(b,-1,-1):
   if not h>>a&1:
    if mode=='physical':break
    continue
   z|=1<<a
   s+=v[a]
   if s==v[i]:out.append(z)
   if s>=v[i]:break
 return out

def search(v,mode,distinct=False,lock=-1,first=True):
 n=len(v)
 if 2*max(v)>sum(v):return
 # Superset of stocks that can close using 2*incoming <= nonlocked prefix + stock.
 back=[{0} for _ in range(n+1)]
 for i in reversed(range(n)):
  x=v[i]
  prefix=sum(v[:i])-(v[lock] if 0<=lock<i else 0)
  back[i]={s+d for s in back[i+1] for d in ((0,) if i==lock else (-x,0,x)) if 0<=s+d<=prefix and (d or 2*x<=prefix+s)}
 cap=(1<<(max(v)+1))-1
 def walk(i,s,h,sub,w,used,notes):
  if s not in back[i]:return
  if i==n:
   yield w,notes
   return
  x=v[i]
  if i!=lock:
   yield from walk(i+1,s+x,h|1<<i,sub|(sub<<x)&cap,w+'I',used,notes)
   if s>=x:yield from walk(i+1,s-x,h,sub,w+'D',used,notes)
  if s in back[i+1] and sub>>x&1:
   if mode=='subset':
    yield from walk(i+1,s,h,sub,w+'R',used,notes)
   else:
    for z in refs(v,i,h,mode):
     if distinct and z&used:continue
     yield from walk(i+1,s,h,sub,w+'R',used|z,notes+((i,z),))
     if first and not distinct:break
 yield from walk(0,0,0,1,'',0,())

def label(i,m):return 'o'+str(i+1) if i<m else 'r'+str(i-m+1)
def show(v,m,item):
 w,notes=item
 s=0
 for i,k in enumerate(w):
  s+=v[i]*{'I':1,'D':-1,'R':0}[k]
  assert s>=0
 assert s==0
 words=[w[:m]+'/'+w[m:]]
 for i,z in notes:
  idx=[j for j in range(i) if z>>j&1]
  assert all(w[j]=='I' for j in idx) and sum(v[j] for j in idx)==v[i]
  words.append(label(i,m)+'='+'+'.join(label(j,m) for j in idx))
 return ' '.join(words)

tests={'d':('subset',False),'F':('filtered',False),'P':('physical',False),'Fu':('filtered',True),'Pu':('physical',True)}
groups=defaultdict(set)
hits=defaultdict(set)
for p,k,m,vs in records():
 groups[k].add(p)
 for v in vs:
  print(p,v[:m],v[m:])
  for name,(mode,u) in tests.items():
   item=next(search(v,mode,u),None)
   if item:hits[name].add(p)
   print(name,show(v,m,item) if item else '-')
   if p in ('P009341','P009196','P009526'):
    lock=m if p=='P009341' else -1
    items=list(search(v,mode,u,lock,False))
    words=sorted(set(w for w,_ in items))
    print(' focus',name,'words',len(words),'certificates' if name!='d' else 'words',len(items))
    if words:print(' roles',*[''.join(sorted(set(col))) for col in zip(*words)])
    for item in items:print('  ',show(v,m,item))
assert hits['Pu']<=hits['Fu']<=hits['F']<=hits['d'] and hits['Pu']<=hits['P']<=hits['F']
groups['all']=groups['single']|groups['multi']
for g,ids in groups.items():
 print(g,len(ids),[(a,len(ids&hits[a])) for a in tests])
 for a,b in [('d','F'),('F','P'),('F','Fu'),('P','Pu'),('Fu','Pu')]:
  print(a,'minus',b,sorted(ids&(hits[a]-hits[b])))
assert len(groups['all'])==98 and len(hits['d'])==48

from collections import Counter
for p,k,m,vs in records():
 if p!='P009341':continue
 v=vs[-1]
 for mode,u in [('physical',False),('physical',True)]:
  words=Counter(w[m:] for w in set(w for w,_ in search(v,mode,u,-1,False)))
  print(mode,u,words)
 for i in (m,m+5):
  print('raw obverse blocks',v[i],[(a+1,b) for a in range(m) for b in range(a+1,m+1) if sum(v[a:b])==v[i]])
 items=list(search(v,'filtered',False,m,False))
 for j in [m,m+4,m+5]:
  print(label(j,m),Counter(tuple(label(a,m) for a in range(j) if z>>a&1) for _,notes in items for i,z in notes if i==j))
