"""Necessary conditions for posting a whole account across a face turn."""
import sys, re, hashlib
from pathlib import Path
from itertools import combinations
from collections import Counter



sha=lambda b:hashlib.sha256(b).hexdigest()
blob=Path(sys.argv[1]).read_bytes()
print(sha(blob))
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
from functools import lru_cache


def ledger(a,b):
 # Sorted multiset of still-available indivisible amounts.
 @lru_cache(None)
 def leftover(pool,x):
  if not x:return {pool}
  if not pool or sum(pool)<x:return set()
  if sum(pool)==x:return {()}
  y=pool[-1]
  out={r+(y,) for r in leftover(pool[:-1],x)}
  if y<=x:out.update(leftover(pool[:-1],x-y))
  return out
 def add(pool,x):return tuple(sorted(pool+(x,)))
 @lru_cache(None)
 def walk(pool,o,r):
  if not (o or r):return {''} if not pool else set()
  if sum(pool)>sum(r):return set()
  x=(o or r)[0]
  tail=(o[1:],r) if o else ((),r[1:])
  ans={'I'+w for w in walk(add(pool,x),*tail)}
  for rest in leftover(pool,x):
   if not o:ans.update('D'+w for w in walk(rest,*tail))
   if len(pool)-len(rest)>=2:
    ans.update('M'+w for w in walk(add(rest,x),*tail))
  return ans
 return lambda order: walk((),a,order)


# Independent row extraction. Preserve physical source line, column, number and raw field.
def aligned(s):
 side=col=''
 out={'o':[], 'r':[]}
 for ln,line in enumerate(s.splitlines(),1):
  l=line.strip()
  if l.startswith('@column'):col=l[7:].strip()
  elif l.startswith('@'):side={'@obverse':'o','@reverse':'r'}.get(l.split()[0]);col=''
  elif side and l and l[0].isdigit():
   body=l.split(' ',1)
   if len(body)<2:continue
   m=re.search(',',body[1]) or re.search(r'(?:^|(?<=\s))(?=\[?\d+\(N)',body[1])
   if not m:continue
   a,q=body[1][:m.start()].strip(),body[1][m.end():].strip()
   if not q:continue
   token=a.split()[-1].strip('#?![]') if a else ''
   t=token if re.match(r'^(M\d|\|.*M\d)',token) else None
   f=re.match(r'M\d+',t or '')
   out[side].append((side+body[0].rstrip('.')+'@'+col+'/'+str(ln),a,q,t,f[0] if f else t))
 return out['o'],out['r']

# Replay a numeric word with distinct live row IDs.
def forward(v,w):
 def step(i,pool,edges):
  if i==len(v):
   if not pool:yield edges
   return
  if w[i]=='I':
   yield from step(i+1,pool+(i,),edges)
   return
  merge=w[i]=='M'
  def subsets(ids,x):
   if not x:
    yield ()
   elif ids and sum(v[j] for j in ids)>=x:
    j=ids[-1]
    yield from subsets(ids[:-1],x)
    if v[j]<=x:
     for t in subsets(ids[:-1],x-v[j]):yield t+(j,)
  for pick in subsets(tuple(sorted(pool,key=v.__getitem__)),v[i]):
    sub=tuple(sorted(pick))
    if merge and len(sub)<2:continue
    rest=tuple(j for j in pool if j not in sub)
    yield from step(i+1,rest+((i,) if merge else ()),edges+((i,sub),))
 return step(0,(),())

# Independent graph check: assign each output once to a later demand.
def backward(v,w):
 need={i:v[i] for i,x in enumerate(w) if x!='I'}
 kids={i:[] for i in need}
 order=sorted(range(len(v)),key=v.__getitem__)
 def assign(k):
  j=order[k] if k>=0 else -1
  if j<0:
   if all(not need[i] and len(kids[i])>=(2 if w[i]=='M' else 1) for i in need):
    yield tuple((i,tuple(sorted(kids[i]))) for i in need)
   return
  if w[j]=='D':
   yield from assign(k-1)
   return
  for i in need:
   if i>j and need[i]>=v[j]:
    need[i]-=v[j];kids[i].append(j)
    yield from assign(k-1)
    kids[i].pop();need[i]+=v[j]
 return assign(len(v)-1)

def audit():
 totals=Counter();hits={};multi=full=0
 for p,s in sorted(D.items()):
  a,b,_=rows(s)
  if not a or len(b)<2:continue
  multi+=1
  o,r=aligned(s)
  assert [[z[2] for z in side] for side in (o,r)]==[a,b]
  data=o+r
  groups={}
  for name,t in tables.items():
   v=tuple(parse(q,t) for q in a+b)
   if all(x and x>0 for x in v):groups.setdefault(v,[]).append(name)
  if not groups:continue
  full+=1
  print(p,'fields',*data,sep='\n')
  passed=set()
  for v,names in groups.items():
   words=ledger(v[:len(a)],v[len(a):])(v[len(a):])
   print(p,','.join(names),v,sorted(words))
   for w in sorted(words):
    graphs=set(forward(v,w))
    assert graphs and graphs==set(backward(v,w))
    hits.setdefault(p,set()).add(w)
    print('word',w,'graphs',len(graphs))
    for i,x in enumerate(w):
     if x=='M':
      choices={dict(g)[i] for g in graphs}
      print(' M',data[i][0],len(choices),'child sets; possible children',*(data[j][0] for j in sorted(set().union(*choices))))
    for key,col in [('terminal',3),('family',4)]:
     for loose in (False,True):
      for mode,rule in [('all',all),('one',any)]:
       tag=key+'-'+mode+('?' if loose else '')
       def ok(i,j):
        x,y=data[i][col],data[j][col]
        return x==y if x and y else loose
       good=[g for g in graphs if all(rule(ok(i,j) for j in sub) for i,sub in g if w[i]=='M')]
       if good:passed.add(tag)
       if 'M' in w:
        print(tag,len(good),[(data[i][0],[data[j][0] for j in sub]) for i,sub in min(good or graphs)])
  totals.update(passed)
 print(multi,full,len(hits),hits,totals)
 assert (multi,full,len(hits))==(167,26,9)
audit()

