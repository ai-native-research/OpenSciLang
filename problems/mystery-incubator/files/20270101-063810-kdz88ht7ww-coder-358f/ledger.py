"""Necessary conditions for posting a whole account across a face turn."""
import sys, re, hashlib
from pathlib import Path
from itertools import combinations
from collections import Counter
from fractions import Fraction
from math import comb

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
def solve(O,r):
 # Every reverse entry is either incoming or outgoing. Incoming mass fixed.
 gap=sum(r)-O
 if gap<0:return 'short',[],0
 if gap==0:return 'ordinary',[],0
 if gap%2:return 'odd',[],0
 wins=[]
 for k in range(1,len(r)):
  for ix in combinations(range(len(r)),k):
   if 2*sum(r[i] for i in ix)==gap:wins.append(ix)
 # Events disjoint because every row is positive.
 null=sum((Fraction(1,comb(len(r),len(ix))) for ix in wins),Fraction())
 return ('prefix' if null and any(ix==tuple(range(len(ix))) for ix in wins)
         else 'scattered' if wins else 'impossible'),wins,null

def run():
 counts=Counter()
 for p,s in D.items():
  a,b,cuts=rows(s)
  if not a or len(b)<2:continue
  counts['multi']+=1
  groups={}
  for key,t in tables.items():
   v=tuple(parse(q,t) for q in a+b)
   if all(x and x>0 for x in v):groups.setdefault(v,[]).append(key)
  if not groups:continue
  counts['full']+=1
  clean=not any(re.search(r'[?!#\[\]]',q) for q in a+b)
  counts['clean']+=clean
  states=set()
  for v,names in groups.items():
   O=sum(v[:len(a)])
   r=v[len(a):]
   state,wins,null=solve(O,r)
   states.add(state)
   print(p,'plain' if clean else 'flag',','.join(names),O,r,cuts,state,wins,null)
  counts['/'.join(sorted(states))]+=1
 print(counts)
run()
from functools import lru_cache
from itertools import permutations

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

def audit():
 for p,s in D.items():
  a,b,cuts=rows(s)
  if not a or len(b)<2:continue
  seen=set()
  for name,t in list(tables.items())+[(str(n),dict(Decimal,N23=120*n)) for n in (100,120)]:
   v=tuple(parse(q,t) for q in a+b)
   if not all(x and x>0 for x in v) or v in seen:continue
   seen.add(v)
   o,r=v[:len(a)],v[len(a):]
   evaluate=ledger(o,r); words=evaluate(r)
   if words or name.isdigit():
    orders=set(permutations(r))
    print('ledger',p,name,o,r,sorted(words),'accepted orders',sum(bool(evaluate(h)) for h in orders),'of',len(orders))
audit()

