"""Relaxed stock controls. Reader and six valuation tables from the retrospective ledger test."""
import sys, re, hashlib
from pathlib import Path
from math import gcd
from itertools import product
from fractions import Fraction
import random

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

def accepts(v):
 # Bit i means stock i is reachable. A report preserves only bits >= x.
 # The largest field needs at least x in other fields to balance or cover it.
 if 2*max(v)>sum(v):return False
 bits=1
 for x in v:
  high=bits>>x
  bits=((bits|high)<<x)|high
 return bool(bits&1)


def rotations(face):
 return [face[i:]+face[:i] for i in range(len(face))]

def trial(m,vs,rngs):
 idx=list(range(len(vs[0])))
 a,b=idx[:m],idx[m:]
 def hit(order):
  return any(accepts([v[i] for i in order]) for v in vs)
 fixed=hit(idx)
 cuts=[hit(x+y) for x,y in product(rotations(a),rotations(b))]
 assert cuts[0]==fixed
 # Keep every maximum in every admissible reading at its observed index.
 pins=set()
 for v in vs:
  top=max(v)
  pins.update(i for i,x in enumerate(v) if x==top)
 free=[i for i in idx if i not in pins]
 def draw(rng,blocks):
  order=idx.copy()
  for block in blocks:
   perm=block.copy()
   rng.shuffle(perm)
   for i,j in zip(block,perm):order[i]=j
  return hit(order)
 sims=[[draw(rng,blocks) for _ in range(999)]
       for rng,blocks in zip(rngs,((a,b),(idx,),(free,)))]
 return fixed,Fraction(sum(cuts),len(cuts)),sims,len(pins)

def report(k,data):
 obs=sum(d[0] for d in data)
 dist=[Fraction(1)]
 for _,q,_,_ in data:
  dist=[x*(1-q)+y*q for x,y in zip(dist+[0],[0]+dist)]
 assert sum(dist)==1
 print(k,len(data),'observed',obs,'multiple pins',sum(d[3]>1 for d in data))
 print('face rotations mean',float(sum(d[1] for d in data)),
       'lower',sum(dist[:obs+1]),'upper',sum(dist[obs:]),
       'variable',sum(0<d[1]<1 for d in data))
 for i,name in enumerate(('within','whole','pinned')):
  counts=list(map(sum,zip(*(d[2][i] for d in data))))
  print(name,'mean',sum(counts)/999,'range',min(counts),max(counts),
        'lower',(1+sum(x<=obs for x in counts))/1000,
        'upper',(1+sum(x>=obs for x in counts))/1000)

if __name__=='__main__':
 rngs=[random.Random(seed) for seed in (110,111,112)]
 groups={'single':[],'multi':[]}
 for p,k,m,vs in records():
  d=trial(m,vs,rngs)
  groups[k].append(d)
  print(p,k,'fixed',int(d[0]),'rotation',d[1],'shuffle hits',*map(sum,d[2]),'pins',d[3])
 assert list(map(len,groups.values()))==[72,26]
 for k,data in groups.items():report(k,data)
 report('combined',groups['single']+groups['multi'])
