"""python -B tail.py INPUT.atf
Fixed within-face permutation controls.
"""
import sys, re, hashlib
from pathlib import Path
from math import gcd
from itertools import product
import random

if not __debug__ or len(sys.argv)!=2:
 sys.exit('Usage: python -B tail.py INPUT.atf')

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

def trial(m,vs,rngs):
 idx=list(range(len(vs[0])))
 pins={i for v in vs for i,x in enumerate(v) if x==max(v)}
 faces=[idx[:m],idx[m:]]
 free=[[i for i in f if i not in pins] for f in faces]
 valid=[v for v in vs if 2*max(v)<=sum(v)]
 cache={}
 def hit(order):
  z=(0,)*8
  for v in valid:
   w=tuple(v[i] for i in order)
   if w not in cache:cache[w]=solve(w,m)
   z=tuple(map(max,z,cache[w]))
   if z[0]:break
  assert z[0]<=z[1]<=min(z[2:4])<=max(z[2:4])<=z[4]<=z[5]<=z[6]<=z[7]
  return z
 def draw(rng,blocks):
  order=idx.copy()
  for f in blocks:
   a=f.copy()
   rng.shuffle(a)
   for i,j in zip(f,a):order[i]=j
  return hit(order)
 obs=hit(idx)
 sims=[[draw(r,b) for _ in range(999)] for r,b in zip(rngs,[faces,free])]
 return obs,sims,sorted(i+1 for i in pins)

def backward_e(v):
 # Minimum auxiliary value needed before the suffix at each stock.
 # e uses gross receipts.
 limit=sum(v)
 need={0:0}
 for x in reversed(v):
  limit-=x
  prev={}
  def put(s,r):
   if 0<=s<=limit and r<prev.get(s,float('inf')):prev[s]=r
  for t,r in need.items():
   put(t-x,max(0,r-x))
   put(t+x,r)
   put(t,max(x,r))
  need=prev
 return int(need.get(0)==0)

def independent(v,m):
 # Direct forward stock histories. Each mask records all rules still
 # permitting a path, with exception use tracked separately.
 # A closing word cannot fund a field larger than all other fields.
 gross=backward_e(v)
 if max(v)>sum(v)-max(v):
  assert not gross
  return (0,)*8
 d={(0,0,0,False):127}
 left=sum(v)
 for i,x in enumerate(v):
  left-=x
  nxt={}
  def put(t,used,mask):
   if mask and 0<=t<=left:
    key=t,s,a,used
    nxt[key]=nxt.get(key,0)|mask
  for (s,a,b,used),mask in d.items():
   put(s+x,used,mask)
   put(s-x,used,mask)
   if x<=s:put(s,used,mask)
   elif x<=max(a,b):
    last=i==len(v)-1
    tail=i>=m and len(v)-i<=2
    allow=64
    if not used:
     allow|=32
     if last:allow|=2*(x<=a)+4
     if tail:allow|=8*(x<=a)+16
    put(s,True,mask&allow)
  d=nxt
 mask=0
 for z in d.values():mask|=z
 return tuple((mask>>i)&1 for i in range(7))+(gross,)

def check():
 count=0
 for n in range(2,7):
  for v in product((1,2,3),repeat=n):
   for m in range(1,n):
    assert solve(v,m)==independent(v,m),(v,m)
    count+=1
 print('independent short checks',count)
 readings=[(v,m) for _,_,m,vs in records() for v in vs]
 assert len(readings)==136
 for v,m in readings:assert solve(v,m)==independent(v,m),v
 print('independent observed checks passed',len(readings))

pairs=[(i,j) for i in range(1,8) for j in range(i)]
def summary(name,data):
 print(name,len(data),'observed face_mean excess upper lower pinned_mean excess upper lower')
 def combine(a):
  z=tuple(map(sum,zip(*a)))
  return z+tuple(z[i]-z[j] for i,j in pairs)
 obs=combine(d[0] for d in data)
 dist=[list(zip(*(combine(row) for row in zip(*(d[1][j] for d in data))))) for j in range(2)]
 if name=='combined':assert (obs[0],obs[7])==(51,62)
 for i,label in enumerate(names+[names[i]+'-'+names[j] for i,j in pairs]):
  line=[label,obs[i]]
  for cols in dist:
   col=cols[i]
   mean=sum(col)/999
   upper=(1+sum(x>=obs[i] for x in col))/1000
   lower=(1+sum(x<=obs[i] for x in col))/1000
   line.extend([f'{mean:.4f}',f'{obs[i]-mean:+.4f}',f'{upper:.3f}',f'{lower:.3f}'])
  print(*line)

def main():
 check()
 print('order',*names)
 for j in (4,5,6):
  ids=[p for p,k,m,vs in records() if any(cumulative(v) for v in vs if 2*max(v)<=sum(v)) and not any(solve(v,m)[j] for v in vs)]
  print('e minus',names[j],len(ids),*ids)
 rngs=[random.Random(s) for s in (110,111)]
 groups={'single':[],'multi':[]}
 print('999 draws each; seeds 110 face and 111 pinned within face')
 print('id group obverse_count reverse_count observed face_hits pinned_face_hits pins_1based')
 for p,k,m,vs in records():
  d=trial(m,vs,rngs)
  groups[k].append(d)
  print(p,k,m,len(vs[0])-m,''.join(map(str,d[0])),
        *[','.join(map(str,map(sum,zip(*a)))) for a in d[1]],','.join(map(str,d[2])))
 assert [len(g) for g in groups.values()]==[72,26]
 summary('combined',groups['single']+groups['multi'])
 for k,g in groups.items():summary(k,g)

if __name__=='__main__':main()
