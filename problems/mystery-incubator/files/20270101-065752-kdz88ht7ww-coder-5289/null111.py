"""python -B null111.py INPUT.atf
Fixed within-face permutation controls.
"""
import sys, re, hashlib
from pathlib import Path
from math import gcd
from itertools import product
import random

if not __debug__ or len(sys.argv)!=2:
 sys.exit('Usage: python -B null111.py INPUT.atf')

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

def solve(v):
 # No field can exceed total receipts, at most half the sum on closure.
 if 2*max(v)>sum(v):return (0,0,0,0)
 # Bit s denotes reachable stock s. Reports retain eligible bits in place.
 t=e=c=1
 for x in v:
  t=(t<<x)|(t>>x)
  e=(e<<x)|(e>>x)|(e&(1<<x))
  c=(c<<x)|(c>>x)|((c>>x)<<x)
 return t&1,e&1,c&1,int(c&1 or cumulative(v))

def trial(m,vs,rngs):
 idx=list(range(len(vs[0])))
 pins={i for v in vs for i,x in enumerate(v) if x==max(v)}
 faces=[idx[:m],idx[m:]]
 free=[[i for i in f if i not in pins] for f in faces]
 valid=[v for v in vs if 2*max(v)<=sum(v)]
 cache={}
 def hit(order):
  z=(0,0,0,0)
  for v in valid:
   w=tuple(v[i] for i in order)
   if w not in cache:cache[w]=solve(w)
   z=tuple(map(max,z,cache[w]))
   if z[0]:break
  assert list(z)==sorted(z)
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

def summary(name,data):
 print(name,len(data),'observed face_mean excess upper pinned_face_mean excess upper')
 def combine(a):
  t,e,c,h=map(sum,zip(*a))
  return t,e,c,h,e-t,c-e,h-c,c-t,h-t
 obs=combine([d[0] for d in data])
 dist=[list(zip(*(combine(row) for row in zip(*(d[1][j] for d in data)))) ) for j in range(2)]
 for i,label in enumerate('T E C H E-T C-E H-C C-T H-T'.split()):
  line=[label,obs[i]]
  for cols in dist:
   col=cols[i]
   mean=sum(col)/999
   prob=(1+sum(x>=obs[i] for x in col))/1000
   line.extend([f'{mean:.4f}',f'{obs[i]-mean:+.4f}',f'{prob:.3f}'])
  print(*line)

def check():
 # Enumerate transaction/report words, tracking strictest legal rule.
 def brute(v,i=0,s=0,h=0,rule=0):
  if i==len(v):return rule if s==0 else 4
  x=v[i]
  best=brute(v,i+1,s+x,h+x,rule)
  if s>=x:best=min(best,brute(v,i+1,s-x,h,rule))
  if h>=x:
   need=1 if s==x else 2 if s>x else 3
   best=min(best,brute(v,i+1,s,h,max(rule,need)))
  return best
 count=0
 for n in range(1,7):
  for v in product((1,2,3),repeat=n):
   r=brute(v)
   assert solve(v)==tuple(int(j>=r) for j in range(4)),v
   assert cumulative(v)==(r<4)
   count+=1
 print('exhaustive cross-check passed',count,'vectors')

def main():
 check()
 rngs=[random.Random(s) for s in (110,111)]
 groups={'single':[],'multi':[]}
 print('999 draws each; seeds 110 face and 111 pinned within face')
 print('id group obverse_count reverse_count observed_TECH face_hits_T,E,C,H pinned_face_hits_T,E,C,H pins_1based')
 for p,k,m,vs in records():
  d=trial(m,vs,rngs)
  groups[k].append(d)
  print(p,k,m,len(vs[0])-m,''.join(map(str,d[0])),
        *[','.join(map(str,map(sum,zip(*a)))) for a in d[1]],','.join(map(str,d[2])))
 assert [len(g) for g in groups.values()]==[72,26]
 summary('combined',groups['single']+groups['multi'])
 for k,g in groups.items():summary(k,g)

if __name__=='__main__':main()
