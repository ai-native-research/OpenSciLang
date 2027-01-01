"""python -B past.py INPUT.atf"""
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

rules='abcdef'
focus={'P008839','P009196','P009381','P009526','P009341'}

def solve(v,r,lock=-1,role='',extra=None):
 if 2*max(v)>sum(v):return None
 n=len(v)
 suffix=[sum(v[i:]) for i in range(n+1)]
 mask=(1<<(max(v)+1))-1
 @cache
 def possible(i,s):
  # Upper bound: total additions so far cannot exceed prefix less withdrawals.
  if s>suffix[i]:return False
  if i==n:return s==0
  x=v[i]
  allow=role if i==lock else (extra or {}).get(i,'IDR')
  return (('I' in allow and possible(i+1,s+x)) or
          ('D' in allow and s>=x and possible(i+1,s-x)) or
          ('R' in allow and 2*x<=suffix[0]-suffix[i]+s and possible(i+1,s)))
 @cache
 def go(i,s,h):
  if not possible(i,s):return None
  if i==n:return ''
  x=v[i]
  allow=role if i==lock else (extra or {}).get(i,'IDR')
  for k in allow:
   t=s
   u=h
   if k=='I':
    t+=x
    if r in 'ce':u+=x
    if r=='d':u|=(h<<x)&mask
   elif k=='D':
    if s<x:continue
    t-=x
   elif not (s==x if r=='a' else (h>>x)&1 if r in 'bd' else
             x in (h,h-s) if r=='c' else x<=h if r=='e' else x<=s):continue
   if r=='b' and t<=max(v):u|=1<<t
   w=go(i+1,t,u)
   if w is not None:return k+w
  return None
 ans=go(0,0,int(r=='d'))
 go.cache_clear()
 possible.cache_clear()
 return ans

def check(v,m,r,w):
 # Independently replay with explicit subset certificates.
 inc=out=0
 stocks=[0]
 sums={0:()}
 notes=[]
 def name(i):return 'o'+str(i+1) if i<m else 'r'+str(i-m+1)
 assert len(w)==len(v)
 for i,(k,x) in enumerate(zip(w,v)):
  if k=='I':
   inc+=x
   if r=='d':
    for y,z in list(sums.items()):
     if y+x<=max(v):sums.setdefault(y+x,z+(name(i),))
  elif k=='D':out+=x
  else:
   assert k=='R'
   if r=='a':assert x==stocks[-1]
   if r=='b':assert x in stocks
   if r=='c':assert x==inc or x==out
   if r=='d':assert x in sums
   if r=='e':assert x<=inc
   if r=='f':assert x<=stocks[-1]
   ref={'b':str(stocks.index(x)) if x in stocks else '',
        'c':'I' if x==inc else 'D','d':'+'.join(sums.get(x,()))}.get(r,'')
   notes.append(f'{name(i)}={x}@stock{inc-out}/I{inc}/D{out}'+(' ref='+ref if ref else ''))
  assert inc>=out
  stocks.append(inc-out)
 assert inc==out
 return w[:m]+'/'+w[m:]+' '+' '.join(notes)

def brute(v):
 # Independent forward traversal, no endpoint pruning, one mask of valid rules.
 hits=set()
 def visit(i,A,W,seen,subs,valid):
  if i==len(v):
   if A==W:hits.update(valid)
   return
  x=v[i]
  visit(i+1,A+x,W,seen|{A+x-W},subs|{z+x for z in subs},valid)
  if x<=A-W:visit(i+1,A,W+x,seen|{A-W-x},subs,valid)
  ok=valid & {k for k,y in zip(rules,(x==A-W,x in seen,x in (A,W),x in subs,x<=A,x<=A-W)) if y}
  if ok:visit(i+1,A,W,seen,subs,ok)
 visit(0,0,0,{0},{0},set(rules))
 return hits
tested=total=0
groups={'single':set(),'multi':set()}
wins={r:set() for r in rules}
for p,k,m,vs in records():
 groups[k].add(p)
 a,b,_=rows(D[p])
 for v in vs:
  total+=1
  labels=[]
  local=set()
  for l,t in tables.items():
   raw=tuple(parse(q,t) for q in a+b)
   if all(raw) and tuple(x//gcd(*raw) for x in raw)==v:labels.append(l+'*'+str(gcd(*raw)))
  print(p,k,','.join(labels),v[:m],v[m:])
  for r in rules:
   w=solve(v,r)
   if w:wins[r].add(p);local.add(r)
   print(r,check(v,m,r,w) if w else '-')
   if p in focus and w:
    for j in ([0,3,5] if p=='P009341' else [0,1]):
     opts=''
     for role in 'IDR':
      alt=solve(v,r,m+j,role)
      if alt:
       opts+=role
       detail=check(v,m,r,alt)
       if role!=w[m+j]:print('  alt',r,j+1,role,detail)
     print('  possible',r,'r'+str(j+1),opts)
    if p=='P009341' and r in 'de':
     for x in 'DR':
      for y in 'DR':
       alt=solve(v,r,m,'R',{m+3:x,m+5:y})
       print('  joint',r,'r1/r4/r6','R'+x+y,check(v,m,r,alt) if alt else '-')
  if len(v)<=10:
   assert brute(v)==local
   tested+=1
print('brute verified vectors',tested,'of',total)
assert list(map(len,groups.values()))==[72,26]
assert wins['a']<=wins['b']<=wins['e'] and wins['a']<=wins['f']<=wins['e']
assert wins['d']<=wins['e'] and wins['c']<=wins['e']
groups['all']=groups['single']|groups['multi']
for k,g in groups.items():
 print(k,len(g))
 for r in rules:
  ids=g&wins[r]
  print(r,len(ids),*sorted(ids))
 print('patterns')
 for pat in sorted({''.join(r for r in rules if p in wins[r]) for p in g}):
  ids=sorted(p for p in g if ''.join(r for r in rules if p in wins[r])==pat)
  print(pat or '-',len(ids),*ids)
assert len(wins['f'])==51 and len(wins['f']&groups['multi'])==15
