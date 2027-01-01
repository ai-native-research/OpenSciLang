"""Exact scalar stock audit. Field parser and tables from the retrospective ledger test."""
import sys, re, hashlib
from pathlib import Path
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
from math import gcd
from functools import lru_cache
assert sha(blob)=='43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
def test(v,k,m,lock):
 g=gcd(*v)
 a=[x//g for x in v]
 n=len(a)
 # Forward weighted paths and an independent packed Boolean reachability test.
 f=[Counter({0:1})]
 offset=sum(a) if not m else 0
 bits=1<<offset
 reach=[bits]
 for i,x in enumerate(a):
  t=Counter()
  for s,c in f[-1].items():
   if i!=lock:
    t[s+x]+=c
    if not m or s>=x:t[s-x]+=c
   if m<2 or s>=x:t[s]+=c
  f.append(t)
  memo=bits if m<2 else (bits>>x)<<x
  bits=memo if i==lock else memo|(bits<<x)|(bits>>x)
  reach.append(bits)
 trivial=int(m<2)
 count=f[-1][0]-trivial
 # Independent reverse generating function. Each coefficient < 4**n.
 width=2*n
 packed=1<<(width*offset)
 for i in reversed(range(n)):
  shift=a[i]*width
  keep=packed if m<2 else (packed>>shift)<<shift
  packed=keep if i==lock else keep+(packed<<shift)+(packed>>shift)
 assert (packed>>(width*offset))% (1<<width)==count+trivial
 if not count and m==2:
  minimum=((packed & -packed).bit_length()-1)//width*g
  assert minimum>0
 # Reverse recursion from final stock, pruning by total preceding mass.
 cap=[sum(a[:i]) for i in range(n+1)]
 @lru_cache(None)
 def back(i,s):
  if abs(s)>cap[i] or (m and s<0):return 0
  if not i:return int(s==0)
  x=a[i-1]
  z=back(i-1,s) if m!=2 or s>=x else 0
  return z if i-1==lock else z+back(i-1,s-x)+back(i-1,s+x)
 assert back(n,0)==count+trivial
 back.cache_clear()
 # Reverse bitsets and suffix counts. Exclude all-memo also from role support.
 b={0:1}
 bits=1<<offset
 roles=[]
 for i in reversed(range(n)):
  x=a[i]
  prev=Counter()
  frequencies=[0]*3
  for s,c in b.items():
   for j,y in enumerate((s-x,s+x,s)):
    if (i==lock and j!=2) or (m and y<0) or (j==2 and m==2 and y<x):continue
    prev[y]+=c
    frequencies[j]+=c*f[i][y]
  frequencies[2]-=trivial
  assert sum(frequencies)==count
  masks=[bits>>x,bits<<x,bits if m<2 else (bits>>x)<<x]
  if i==lock:masks[:2]=[0,0]
  for j,mask in enumerate(masks):
   # A zero-stock memo can belong to a nontrivial path even at stock 0.
   overlap=reach[i]&mask
   if j==2 and trivial and overlap==1<<offset:
    assert bool(frequencies[j])==(f[i][0]*b.get(0,0)>1)
   else:assert bool(overlap)==bool(frequencies[j])
  roles.append(''.join(r for r,c in zip('IOM',frequencies) if c))
  bits=masks[0]|masks[1]|masks[2]
  b=prev
 if not count:
  assert m==2 and min(b)*g==minimum
  return 0,f'minimum opening stock {minimum}'
 s=0
 w=''
 for i in reversed(range(n)):
  x=a[i]
  for r,y in zip('IOM',(s-x,s+x,s)):
   if i==lock and r!='M' or r=='M' and m==2 and s<x:continue
   if f[i][y]>int(trivial and r=='M' and not w.strip('M')):
    w=r+w;s=y;break
  else:raise AssertionError
 assert s==0 and 'I' in w
 roles=roles[::-1]
 return count,' '.join(roles[:k])+' / '+' '.join(roles[k:])+'  eg '+w[:k]+'/'+w[k:]
wins=[set() for _ in range(3)]
totals=[0]*3
multi=full=0
for p,s in sorted(D.items()):
 o,r,_=rows(s)
 if not o or len(r)<2:continue
 multi+=1
 groups={}
 for key,t in tables.items():
  v=tuple(parse(q,t) for q in o+r)
  if all(v):groups.setdefault(v,[]).append(key)
 full+=bool(groups)
 for v,names in groups.items():
  for lock in ([-1,len(o)] if p=='P009341' else [-1]):
   print(p,','.join(names),'free' if lock<0 else 'r1=M',*v[:len(o)],'/',*v[len(o):])
   for m in range(3):
    c,info=test(v,len(o),m,lock)
    print('ZPF'[m],c,info)
    if c and lock<0:wins[m].add(p);totals[m]+=1
assert (multi,full)==(167,26)
print('tablets',list(map(len,wins)),'vectors',totals)
