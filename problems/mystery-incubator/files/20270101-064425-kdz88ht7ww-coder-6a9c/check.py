"""Pinned the retrospective ledger test selection/parser/tables. Run python check.py PATH_TO_ATF."""
import sys, re, hashlib
from pathlib import Path
from itertools import product
from collections import Counter
from fractions import Fraction
from math import gcd

sha=lambda b:hashlib.sha256(b).hexdigest()
blob=Path(sys.argv[1]).read_bytes()
assert sha(blob)=='43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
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


def enumerate_splits(o,r):
    O,R=sum(o),sum(r)
    gap=R-O
    g=gcd(*o,*r)
    grid=range(gap,O+1,g)
    assert r[0] in grid
    # Private left, shared, private right. Each indexed assignment counts once.
    counts,intervals=Counter(),Counter()
    hist=Counter()
    for z in product(range(3),repeat=len(o)):
        shared=[i for i,k in enumerate(z) if k==1]
        if sum(o[i] for i in shared)!=gap or 0 not in z or 2 not in z:
            continue
        x=gap+sum(a for a,k in zip(o,z) if k==0)
        counts[x]+=1
        if x==r[0]:
            hist[tuple(i+1 for i in shared)]+=1
        if tuple(sorted(z)) in (z,z[::-1]):
            intervals[x]+=1
    # Independent support check by disjoint omitted subsets.
    omissions={(0,0)}
    prefix={0}
    for a in o:
        omissions=omissions | {(u+a,v) for u,v in omissions} | {(u,v+a) for u,v in omissions}
        prefix.add(max(prefix)+a)
    assert set(counts)=={O-u for u,v in omissions if u and v and u+v==2*O-R}
    assert set(intervals)=={x for x in grid if gap<x<O and
                            ((x in prefix and x-gap in prefix) or
                             (R-x in prefix and O-x in prefix))}
    assert set(counts)<=set(grid)
    print('lots',o,'r',r,'O R gcd',O,R,g,'observed shared positions',dict(hist))
    for x in grid:
        print(x,R-x,counts[x],intervals[x],'*' if x==r[0] else '')
    print('summary',len(grid),len(counts),len(intervals),counts[r[0]],intervals[r[0]])
    return len(grid),counts,intervals,r[0]

multi=full=two=vectors=0
cases={}
for p,s in sorted(D.items()):
    a,b,_=rows(s)
    if not a or len(b)<2:continue
    multi+=1
    groups={}
    for name,t in tables.items():
        v=tuple(parse(q,t) for q in a+b)
        if all(x and x>0 for x in v):groups.setdefault(v,[]).append(name)
    if not groups:continue
    full+=1
    vectors+=len(groups)
    if len(b)!=2:continue
    two+=1
    for v,names in groups.items():
        o,r=v[:-2],v[-2:]
        if max(r)<=sum(o)<sum(r):
            assert p not in cases
            print(p,names,'flag',any(re.search(r'[?!#\[\]]',q) for q in a+b))
            print('r1 r2 crossings intervals observed')
            cases[p]=enumerate_splits(o,r)
print('multi full vectors two eligible',multi,full,vectors,two,len(cases))
assert (multi,full,vectors)==(167,26,35)
for mode in ('inclusive','strict','given crossing'):
    for category in ('crossing','interval'):
        dist=[Fraction(1)]
        actual=0
        for n,c,i,x in cases.values():
            assert x in c
            hits=c if category=='crossing' else i
            actual+=int(x in hits)
            prob=Fraction(len(hits),{'inclusive':n,'strict':n-2,'given crossing':len(c)}[mode])
            dist=[a*(1-prob)+b*prob for a,b in zip(dist+[0],[0]+dist)]
        assert sum(dist)==1
        print(mode,category,'observed',actual,'expected',sum(k*p for k,p in enumerate(dist)),
              'upper tail',sum(dist[actual:]))
