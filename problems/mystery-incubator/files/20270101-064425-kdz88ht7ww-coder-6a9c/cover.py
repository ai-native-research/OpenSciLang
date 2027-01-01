"""Exact indexed covers. Selection, fields and tables adapted from the retrospective ledger test."""
import sys, re, hashlib
from pathlib import Path
from itertools import combinations, product
from collections import Counter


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
 olabels=[]
 side=''
 out={'o':[],'r':[]}
 for l in map(str.strip,s.splitlines()):
  if l.startswith('@') and not l.startswith('@column'):side=l.split()[0]
  if side not in ('@obverse','@reverse') or not re.match(r'^\d',l):continue
  n,_,b=l.partition(' ')
  a,c,q=b.partition(',')
  if not c:
   m=re.search(r'(?<!\S)\[?\d+\(N',b)
   if not m:continue
   q=b[m.start():]
  if q.strip() and side=='@obverse':olabels.append(n.rstrip('.'))
  if q.strip():out[side[1]].append(q.strip())
 return out['o'],out['r'],olabels

S=dict(N08A=60,N01=120,N14=1200,N34=7200,N48=72000,N45=432000)
Decimal=dict(N01=120,N14=1200,N23=7200,N51=72000,N51G=72000,N54G=432000)
B=dict(N01=120,N14=1200,N34=7200,N51=14400,N54=144000)
C=dict(N39C=1,N30D=2,N30C=4,N24=12,N39B=24,N01=120,N14=720,N45=7200,N34=21600,N48=216000,N46=1296000)
tables={'S':S,'D':Decimal,'B':B,'C':C,'B#':{z+'B':v for z,v in B.items()},'C#':{z+'@b':v for z,v in C.items() if z not in ('N39C','N48','N46')}}
def parse(q,t):
 parts=[re.fullmatch(r'\[?(\d+)\((N[\w@]+)\)[#?!\]]*',x) for x in q.split()]
 if all(m and m[2] in t for m in parts):return sum(int(m[1])*t[m[2]] for m in parts)

from collections import defaultdict

def subsets(o,target):
    def visit(i,left,mask):
        if not left:
            yield mask
        elif i<len(o) and 0<left<=sum(o[i:]):
            yield from visit(i+1,left,mask)
            yield from visit(i+1,left-o[i],mask|(1<<i))
    return list(visit(0,target,0))

def covers(options,full,used=0,path=()):
    if not options:
        if used==full:
            yield path
        return
    for m in options[0]:
        yield from covers(options[1:],full,used|m,path+(m,))

def test(o,r,labels):
    total=sum(o)
    if sum(r)<total:return 'short'
    if max(r)>total:return 'oversize'
    full=(1<<len(o))-1
    opts=[subsets(o,x) for x in r]
    if not all(opts):return 'no subset r'+str(opts.index([])+1)
    def show(m):
        return ','.join(str(x) for i,x in enumerate(labels) if m>>i&1) or '-'
    stats={}
    # Every surviving vector has two rows. Index the second by its mask.
    if len(opts)==2:
        last=set(opts[1])
        paths=((a,b) for a in opts[0] for b in ([full^a] if sum(r)==total else last)
               if b in last and a|b==full)
    else:
        paths=covers(opts,full)
    for path in paths:
        shared=0
        pairs=set()
        crossing=False
        for i,j in combinations(range(len(path)),2):
            a,b=path[i],path[j]
            if a&b:
                shared|=a&b
                pairs.add((i+1,j+1))
                if a&~b and b&~a:crossing=True
        mode='crossing' if crossing else 'nested' if shared else 'disjoint'
        cost=sum(m.bit_count() for m in path)-len(o)
        d=stats.setdefault(mode,dict(n=0,interval=0,forced=full,possible=0,pairs=pairs.copy(),hist=Counter(),best=10**9))
        d['n']+=1
        if all(m & (m+(m&-m)) == 0 for m in path):
            d['interval']+=1
        assert sum(x for i,x in enumerate(o) if shared>>i&1)==sum(r)-total or len(path)>2
        d['forced']&=shared
        d['possible']|=shared
        d['pairs']&=pairs
        d['hist'][cost]+=1
        if cost<d['best']:d.update(best=cost,witness=path,optimal=shared)
        elif cost==d['best']:d['optimal']&=shared
    # Independent check via three possible destinations for each lot.
    if len(r)==2 and sum(r)>total:
        counts=Counter()
        common=full
        for dest in product((1,2,3),repeat=len(o)):
            if all(sum(x for x,k in zip(o,dest) if k & bit)==y for bit,y in enumerate(r,1)):
                counts[dest.count(3)]+=1
                common &= sum(1<<i for i,k in enumerate(dest) if k==3)
        assert counts==sum((d['hist'] for d in stats.values()),Counter())
        for d in stats.values():
            assert d['forced']==common
    if not stats:return 'no union' 
    out=[]
    for mode,d in stats.items():
        witness=' / '.join(map(show,d['witness']))
        out.append(f"{mode} n={d['n']} intervals={d['interval']} reuse_counts={dict(sorted(d['hist'].items()))} forced={show(d['forced'])} possible={show(d['possible'])} forced_min={show(d['optimal'])} forced_pairs={sorted(d['pairs'])} min_witness={witness}")
    return ' | '.join(out)

multi=0
results=Counter()
for p,s in sorted(D.items()):
    a,b,olabels=rows(s)
    if not a or len(b)<2:continue
    multi+=1
    groups=defaultdict(list)
    for name,t in tables.items():
        v=tuple(parse(q,t) for q in a+b)
        if all(x and x>0 for x in v):groups[v].append(name)
    if not groups:continue
    modes=set()
    for v,names in groups.items():
        o,r=v[:len(a)],v[len(a):]
        result=test(o,r,olabels)
        if ' n=' in result:modes.update(x.split()[0] for x in result.split(' | '))
        print(p,','.join(names),'O',sum(o),'R',r,result)
        if ' n=' in result or result.startswith('no'):
            print('  obverse',list(zip(olabels,o)))
    results['+'.join(sorted(modes)) or 'fail']+=1
assert multi==167 and sum(results.values())==26
print(multi,results)

