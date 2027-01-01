"""Run with Python 3 and one ATF path. Integer units of 1/120."""
import sys,re,hashlib,itertools
from pathlib import Path
from functools import lru_cache
from collections import Counter
raw=Path(sys.argv[1]).read_bytes()
digest=lambda x:hashlib.sha256(x).hexdigest()
assert digest(raw)=='43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
def table(keys,values):return dict(zip(('N'+k for k in keys.split()),values))
S=table('08A 01 14 34 48 45',[60,120,1200,7200,72000,432000])
D=table('01 14 23 51 51G 54G',[120,1200,7200,72000,72000,432000])
B=table('01 14 34 51 54',[120,1200,7200,14400,144000])
C=table('39C 30D 30C 24 39B 01 14 45 34 48 46',[1,2,4,12,24,120,720,7200,21600,216000,1296000])
tables=[S,D,B,C,{k+'B':v for k,v in B.items()},{k+'@b':v for k,v in C.items() if k not in ('N39C','N48','N46')}]
def value(q,t):
 total=0
 for token in q.split():
  m=re.fullmatch(r'\[?(\d+)\((N[\w@]+)\)[#?!\]]*',token)
  if not m or m[2] not in t:return 0
  total+=int(m[1])*t[m[2]]
 return total
def records():
 seen=set()
 for block in re.split(b'(?m)^&',raw)[1:]:
  key=block.split()[0]
  if int(digest(key)[:8],16)%100>=65 or key in [b'P008212',b'P009204']:continue
  assert key not in seen
  seen.add(key)
  rows={'@obverse':[],'@reverse':[]}
  side=None
  for l in block.decode().splitlines():
   l=l.strip()
   if l.startswith('@') and not l.startswith('@column'):side=l.split()[0]
   if side not in rows or not re.match(r'^\d',l):continue
   body=l.partition(' ')[2]
   a,c,b=body.partition(',')
   if not c:
    match=re.search(r'(?<!\S)\[?\d+\(N',body)
    if not match:continue
    a,b=body[:match.start()],body[match.start():]
   if b.strip():rows[side].append((a.strip(),b.strip()))
  o,r=rows.values()
  if o and len(r)>1:yield key.decode(),len(o),o+r
 assert len(seen)==1016
# Enumerate operation words by mass first. A merge changes no mass.
def candidates(v,n):
 def visit(i,mass,w):
  if mass>sum(v[max(n,i):]):return
  if i==len(v):
   yield w
   return
  x=v[i]
  yield from visit(i+1,mass+x,w+'I')
  if mass>=x:
   yield from visit(i+1,mass,w+'M')
   if i>=n:yield from visit(i+1,mass-x,w+'D')
 yield from visit(0,0,'')
# Generate bounded multiplicities, not subsets of indexed items.
@lru_cache(None)
def remove(pool,x):
 states={(0,())}
 for y,num in Counter(pool).items():
  states={(s+k*y,rest+(y,)*(num-k)) for s,rest in states for k in range(min(num,(x-s)//y)+1)}
 return tuple(rest for s,rest in states if s==x)
def works(v,w):
 pools={()}
 for x,c in zip(v,w):
  if c=='I':pools={tuple(sorted(p+(x,))) for p in pools}
  elif c=='D':pools={q for p in pools for q in remove(p,x)}
  else:pools={tuple(sorted(q+(x,))) for p in pools for q in remove(p,x) if len(q)+2<=len(p)}
  if not pools:return False
 return () in pools
def main():
 counts=Counter()
 for id,n,rows in records():
  counts['multi']+=1
  vals={tuple(value(q,t) for _,q in rows) for t in tables}
  vals={v for v in vals if min(v)>0}
  if not vals:continue
  counts['full']+=1
  plain=all(not re.search(r'[?!#\[\]]',q) for _,q in rows)
  counts['plain']+=plain
  allwords=set()
  for v in sorted(vals):
   words=[w for w in candidates(v,n) if works(v,w)]
   if words:
    print(id,n,v,words,flush=True)
    allwords.update(words)
    if id in ('P008839','P009341','P009524'):
     for w in words:indexed(v,n,rows,w)
     orders(v,n)
  counts['hit']+=bool(allwords)
  counts['plain hit']+=plain and bool(allwords)
  counts['no M']+=any('M' not in w for w in allwords)
  counts['ordinary']+=('I'*n+'D'*(len(rows)-n)) in allwords
 print(counts)
def indexed(v,n,rows,w):
 labels=[set(re.findall(r'M\d+',a)) for a,b in rows]
 def choices(p,x):
  if x==0:
   yield ()
   return
  for k,i in enumerate(p):
   if v[i]<=x:
    for q in choices(p[k+1:],x-v[i]):yield (i,)+q
 @lru_cache(None)
 def viable(i,p):
  if i==len(v):return not p
  if w[i]=='I':return viable(i+1,p+(i,))
  ok=False
  for q in choices(p,v[i]):
   if w[i]=='M' and len(q)<2:continue
   rest=tuple(j for j in p if j not in q)
   if viable(i+1,rest+((i,) if w[i]=='M' else ())):
    ok=True
    if w[i]=='M' or (n==16 and len(w)==22 and i==18):
     stats.setdefault(i,set()).add((q,p[-len(q):]==q))
     if p.index(q[-1])-p.index(q[0])+1==len(q):blocks.add(i)
  return ok
 stats={}
 blocks=set()
 assert viable(0,())
 for i,items in sorted(stats.items()):
  sets={q for q,_ in items}
  print(' field',i+1,'sources',len(sets),'block',i in blocks,'live suffix',any(b for q,b in items),
        'common',sorted(j+1 for j in set.intersection(*map(set,sets))),
        'all share',sum(all(labels[j]&labels[i] for j in q) for q in sets),
        'any share',sum(any(labels[j]&labels[i] for j in q) for q in sets),
        'union',sorted(j+1 for j in set.union(*map(set,sets))),flush=True)
 viable.cache_clear()

def orders(v,n):
 # All reachable obverse multisets, then memoize reverse prefixes.
 pools={()}
 for x in v[:n]:
  pools={tuple(sorted(q+(x,))) for p in pools for q in (p,)+remove(p,x) if q==p or len(q)+2<=len(p)}
 @lru_cache(None)
 def reach(seq):
  if not seq:return pools
  x=seq[-1]
  cap=sum(v[n:])-sum(seq)
  out=set()
  for p in reach(seq[:-1]):
   mass=sum(p)
   if mass+x<=cap:out.add(tuple(sorted(p+(x,))))
   if mass-x>cap:continue
   for q in remove(p,x):
    out.add(q)
    if mass<=cap and len(q)+2<=len(p):out.add(tuple(sorted(q+(x,))))
  return out
 perms=set(itertools.permutations(v[n:]))
 print('orders',sum(() in reach(s) for s in perms),len(perms),flush=True)
 reach.cache_clear()

if __name__=='__main__':main()


