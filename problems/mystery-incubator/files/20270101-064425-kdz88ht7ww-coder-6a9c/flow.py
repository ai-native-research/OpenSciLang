"""Run with Python 3 and one ATF path. Integer units of 1/120."""
import sys,re,hashlib
from pathlib import Path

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

def audit(v,n,mode,lock=False):
 # signs indexed by their net effect
 def roles(i):
  if lock and i==n:return (0,)
  return (1,0,-1) if i>=n or mode=='T' else (1,0)
 # Store minimum opening credit for each signed net and an attaining word.
 states={0:(0,'')}
 front={0:1}
 for i,x in enumerate(v):
  nxt={}
  for s,(a,w) in states.items():
   for k in roles(i):
    t=s+k*x
    z=(max(a,x-s if k!=1 else 0),w+'RID'[k])
    if t not in nxt or z<nxt[t]:nxt[t]=z
  states=nxt
  if i<n:
   cnt=Counter()
   for s,c in front.items():
    for k in roles(i):
     if k==1 or s>=x:cnt[s+k*x]+=c
   front=cnt
 back=[(0,'')]
 for i in range(len(v)-1,n-1,-1):
  x=v[i]
  back=[(s-k*x,'RID'[k]+w) for s,w in back for k in roles(i)
        if k==-1 or s>=x]
 wins=[(s,w) for s,w in back if s in front]
 repairs=sorted((2*a+s,a,a+s,w) for s,(a,w) in states.items())
 cost=repairs[0][0]
 assert bool(wins)==(cost==0)
 incoming=min((a for _,a,b,w in repairs if b==0),default=None)
 outgoing=min((b for _,a,b,w in repairs if a==0),default=None)
 best=','.join(f'{a}/{b}:{w[:n]}.{w[n:]}' for c,a,b,w in repairs if c==cost)
 # Independent check with arbitrary opening and closing inventories.
 def paths(a,b):
  pool=Counter({a:1})
  for i,x in enumerate(v[:n]):
   out=Counter()
   for y,c in pool.items():
    for k in roles(i):
     if k==1 or y>=x:out[y+k*x]+=c
   pool=out
  tails=[(b,'')]
  for i in range(len(v)-1,n-1,-1):
   x=v[i]
   tails=[(y-k*x,'RID'[k]+w) for y,w in tails for k in roles(i) if k==-1 or y>=x]
  return {w:pool[y] for y,w in tails if y in pool}
 opt={}
 for c,a,b,w in repairs:
  if c!=cost:break
  words=paths(a,b)
  assert w[n:] in words
  opt.update(words)
 if wins:assert opt=={w:front[y] for y,w in wins}
 masks=''.join(col[0] if len(set(col))==1 else '?' for col in zip(*opt))
 print(mode+('*' if lock else ''),sum(front[s] for s,w in wins),masks,incoming,outgoing,best,
       'turn',sorted(front),'need',sorted(set(s for s,w in back)),'optimal reverse',sorted(opt))
 return bool(wins)
multi=0
hits={'A':[],'T':[]}
full=[]
for p,n,rows in records():
 multi+=1
 groups={}
 for name,t in zip(('S','D','B','C','B#','C#'),tables):
  v=tuple(value(q,t) for _,q in rows)
  if min(v)>0:groups.setdefault(v,[]).append(name)
 if not groups:continue
 full.append(p)
 for v,names in groups.items():
  print(p,','.join(names),v[:n],v[n:])
  for mode in hits:
   if audit(v,n,mode) and p not in hits[mode]:hits[mode].append(p)
   if p=='P009341':audit(v,n,mode,True)
assert multi==167 and len(full)==26
for mode,h in hits.items():print(mode,len(h),h)
assert [len(h) for h in hits.values()]==[12,15]
