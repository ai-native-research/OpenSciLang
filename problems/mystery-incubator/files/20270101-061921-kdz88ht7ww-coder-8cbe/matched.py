"""Run python matched.py [path to spill.csv] after spill.py.
The 8! reference randomizes rectos freely. Cycle swaps restrict each
verso to its current opening or physical sheet partner, keeping bijectivity.
"""
import csv,sys
from itertools import permutations,product
from math import fsum

source=sys.argv[1] if len(sys.argv)>1 else 'spill.csv'
with open(source,newline='') as f:
 rows=list(csv.DictReader(f))
left=[i for i in range(75,84) if i!=79]
current={i:i+1 for i in left}
physical={i:159-i for i in left}
assert set(current.values())==set(physical.values())==set(range(76,85))-{80}
inv={j:i for i,j in current.items()}
cycles=[]
seen=set()
for i in left:
 if i in seen:continue
 c=[]
 while i not in seen:
  seen.add(i)
  c.append(i)
  i=inv[physical[i]]
 assert i==c[0]
 cycles.append(c)
print('Verso cycles:',cycles)
with open('matched.csv','w',newline='') as f,open('contributions.csv','w',newline='') as g,open('swaps.csv','w',newline='') as h:
 w,v,u=map(csv.writer,(f,g,h))
 w.writerow(['t','x','current','physical','delta','mean','current_ge','physical_ge','n','cycle_ge','cycle_abs_ge','cycle_n'])
 v.writerow(['t','x','cycle_versos','verso','current_recto','physical_recto','current_sum','physical_sum','delta'])
 u.writerow(['t','x','cycles_switched_to_physical','sum','complement_sum','delta'])
 for t,x in product([1,20],[0,60]):
  m={(int(r['left'][:-1]),int(r['right'][:-1])):float(r['sum']) for r in rows if r['threshold']==str(t) and int(r['start'])==x}
  for c in cycles:
   for i in c:
    a,b=m[i,current[i]],m[i,physical[i]]
    v.writerow([t,x,'+'.join(map(str,c)),i,current[i],physical[i],a,b,a-b])
  def score(p):return fsum(m[i,j] for i,j in zip(left,p))
  a,b=score(current.values()),score(physical.values())
  null=[score(p) for p in permutations(current.values())]
  swaps=[]
  for flags in product((0,1),repeat=len(cycles)):
   flip={i for c,flag in zip(cycles,flags) if flag for i in c}
   d,e=[score([physical[i] if ((i in flip)==s) else current[i] for i in left]) for s in (True,False)]
   u.writerow([t,x,'+'.join(str(i+1) for i,z in enumerate(flags) if z) or '-',d,e,d-e])
   swaps.append(d-e)
  def ge(xs,y):return sum(z>=y-1e-12 for z in xs)
  row=[t,x,a,b,a-b,fsum(null)/len(null),ge(null,a),ge(null,b),len(null),ge(swaps,a-b),ge(map(abs,swaps),abs(a-b)),len(swaps)]
  print(*row)
  w.writerow(row)
