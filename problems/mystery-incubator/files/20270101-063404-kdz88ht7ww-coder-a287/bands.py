"""Usage: python -B check.py PATH_TO_ATF. Manual bands described in findings.md."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import re,sys,itertools
data=Path(sys.argv[1]).read_bytes()
assert sha256(data).hexdigest()=='43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
pool={s[:7].decode():s.decode() for s in re.split(rb'(?m)^&',data)[1:]
      if int(sha256(s[:7]).hexdigest()[:8],16)%100<65 and s[:7] not in (b'P008212',b'P009204')}
assert len(pool)==1016
rows={}
for p,s in pool.items():
    side=''
    for l in map(str.strip,s.splitlines()):
        if l.startswith('@') and not l.startswith('@column'): side=l.split()[0]
        if side not in ('@obverse','@reverse') or not re.match(r'^\d+\.',l):continue
        key=(p,side[1]+l.split('.')[0])
        rows[key]=l
        if re.search(r'\bM265~(l|1|2|f)\b',l):print(*key,l)
X,Y,T='P008992','P008999','P008168'
for k,l in rows.items():
    if k[0] in (X,Y,T):print(*k,l)
# Manual observations from copies. Each list is a run in one writing band.
# o4 of X and o3 of Y continue from the previous band.
bands={X:[[4,5,6],[7,8]],Y:[[3,4,5,6]],T:[[3,4,5],[6,7]]}
def line(p,i):
    return rows[p,'o'+str(i) if isinstance(i,int) else i]
def number(p,i,frame=False,capacity=False):
    weights=dict(N01=60,N39B=12,N30C=2,N30D=1,N24=6,N39C=F(1,2)) if capacity else dict(N01=1,N14=10)
    total=0
    for token in line(p,i).split(',')[-1].split():
        k,n,b=re.fullmatch(r'(\d+)\((N\w+)(@b)?\)[#?]*',token).groups()
        if bool(b)==frame:total+=int(k)*weights[n]
    return total
def leader(p,i):return 'M265~' in line(p,i)
def cost(p,i):
    direct='N39B' in line(p,i)
    rate=4 if leader(p,i) else 1 if direct or 'M036+' in line(p,i) else 9
    if rate==9:assert (p,i)==(Y,9)
    return rate*number(p,i,capacity=direct)
for p,end in [(X,8),(Y,10)]:
    inputs=range(2,end+1)
    locked=sum(number(p,i,True) for i in inputs)
    plain,framed=[number(p,'r1',b,True) for b in (False,True)]
    assert sum(cost(p,i) for i in inputs)+locked==plain+framed
    positive=[i for i in inputs if cost(p,i)>0]
    options=[c for k in range(len(positive)+1) for c in itertools.combinations(positive,k)
             if locked+sum(cost(p,i) for i in c)==framed]
    print(p,'locked, target, extra sets',locked,framed,options)
    for rule in ['band','adjacent','whole adjacent pair','none']:
        take=[]
        for band in bands[p]:
            for j,i in enumerate(band):
                if not leader(p,i):continue
                if rule=='band' and any(number(p,t,True) for t in band):take.append(i)
                if rule.startswith(('adjacent','whole')) and j and number(p,band[j-1],True):
                    take.append(i)
                    if rule.startswith('whole'):take.append(band[j+1])
        print(rule,take,locked+sum(cost(p,i) for i in take),tuple(take) in options)
cap=number(T,'r1',capacity=True)
for keep in [(4,6),(4,),(6,),()]:
    rest=cap-number(T,3)-4*sum(number(T,i) for i in keep)
    print(T,keep,'remaining after o3 and leaders',rest)
    if len(keep)==2:print('common bound', (cap-number(T,3))/sum(number(T,i) for i in keep))
for p,i in [(X,5),(X,7),(Y,5),(T,4),(T,6)]:
    print(p,i,'leader and follower',number(p,i),number(p,i+1))
print('P009355 reverse:',pool['P009355'].split('@reverse')[1].split('@top')[0])
for (p,k),l in rows.items():
    if k.startswith('o') and 'M265' in l:
        prev=rows.get((p,'o'+str(int(k[1:])-1)),'')
        if '@b' in prev or '@b' in l:print('frame proximity',p,prev,l)
print(pool['P009090'])
