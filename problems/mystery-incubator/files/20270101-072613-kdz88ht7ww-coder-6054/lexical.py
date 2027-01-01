"""Exact lexical tests. Extraction and readings adapted from release113/multi.py."""
import sys, re, hashlib
from pathlib import Path
from itertools import permutations
from collections import Counter

def digest(x):
    return hashlib.sha256(x).hexdigest()
EXPECTED = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'

def table(keys, values):
    return dict(zip(('N' + k for k in keys.split()), values))
S = table('08A 01 14 34 48 45', [60, 120, 1200, 7200, 72000, 432000])
# P009371 ATF note: one N54G is 5(N51G), hence 5000 N01 under D.
D = table('01 14 23 51 51G 54G', [120, 1200, 12000, 120000, 120000, 600000])
B = table('01 14 34 51 54', [120, 1200, 7200, 14400, 144000])
C = table('39C 30D 30C 24 39B 01 14 45 34 48 46', [1, 2, 4, 12, 24, 120, 720, 7200, 21600, 216000, 1296000])
tables = [S, D, B, C, {k + 'B': v for k, v in B.items()}, {k + '@b': v for k, v in C.items() if k not in ('N39C', 'N48', 'N46')}]

def value(q, t):
    total = 0
    for token in q.split():
        m = re.fullmatch('\\[?(\\d+)\\((N[\\w@]+)\\)[#?!\\]]*', token)
        if not m or m[2] not in t:
            return 0
        total += int(m[1]) * t[m[2]]
    return total

def records(raw):
    """Replicate ledger109 field extraction and retrospective split."""
    seen = set()
    for block in re.split(b'(?m)^&', raw)[1:]:
        key = block.split()[0]
        if int(digest(key)[:8], 16) % 100 >= 65 or key in [b'P008212', b'P009204']:
            continue
        if key in seen:
            raise ValueError('Duplicate ID')
        seen.add(key)
        rows = {'@obverse': [], '@reverse': []}
        side = None
        for l in block.decode().splitlines():
            l = l.strip()
            if l.startswith('@') and (not l.startswith('@column')):
                side = l.split()[0]
            if side not in rows or not re.match('^\\d', l):
                continue
            body = l.partition(' ')[2]
            a, c, b = body.partition(',')
            if not c:
                match = re.search('(?<!\\S)\\[?\\d+\\(N', body)
                if not match:
                    continue
                a, b = (body[:match.start()], body[match.start():])
            if b.strip():
                rows[side].append((a.strip(), b.strip()))
        o, r = rows.values()
        if o and len(r) >= 1:
            yield (key.decode(), len(o), o + r)
    if len(seen) != 1016:
        raise ValueError('Unexpected split')



raw=Path(sys.argv[1]).read_bytes()
if digest(raw)!=EXPECTED or not __debug__:sys.exit('Check digest and disable optimization')
from collections import defaultdict
from math import gcd,prod
from fractions import Fraction
from math import factorial

def readings(rows):
    d={}
    for name,t in zip('S D B C B# C#'.split(),tables):
        v=tuple(value(q,t) for a,q in rows)
        if min(v)>0:d[name]=v
    return d

O,R,L={},{},{}
groups=defaultdict(list)
for p,n,rows in sorted(records(raw)):
    o,r=readings(rows[:n]),readings(rows[n:])
    if o.keys() & r.keys():
        O[p],R[p]=o,r
        L[p]=([a for a,q in rows[:n]],[a for a,q in rows[n:]])
        groups[tuple(o),tuple(r),len(rows)-n].append(p)
def ties(i,j):
    return sorted(t for t in O[i].keys() & R[j].keys() if sum(O[i][t])==sum(R[j][t]))
E={(i,j) for g in groups.values() for i in g for j in g if ties(i,j)}
A={i for i,j in E if i==j}
assert len(O)==98 and len(A)==36
H={}
for block in re.split(b'(?m)^&',raw)[1:]:
    p=block.split()[0].decode()
    if p not in O:continue
    H[p]=[]
    face=''
    for line in block.decode().splitlines():
        line=line.strip()
        if line.startswith('@') and not line.startswith('@column'):face=line.split()[0]
        if face!='@obverse' or not re.match(r'^\d',line):continue
        body=line.partition(' ')[2]
        a,c,b=body.partition(',')
        if b.strip() or (not c and re.search(r'(?<!\S)\[?\d+\(N',body)):break
        H[p].append(a.strip())

def lexical(lines):
    words=[re.sub(r'[#!?\[\]]','',' '.join(s.split())) for s in lines]
    whole={s for s in words if re.search(r'M\d',s) and not re.search(r'[xX.]',s)}
    def known(t):
        return re.fullmatch(r'M\d+[\w~@]*|\|[^xX. ]*M\d[^xX. ]*\|',t)
    signs={t for s in words for t in s.split() if known(t)}
    ends={s.split()[-1] for s in words if s.split() and known(s.split()[-1])}
    return whole,signs,ends
names='header_exact header_sign line_exact line_end line_sign shared_types all_reverse_signs readable'.split()
def features(i,j):
    h,u,_=lexical(H[i])
    a,b,c=lexical(L[i][0])
    d,e,f=lexical(L[j][1])
    return tuple(map(int,[bool(h&d),bool(u&e),bool(a&d),bool(c&f),bool(b&e),
                          len(b&e),bool(e) and e<=b,bool(b and e)]))
allties={(i,j) for i in O for j in R if ties(i,j)}
F={k:features(*k) for k in allties}
own={(i,i) for i in A}
assert len(E)==72 and sum(len(L[i][1])==1 for i in A)==31
print('SHA256',EXPECTED,'records',len(O),'groups',len(groups))
print(*names)
for title,edges in [('actual',own),('matched false',E-own),('all false ignoring strata',allties-own),
                    ('matched false both equal', (E-own)&{(i,j) for i in A for j in A})]:
    print(title,len(edges),*map(sum,zip(*(F[k] for k in sorted(edges)))))
print('matched ties: O R tables scores')
for i,j in sorted(E):print(i,j,','.join(ties(i,j)),*F[i,j])
print('header / obverse labels / reverse labels')
for i in sorted({x for k in E for x in k}):print(i,H[i],*L[i])

from functools import cache
def restricted(rows,cols):
    if not rows:
        yield ()
        return
    i=rows[0]
    for j in sorted(cols):
        if (i,j) in E:
            for rest in restricted(rows[1:],cols-{j}):yield ((i,j),)+rest
assign=list(restricted(sorted(A),A))
movable=sorted({i for a in assign for i,j in a if i!=j})
print('fixed faces assignments',len(assign),'movable',len(movable),*movable)

# For each matched group, process one row at a time. A marked equality
# edge contributes z*x^score - 1 above the unrestricted cell weight 1.
# Keep used columns only until their last incident row.
def prepare(g):
    choices={i:{j for j in g if (i,j) in E} for i in g}
    rows=sorted((i for i in g if choices[i]),key=lambda i:sorted(choices[i]))
    live=[set().union(*(choices[i] for i in rows[t:])) for t in range(len(rows)+1)]
    @cache
    def maximum(t,used):
        if t==len(rows):return 0
        return max(int(j is not None)+maximum(t+1,frozenset((used|{j})&live[t+1]))
                   for j in (choices[rows[t]]-used)|{None})
    return rows,choices,live,maximum
boards=[(g,*prepare(g)) for g in groups.values()]
ceiling=sum(m(0,frozenset()) for g,r,c,l,m in boards)
print('maximum equal count',ceiling)
def local(board,k,mask):
    g,rows,choices,live,m=board
    floor=m(0,frozenset())-(ceiling-len(A))
    # mask fixes which obverses succeed. For success rows the baseline
    # is zero, for failure rows cancel every equality cell.
    dp={(frozenset(),0,0,0):1}
    for t,i in enumerate(rows):
        out=defaultdict(int)
        for (used,n,h,s),w in dp.items():
            if not w:continue
            free=frozenset(used&live[t+1])
            if (not mask or i not in A) and h+m(t+1,free)>=floor:
                out[free,n,h,s]+=w
            for j in sorted(choices[i]-used):
                u=frozenset((used|{j})&live[t+1])
                need=floor-h-m(t+1,u)
                if need<=0 and (not mask or i not in A):out[u,n+1,h,s]-=w
                if need<=1 and (not mask or i in A):out[u,n+1,h+1,s+F[i,j][k]]+=w
        dp=out
    dist=Counter()
    for (_,n,h,s),w in dp.items():dist[h,s]+=w*factorial(len(g)-n)
    assert min(dist.values())>=0
    return +dist
def combined(k,mask):
    d={(0,0):1}
    for board in boards:
        q=local(board,k,mask)
        out=Counter()
        for (a,b),w in d.items():
            for (h,s),v in q.items():
                if a+h<=len(A):out[a+h,b+s]+=w*v
        d=out
    return Counter({s:w for (h,s),w in d.items() if h==len(A)})
for mode in ['fixed_faces','fixed_obverse_status','fixed_count']:
    print(mode,'observed mean upper_p minimum_p attainable_alpha05 frequencies')
    N=None
    for k,name in enumerate(names):
        obs=sum(F[x][k] for x in own)
        d=(Counter(sum(F[x][k] for x in a) for a in assign) if mode=='fixed_faces'
           else combined(k,mode=='fixed_obverse_status'))
        n=sum(d.values())
        assert d[obs]>0 and N in (None,n)
        if N is None:print('assignments',n)
        N=n
        tail={s:sum(w for t,w in d.items() if t>=s) for s in d}
        print(name,obs,'%.6f %.9g %.9g %.9g'%(sum(t*w for t,w in d.items())/n,
              tail[obs]/n,d[max(d)]/n,max([0]+[w for w in tail.values() if 20*w<=n])/n),
              ' '.join(f'{t}:{d[t]}' for t in sorted(d)))

# Exact sensitivity under a specified partial-linkage alternative.
from itertools import combinations
from math import comb
assert len(assign)==96 and len(movable)==11
scores=[sum(F[x][4] for x in a) for a in assign]
winners=[a for a,s in zip(assign,scores) if s==max(scores)]
print('maximum sign overlap assignments, changes from identity')
for a in winners:print([(i,j) for i,j in a if i!=j])
assert len(winners)==2 and 20*sum(s>=max(scores)-1 for s in scores)>len(scores)
print('power at .05 for line_sign when m uniformly selected movable rows are pinned to originals')
fixed=[{i for i,j in a if i==j} for a in assign]
for m in range(len(movable)+1):
    power=Fraction()
    for subset in combinations(movable,m):
        eligible=[s for s,f in zip(scores,fixed) if f.issuperset(subset)]
        power+=Fraction(eligible.count(max(scores)),len(eligible))
    power/=comb(len(movable),m)
    print(m,power,round(float(power),6))
print('Additional unstratified false ties: O R tables scores')
for i,j in sorted(allties-E):print(i,j,','.join(ties(i,j)),*F[i,j])
