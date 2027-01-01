"""Exact lexical tests. Extraction and readings adapted from release113/multi.py."""
import sys, re, hashlib
from pathlib import Path
from itertools import combinations, product
from collections import Counter

def digest(x):
    return hashlib.sha256(x).hexdigest()
EXPECTED = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'

def table(keys, values):
    return dict(zip(('N' + k for k in keys.split()), values))
S = table('08A 01 14 34 48 45', [60, 120, 1200, 7200, 72000, 432000])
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
from math import comb,prod
from fractions import Fraction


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
assert len(O)==98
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

assert b'#Note one N54G is 5(N51G)' in raw.split(b'&P009371 ')[1].split(b'&')[0]
assert D['N54G']==5*D['N51G']==5000*120
assert len(A)==36 and len(E)==72
print('SHA256',EXPECTED,'D',D)
print('records',len(O),'equal',len(A),'unequal',len(O)-len(A),'groups',len(groups))
for p in sorted(A):
    if ties(p,p)==['D']:
        print('D alone',p,sum(O[p]['D'])//120,sum(R[p]['D'])//120)

mark=re.compile(r'[#!?\[\]]')
clean={p for p,n,rows in records(raw) if p in O and not any(mark.search(q) for a,q in rows)}

def unmarked(lines):
    # Preserve label114 recognition but reject marked tokens before normalization.
    return lexical([t for s in lines for t in s.split() if not mark.search(t)])[1]

def signs(i,side,strict):
    lines=L[i][side]
    return unmarked(lines) if strict else lexical(lines)[1]

def score(i,j,strict):
    b,e=signs(i,0,strict),signs(j,1,strict)
    return int(bool(b&e)),int(bool(b and e))

def report(dist,obs):
    n=sum(dist.values())
    tail=sum(w for t,w in dist.items() if t>=obs)
    assert dist[obs]>0
    print('hits',obs,'mean',round(sum(t*w for t,w in dist.items())/n,7),
          'upper',tail,'/',n,'p',format(tail/n,'.10g'))
    print('frequencies',' '.join(f'{t}:{w}' for t,w in sorted(dist.items())))

def contrast(pool,strict,readable):
    # Conditional on stratum margins every equal subset of size k has
    # the same weight. Count by number of hits, then convolve.
    hit={p:score(p,p,strict)[0] for p in sorted(pool) if not readable or score(p,p,strict)[1]}
    dist=Counter({0:1})
    total=1
    for key,g in groups.items():
        ids=set(g)&hit.keys()
        n,k,h=len(ids),len(ids&A),sum(hit[p] for p in ids)
        local={x:comb(h,x)*comb(n-h,k-x) for x in range(max(0,k+h-n),min(k,h)+1)}
        if n<=10:
            assert local==Counter(sum(hit[p] for p in subset) for subset in combinations(ids,k))
        total*=comb(n,k)
        out=Counter()
        for t,w in dist.items():
            for x,v in local.items():out[t+x]+=w*v
        dist=out
    assert sum(dist.values())==total
    a,b=hit.keys()&A,hit.keys()-A
    x,y=sum(hit[p] for p in a),sum(hit[p] for p in b)
    print('readable' if readable else 'overall',f'equal {x}/{len(a)} unequal {y}/{len(b)}',
          'difference',round(x/len(a)-y/len(b),7))
    report(dist,x)

print('ID equality tables nominal hit/readable unmarked hit/readable clean_numbers shared nominal / unmarked')
for p in O:
    assert score(p,p,False)==features(p,p)[4::3]
    print(p,','.join(ties(p,p)) or 'unequal',*score(p,p,False),*score(p,p,True),int(p in clean),
          *[','.join(sorted(signs(p,0,s)&signs(p,1,s))) or '-' for s in (False,True)])
for title,pool,s in [('nominal',set(O),False),('unmarked signs',set(O),True),
                     ('unmarked signs and numerals',clean,True)]:
    print(title)
    for readable in (True,False):contrast(pool,s,readable)

def match(rows,cols):
    if not rows:
        assert not cols
        yield ()
        return
    i=rows[0]
    for j in sorted(cols):
        if (i,j) in E:
            for suffix in match(rows[1:],cols-{j}):
                yield ((i,j),)+suffix

parts=[]
for key,g in groups.items():
    ids=A.intersection(g)
    choices=list(match(sorted(ids),ids))
    if len(choices)>1:print('exchange group',key,len(choices))
    parts.append(choices)
assign=[tuple(sorted(sum(blocks,()))) for blocks in product(*parts)]
own=tuple((p,p) for p in sorted(A))
assert own in assign and len(assign)==len(set(assign))==96
movable=sorted({i for a in assign for i,j in a if i!=j})
assert len(movable)==11
print('strict exchanges',len(assign),'movable',*movable)
F={(i,j):features(i,j)+score(i,j,True) for i,j in E}
print('exchange index nominal unmarked changes O->R')
for idx,a in enumerate(assign,1):
    assert set(dict(a))=={j for i,j in a}==A and set(a)<=E
    print(idx,*(sum(F[e][k] for e in a) for k in [4,8]),*(i+'->'+j for i,j in a if i!=j))
for k,name in enumerate(names+['unmarked_line_sign','unmarked_readable']):
    print(name)
    report(Counter(sum(F[e][k] for e in a) for a in assign),sum(F[e][k] for e in own))
