"""python -B conditional.py ../starter_data/proto_elamite.atf
Field parser and tables copied from release112/delay.py.
"""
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
D = table('01 14 23 51 51G 54G', [120, 1200, 7200, 72000, 72000, 432000])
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




from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import factorial, prod

def read_face(rows):
    out = {}
    for name, t in zip('S D B C B# C#'.split(), tables):
        amounts = tuple(value(q,t) for _,q in rows)
        if min(amounts)>0:
            out[name] = amounts
    return out

@cache
def profile(xs, lag, y):
    # Keep actual balances after the last lag+1 prefixes. Use reverse
    # only as a bound. A final D needs exactly x, a final R
    # needs zero and a remembered balance >= x. A final I cannot close.
    states = {(0,)}
    left=sum(xs)+y
    for x in xs:
        left-=x
        nxt = set()
        for history in states:
            b = history[-1]
            prefix = history[1:] if len(history)>lag else history
            nxt.add(prefix+(b+x,))
            if b>=x:
                nxt.add(prefix+(b-x,))
            if max(history)>=x:
                nxt.add(prefix+(b,))
        states = {h for h in nxt if h[-1]<=left}
    return {h[-1] for h in states}, max((max(h) for h in states if not h[-1]),default=0)

def classify(xs,y):
    if sum(xs)==y:
        return 3
    if 2*max(max(xs),y)>sum(xs)+y:
        return 0
    for lag,code in [(0,2),(2,1)]:
        balances,limit = profile(xs,lag,y)
        if y in balances or y<=limit:
            return code
    return 0

def build(raw):
    groups = defaultdict(list)
    O,R = {},{}
    for p,n,rows in sorted(records(raw)):
        if len(rows)!=n+1:
            continue
        a,b = read_face(rows[:n]),read_face(rows[n:])
        if a.keys() & b.keys():
            O[p],R[p] = a,b
            groups[tuple(a),tuple(b)].append(p)
    matrix = {(i,j):max((classify(O[i][t],R[j][t][0])
                         for t in O[i].keys() & R[j].keys()),default=-1)
              for i in O for j in R}
    return list(O),groups,matrix


def match(g, hit, cap):
    # Encode the hit polynomial in base 2**width > n!, without carries.
    # Group interchangeable columns, but count every labeled assignment.
    n = len(g)
    width = factorial(n).bit_length()
    rows = [tuple(-1 if M[i,j]>=cap else int(M[i,j] in hit) for j in g) for i in g]
    fixed = [r[0] for r in rows if len(set(r))==1]
    assert -1 not in fixed
    rows = sorted((r for r in rows if len(set(r))>1),key=lambda r:r.count(1))
    if rows:
        counts = Counter(zip(*rows))
        columns = list(counts)
        start = tuple(counts.values())
    else:
        columns,start = [],()
    @cache
    def dp(k,left):
        if k==len(rows):
            return factorial(len(fixed)) << (width*sum(fixed))
        total = 0
        for j,c in enumerate(left):
            if c and columns[j][k]>=0:
                rem = left[:j]+(c-1,)+left[j+1:]
                total += (c*dp(k+1,rem)) << (width*columns[j][k])
        return total
    z = dp(0,start)
    dp.cache_clear()
    out = Counter()
    for h in range(n+1):
        count = z % (1<<width)
        if count:
            out[h] = count
        z >>= width
    assert not z
    if n<=7:
        brute = Counter()
        for perm in permutations(g):
            v = [M[i,j] for i,j in zip(g,perm)]
            if max(v)<cap:
                brute[sum(x in hit for x in v)] += 1
        assert brute==out
    return out

tests = {'sum':{3},'current':{2,3},'lag2':{1,2,3},'current-sum':{2},
         'lag2-sum':{1,2},'lag2-current':{1}}

def run(select,cap,names):
    gs = [[i for i in g if M[i,i]<select] for g in groups.values()]
    gs = [g for g in gs if g]
    full = prod(factorial(len(g)) for g in gs)
    print('Sample',sum(map(len,gs)),'strata',len(gs),'condition',
          {4:'none',3:'zero sums',2:'zero current'}[cap],'unrestricted',full)
    mass = None
    for name in names:
        hit = tests[name]
        obs = sum(M[i,i] in hit for g in gs for i in g)
        dist = Counter({0:1})
        for g in gs:
            local = match(g,hit,cap)
            if cap==4:
                assert local.total()==factorial(len(g))
            tmp = Counter()
            for a,x in dist.items():
                for b,y in local.items():
                    tmp[a+b]+=x*y
            dist = tmp
        d = dist.total()
        if mass is None:
            mass = d
            print('allowed',d,'fraction',Fraction(d,full))
        assert mass==d and dist[obs]
        mean = Fraction(sum(k*v for k,v in dist.items()),d)
        p = Fraction(sum(v for k,v in dist.items() if k>=obs),d)
        print(name,obs,'mean',mean,'%.8f'%mean,'upper_p',p,'%.10g'%p)
        print('frequencies',sorted(dist.items()))
    print()

if __name__=='__main__':
    raw = Path(sys.argv[1]).read_bytes()
    if digest(raw)!=EXPECTED or not __debug__:
        sys.exit('Check ATF digest and enable assertions')
    ids,groups,M = build(raw)
    print('ATF',EXPECTED,'all cells',Counter(M.values()))
    print('diagonal',Counter(M[i,i] for i in ids))
    print('lag gains',*[i for i in ids if M[i,i]==1])
    run(4,4,['lag2-current'])
    run(3,4,tests)
    run(3,3,['current','lag2','lag2-current'])
    run(2,4,['lag2-current'])
    run(2,2,['lag2-current'])
    for i in ids:
        print(i,M[i,i],''.join('-0123'[M[i,j]+1] for j in ids))
