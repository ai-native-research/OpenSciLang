"""Run with Python 3 and one ATF path. Integer units of 1/120."""
import sys, re, hashlib
from pathlib import Path
from itertools import product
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
    """Replicate the retrospective ledger test field extraction and retrospective split."""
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
        if o and len(r) > 1:
            yield (key.decode(), len(o), o + r)
    if len(seen) != 1016:
        raise ValueError('Unexpected split')


def frontier(values):
    """Net amount -> maximum positive sum and one indexed role word."""
    states = {0: (0, '')}
    for x in values:
        new = {}
        for d, (p, word) in states.items():
            for net, pos, role in ((d+x,p+x,'+'), (d-x,p,'-'), (d,p,'.')):
                if net not in new or pos > new[net][0]:
                    new[net] = pos, word + role
        states = new
    return states


def solve(o, r):
    # Reverse time and exchange signs on the second face.
    left, right = frontier(o), frontier(r)
    free = ordered = None
    lo, hi = max(o), max(r)
    for d, (p, a) in left.items():
        if d < 0 or d not in right:
            continue
        q, b = right[d]
        candidate = p + q - d, a + '/' + b.translate(str.maketrans('+-','-+'))
        if free is None or candidate > free:
            free = candidate
        if p >= lo and q >= hi and (ordered is None or candidate > ordered):
            ordered = candidate
    return free, ordered


def check(o, r, result, ordered):
    if result is None:
        return
    total, word = result
    a, b = word.split('/')
    assert len(a) == len(o) and len(b) == len(r)
    groups = [list(zip(a,o)), list(zip(b,r))]
    if not ordered:
        groups = [groups[0] + groups[1]]
    stock = incoming = 0
    for group in groups:
        for role, x in sorted(group, key=lambda pair: '+.-'.index(pair[0])):
            if role == '+':
                incoming += x
                stock += x
            else:
                assert stock >= x or (role == '.' and not ordered and total < max(o+r))
                if role == '-':
                    stock -= x
    assert stock == 0 and incoming == total


def tests():
    # Direct reachable stocks over all next rows and legal operations.
    from functools import lru_cache
    @lru_cache(None)
    def best(a, b, stock):
        if not a:
            return best(b, (), stock) if b else (0 if stock == 0 else None)
        answers = []
        for i, x in enumerate(a):
            rest = a[:i] + a[i+1:]
            for change in ((x,0,-x) if stock >= x else (x,)):
                tail = best(rest, b, stock+change)
                if tail is not None:
                    answers.append(max(change,0)+tail)
        return max(answers, default=None)
    for v in product(range(1,4), repeat=5):
        optimum = max(sum(x for x,c in zip(v,w) if c==1)
                      for w in product((-1,0,1), repeat=5)
                      if sum(x*c for x,c in zip(v,w))==0)
        for i in range(1,len(v)):
            o,r = v[:i],v[i:]
            f,h = solve(o,r)
            assert f[0] == optimum
            assert (optimum if optimum >= max(v) else None) == best(v,(),0)
            assert (h and h[0]) == best(o,r,0)


def main(path):
    raw = Path(path).read_bytes()
    if digest(raw) != EXPECTED:
        sys.exit('ATF SHA-256 mismatch, expected ' + EXPECTED)
    tests()
    counts = Counter()
    multi = 0
    print('id tables largest equal witness ordered witness class values(o/r)')
    for key,n,rows in sorted(records(raw)):
        multi += 1
        groups = {}
        for name,t in zip(('S','D','B','C','B#','C#'), tables):
            v = tuple(value(q,t) for _,q in rows)
            if min(v)>0:
                groups.setdefault(v,[]).append(name)
        if not groups:
            continue
        grades = []
        for v,names in groups.items():
            o,r = v[:n],v[n:]
            f,h = solve(o,r)
            check(o,r,f,False)
            check(o,r,h,True)
            assert f[0] == frontier(v)[0][0]
            assert not h or max(v) <= h[0] <= f[0]
            grade = 3 if h else 2 if f[0]>=max(v) else 1 if sum(v)>=2*max(v) else 0
            grades.append(grade)
            print(key,','.join(names),max(v),*f,*(h or ('NA','NA')),LABELS[grade],
                  '/'.join(','.join(map(str,z)) for z in (o,r)))
        counts[LABELS[max(grades)]] += 1
    assert multi == 167 and counts == Counter(faces=20, gap=2, dominant=4)
    print('Multi',multi,'Best by record',dict(counts))


LABELS = ('dominant','gap','cross','faces')
if __name__ == '__main__':
    if not __debug__ or len(sys.argv)!=2:
        sys.exit('Usage: python order.py INPUT.atf')
    main(sys.argv[1])
