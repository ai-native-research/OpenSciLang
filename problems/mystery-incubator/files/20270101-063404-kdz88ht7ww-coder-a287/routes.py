"""Exact whole-part routing. Run python -B routes.py PATH_TO_ATF."""
import re
import sys
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
from functools import lru_cache

X, Y, T = 'P008992', 'P008999', 'P008168'
CAP = dict(N01=60, N39B=12, N24=6, N30C=2, N30D=1, N39C=F(1, 2))
COUNT = dict(N01=1, N14=10)
MARK = '|M036+1(N30D)|'


def read(path):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
    pool = {s[:7].decode(): s.decode() for s in re.split(rb'(?m)^&', data)[1:]
            if int(sha256(s[:7]).hexdigest()[:8], 16) % 100 < 65
            and s[:7] not in (b'P008212', b'P009204')}
    assert len(pool) == 1016
    rows = {}
    for p in X, Y, T:
        side = ''
        for line in map(str.strip, pool[p].splitlines()):
            if line.startswith('@') and not line.startswith('@column'):
                side = line.split()[0]
            if side in ('@obverse', '@reverse') and re.match(r'^\d+\.', line):
                key = p, side[1] + line.split('.')[0]
                assert key not in rows
                rows[key] = line.split(',', 1)
    return rows


def amount(row, weights, framed=False):
    total = 0
    for token in row[1].split():
        k, n, tag = re.fullmatch(r'(\d+)\((N\w+)(@b)?\)[#?!]*', token).groups()
        if bool(tag) == framed:
            total += int(k) * weights[n]
    return total


def tablet(rows, p):
    # Vector order: constant, d, a, h. Compound takes precedence on Y o3.
    parts = {}
    for (q, name), row in rows.items():
        if q != p or not name.startswith('o'):
            continue
        label = row[0]
        j = (1 if MARK in label else 2 if 'M265' in label else
             3 if 'M218' in label else 0)
        for b in False, True:
            n = amount(row, COUNT if j else CAP, b)
            if n:
                parts[name + ('@b' if b else '')] = tuple(n if i == j else 0 for i in range(4))
    target = tuple(amount(rows[p, 'r1'], CAP, b) for b in (False, True))
    print(p, parts, target)
    return parts, target


def masks(parts, locked):
    fixed = {k for k in parts if locked and '@b' in k}
    free = [k for k in parts if k not in fixed]
    for bits in product((0, 1), repeat=len(free)):
        yield tuple(sorted(fixed.union(k for k, bit in zip(free, bits) if bit)))


def roots(table, locked):
    # Adding the complementary equations on each tablet gives
    # a=20-16d, h=28-19d. Test BOTH residuals as affine functions.
    parts, targets = table
    hits = {}
    for mask in masks(parts, locked):
        root = None
        for b, target in enumerate(targets):
            intercept, slope = -target, 0
            for k, (c, d, a, h) in parts.items():
                if (k in mask) == b:
                    intercept += c + 20*a + 28*h
                    slope += d - 16*a - 19*h
            if slope:
                r = F(-intercept, slope)
                if root is not None and root != r:
                    break
                root = r
            elif intercept:
                break
        else:
            assert root is not None  # no identically satisfied mask here
            if 0 < root < F(5, 4):
                hits[mask] = root
    return hits


def equations(table):
    """Independent bit traversal. Return plain and framed augmented rows."""
    parts, targets = table
    for bits in range(1 << len(parts)):
        rows = [[0, 0, 0, t] for t in targets]
        selected = []
        for i, (name, (c, d, a, h)) in enumerate(parts.items()):
            b = (bits >> i) & 1
            if b:
                selected.append(name)
            r = rows[b]
            r[0] += d
            r[1] += a
            r[2] += h
            r[3] -= c
        yield tuple(sorted(selected)), tuple(map(tuple, rows))


@lru_cache(None)
def eliminate(system):
    """Fraction-free forward elimination on raw rows, caching equal systems."""
    rows = list(system)
    rank = 0
    for col in range(3):
        pivot = next((i for i in range(rank, 4) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        p = rows[rank]
        for i in range(rank+1, 4):
            r = rows[i]
            if r[col]:
                rows[i] = tuple(p[col]*u - r[col]*v for u,v in zip(r,p))
        rank += 1
    if any(r[3] for r in rows[rank:]):
        return None
    assert rank == 3
    x = [0]*3
    for i in (2, 1, 0):
        r = rows[i]
        x[i] = F(r[3] - sum(r[j]*x[j] for j in range(i+1, 3)), r[i])
        if x[i] <= 0:
            return None
    return tuple(x)


def verify(tables, locked):
    check = {}
    count = 0
    for (x, u), (y, v) in product(*(equations(t) for t in tables)):
        if locked and ('o4@b' not in x or 'o2@b' not in y or 'o3@b' not in y):
            continue
        count += 1
        solution = eliminate(u + v)
        if solution:
            check[x, y] = solution
    assert count == (16384 if locked else 131072)
    print('independent systems', count)
    return check


def run(path):
    rows = read(path)
    tables = [tablet(rows, p) for p in (X, Y)]
    bound = amount(rows[T, 'r1'], CAP)
    assert (amount(rows[T, 'o3'], COUNT),
            sum(amount(rows[T, k], COUNT) for k in ('o4', 'o6')), bound) == (5, 9, F(59, 2))
    assert [t[1] for t in tables] == [(100, 24), (52, 20)]
    assert [tuple(map(sum, zip(*parts.values()))) for parts, _ in tables] == [
        (84, 32, 2, 0), (24, 35, 1, 1)]
    for locked in True, False:
        left, right = [roots(t, locked) for t in tables]
        hits = {(x, y): (d, 20-16*d, 28-19*d)
                for x, d in left.items() for y, e in right.items() if d == e}
        assert hits == verify(tables, locked)
        # Regression checks against the fixed-dose partitions and transfer test.
        literal = {(x, y) for (x, y), (d, a, h) in hits.items() if d == 1}
        assert len({x for x, y in literal}) == (2 if locked else 3)
        assert len({y for x, y in literal}) == (1 if locked else 9)
        survivors = {pair for pair, (d, a, h) in hits.items() if 5*d + 9*a <= bound}
        expected = set(product(
            [('o4@b', 'o6'), ('o4@b', 'o8')],
            [('o2@b', 'o6', 'o9'), ('o3@b', 'o6', 'o9'), ('o6', 'o7', 'o8', 'o9')]))
        assert survivors == (set() if locked else expected)
        if locked:
            baseline = hits
        else:
            assert baseline.items() <= hits.items()
        print('locked', locked, 'joint', len(hits), 'd=1', sum(d == 1 for d,a,h in hits.values()),
              'violate', sum(5*d+9*a > bound for d,a,h in hits.values()))
        for (d,a,h), n in sorted(Counter(hits.values()).items()):
            print('rates', d,a,h, 'cost', 5*d+9*a, 'pairs', n)
            pairs = [(x, y) for (x, y), rates in hits.items() if rates == (d, a, h)]
            for i, label in enumerate((X, Y)):
                choices = sorted({pair[i] for pair in pairs})
                print(label, ' | '.join(','.join(m) for m in choices))
        for (x,y), (d,a,h) in sorted(hits.items()):
            print(d,a,h, ','.join(x), ','.join(y))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    run(sys.argv[1])



