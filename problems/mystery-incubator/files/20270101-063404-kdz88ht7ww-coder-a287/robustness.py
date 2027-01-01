"""Run python -B robustness.py PATH_TO_ATF. Standard library, Python 3.9+."""
import hashlib
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

PIN = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
CAP = dict(N01=60, N39B=12, N24=6, N30C=2, N30D=1, N39C=Q(1, 2))
COUNT = dict(N01=1, N14=10)
MARK = '|M036+1(N30D)|'


def read(path):
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != PIN:
        raise SystemExit('ATF checksum mismatch')
    pool = {}
    side = pid = None
    for line in raw.decode().splitlines():
        line = line.strip()
        if line.startswith('&'):
            pid, side = line[1:8], None
            bucket = int.from_bytes(hashlib.sha256(pid.encode()).digest()[:4], 'big') % 100
            if bucket >= 65 or pid in ('P008212', 'P009204'):
                pid = None
            else:
                pool[pid] = {}
        elif line.startswith('@') and not line.startswith('@column'):
            side = line
        elif pid in ('P008992', 'P008999', 'P008168') and side in ('@obverse', '@reverse'):
            if re.match(r'\d+\.', line):
                number, rest = line.split('.', 1)
                key = side[1] + number
                assert key not in pool[pid]
                pool[pid][key] = rest.split(',')
    assert len(pool) == 1016
    return [pool[p] for p in ('P008992', 'P008999', 'P008168')]


def amounts(row, units):
    values = [0, 0]
    for token in row[1].split():
        n, sign, frame = re.fullmatch(r'(\d+)\((N[A-Z0-9]+)(@b)?\)#?', token).groups()
        values[bool(frame)] += int(n) * units[sign]
    return tuple(values)


def parts(rows):
    result = {}
    for name, (label, _) in rows.items():
        if name.startswith('o'):
            kind = ('d' if MARK in label else 'a' if 'M265' in label else
                    'h' if 'M218' in label else 'c')
            for suffix, n in zip(('', '@b'), amounts(rows[name], CAP if kind == 'c' else COUNT)):
                if n:
                    result[name + suffix] = kind, n
    return result


def fills(parts, rates, target):
    """Coefficient of the framed target in a product of binary choices."""
    states = {0: [()]}
    for name, (kind, n) in parts.items():
        weight = n * rates[kind]
        updated = defaultdict(list)
        for total, paths in states.items():
            updated[total].extend(paths)
            if total + weight <= target:
                updated[total + weight].extend(p + (name,) for p in paths)
        states = updated
    return states.get(target, [])


def solve(x, y, test):
    def total(table, kind):
        return sum(n for k, n in table.values() if k == kind)

    m, n = total(x, 'd'), total(y, 'd')
    assert (total(x, 'c'), total(y, 'c'), total(x, 'a'), total(y, 'a'),
            total(x, 'h'), total(y, 'h')) == (84, 24, 2, 1, 0, 1)
    # Superset of X frame coefficients. Even unattainable counts are allowed here.
    candidates = set()
    for c in (0, 12):
        for k in range(3):
            for i in range(m + 1):
                rhs, slope = 48 - 2*c - 40*k, 2*i - m*k
                assert rhs != 0
                if slope:
                    candidates.add(Q(rhs, slope))
    locked_x, locked_y = ({r for r in table if r.endswith('@b')} for table in (x, y))
    for d in sorted(candidates):
        a = 20 - m*d/2
        h = 48 - n*d - a
        if min(d, a, h) <= 0:
            continue
        rates = dict(c=1, d=d, a=a, h=h)
        left = fills(x, rates, 24)
        if not left:
            continue
        right = fills(y, rates, 20)
        for u in left:
            for v in right:
                locked = locked_x.issubset(u) and locked_y.issubset(v)
                yield (d, a, h), u, v, locked, test[0]*d + test[1]*a <= test[2]


def main(path):
    X, Y, T = read(path)
    assert [amounts(t['r1'], CAP) for t in (X, Y, T)] == [(100, 24), (52, 20), (Q(59, 2), 0)]
    test = (amounts(T['o3'], COUNT)[0], sum(amounts(T[r], COUNT)[0] for r in ('o4', 'o6')),
            amounts(T['r1'], CAP)[0])
    assert test == (5, 9, Q(59, 2))
    x, y = parts(X), parts(Y)
    assert (x['o2'], x['o3'], y['o10']) == (('c', 72), ('c', 12), ('d', 3))
    print('X', x, '\nY', y)
    base = list(solve(x, y, test))
    for lock in (True, False):
        rows = [r for r in base if not lock or r[3]]
        print('locked' if lock else 'relaxed', len(rows), 'd=1', sum(r[0][0] == 1 for r in rows),
              'pass', sum(r[4] for r in rows))
        for rates, count in sorted(Counter(r[0] for r in rows).items()):
            print(*rates, count)
    for rates, u, v, locked, ok in base:
        if ok:
            print('pass', *rates, ','.join(u), ','.join(v))

    print('omit / o10 / locked total,pass / relaxed total,pass / distinct projected old assignments / passing d')
    flags = [('X', 'o6'), ('Y', 'o2@b'), ('Y', 'o8')]
    for size in range(4):
        for omit in combinations(flags, size):
            for value in range(10):
                xx, yy = x.copy(), y.copy()
                for side, name in omit:
                    (xx if side == 'X' else yy).pop(name)
                if value:
                    yy['o10'] = 'd', value
                else:
                    yy.pop('o10')
                hits = list(solve(xx, yy, test))
                good = [r for r in hits if r[4]]
                old = {(tuple(i for i in u if i in xx), tuple(i for i in v if i in yy))
                       for _, u, v, _, ok in base if ok}
                print('+'.join(s + i for s, i in omit) or '-', value,
                      sum(r[3] for r in hits), sum(r[3] for r in good), len(hits), len(good),
                      len(old & {(r[1], r[2]) for r in good}),
                      ','.join(sorted({str(r[0][0]) for r in good})) or '-')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions required')
    main(sys.argv[1])

