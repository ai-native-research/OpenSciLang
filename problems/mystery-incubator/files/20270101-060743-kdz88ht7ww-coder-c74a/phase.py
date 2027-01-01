"""Exhaustive whole-entry tests for MDP 26, 360. Python 3.9+."""
import argparse
import hashlib
import re
from pathlib import Path
from itertools import combinations
from collections import defaultdict

SHA = '43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2'
PID = 'P009048'
WEIGHT = dict(N01=1, N1=1, N14=10, N34=60, N51=120, N54=1200)
CYCLE = 'RLTB'
UNKNOWN = 1 << 19


def read(path):
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError('ATF SHA256 mismatch')
    bucket = int(hashlib.sha256(PID.encode('ascii')).hexdigest()[:8], 16) % 100
    if bucket >= 65 or PID in ('P008212', 'P009204'):
        raise ValueError('ineligible')
    print(PID, 'bucket', bucket, 'SHA256', SHA)
    record = data.split(b'&' + PID.encode('ascii') + b' = ')[1].split(b'\n&')[0]
    values, targets, roles = {}, {}, {}
    obverse, reverse = record.decode().split('@reverse')
    for side, dest in [(obverse, values), (reverse, targets)]:
        for n, label, nums in re.findall(r'^(\d+)\. (.*?), (.*)$', side, re.M):
            i, label = int(n), label.strip()
            dest[i] = 0
            for token in nums.split():
                count, sign = re.fullmatch(r'(\d+)\((N\w+)(?:@b)?\)#?', token).groups()
                if sign == 'N39B':
                    assert dest is values and i == 19 and count == '2'
                else:
                    dest[i] += int(count) * WEIGHT[sign]
            if dest is targets or i == 5:
                continue
            if 'M354' in label.split():
                roles[i] = 'T'
            elif label in ('M222', 'M223'):
                roles[i] = 'L'
            elif label in ('|M351+X|', 'M352~h'):
                roles[i] = 'R'
            elif not label and '@b' in nums:
                roles[i] = 'B'
            else:
                raise ValueError(label)
    assert list(values) == list(range(1, 24)) and roles[7] == 'T'
    assert values[19] == 45 and values[5] == 4
    assert targets == {1:2084, 2:2590, 3:240, 4:1015}
    values[19] = 0  # solve for the entire entry x, including its visible 45
    return values, targets, roles


def partitions(roles):
    for k in range(4):
        order = CYCLE[k:] + CYCLE[:k]
        groups = []
        prev = 99
        for i, role in roles.items():
            rank = order.index(role)
            if rank <= prev:
                groups.append([])
            groups[-1].append(i)
            prev = rank
        yield order, groups
    starts = (1, 6, 9, 13, 16, 19, 23, 24)
    yield 'bands', [[i for i in roles if a <= i < b]
                    for a, b in zip(starts, starts[1:])]


def sums(parts):
    options = [(0, 0)]
    for bits, amount in parts:
        options += [(b | bits, v + amount) for b, v in options]
    return options


def fixed(groups, roles, values):
    # Deduplicate identical sets of entries, retaining a generating mask.
    result = {}
    for size in range(1, 5):
        for mask in combinations(CYCLE, size):
            parts = [(1 << 5, values[5])]
            for group in groups:
                ids = [i for i in group if roles[i] in mask]
                if ids:
                    parts.append((sum(1 << i for i in ids), sum(values[i] for i in ids)))
            for bits, amount in sums(parts):
                result.setdefault(bits, (amount, ''.join(mask)))
    return result


def changing(values, targets):
    # One role at most once per cyclic packet, so free local masks give
    # arbitrary row subsets. Join two half inventories at each exact total.
    parts = [(1 << i, v) for i, v in values.items() if i != 19]
    left = sums(parts[:11])
    right = defaultdict(list)
    for bits, v in sums(parts[11:]):
        right[v].append(bits)
    return {j: [a | b for a, v in left for b in right.get(y-v, ())]
            for j, y in targets.items()}


def witness(options, js, used=0):
    if not js:
        return {}
    j, *rest = js
    for bits in options[j]:
        if not bits & used:
            tail = witness(options, rest, used | bits)
            if tail is not None:
                return {j:bits, **tail}
    return None


def ids(bits):
    return [i for i in range(1, 24) if bits & (1 << i)]


TESTS = [(1,4), (1,2), (2,4), (1,4,2), (1,4,2,3)]


def run(path):
    values, targets, roles = read(path)
    reports = {}
    for name, groups in partitions(roles):
        assert sum(groups, []) == list(roles)
        print(name, groups)
        catalog = fixed(groups, roles, values)
        gaps, options, residuals = [], {}, {}
        for j, y in targets.items():
            known = [abs(y-v) for b,(v,m) in catalog.items() if not b & UNKNOWN]
            gaps.append(min(known))
            options[j] = {b:y-v if b & UNKNOWN else None for b,(v,m) in catalog.items()
                          if (v <= y if b & UNKNOWN else v == y)}
            residuals[j] = {x for x in options[j].values() if x is not None}
            exact = [(catalog[b][1], ids(b)) for b,x in options[j].items() if x is None]
            print(j, 'without o19', exact, 'distinct x', len(residuals[j]))
        print('sets', len(catalog), 'gaps', gaps, 'shared x if reused',
              len(residuals[1] & residuals[4]))
        pairs = [(x, ids(a), ids(b)) for a,u in options[1].items()
                 for b,v in options[4].items() if not a & b
                 for x in [u if u is not None else v] if x is not None]
        feasible = [p for p in pairs if p[0] >= 45]
        minimum = min(feasible, default=None)
        print('r1,r4 distinct x>=45', len({p[0] for p in feasible}),
              'minimum (x,r1,r4)', minimum, 'x=45', any(p[0]==45 for p in pairs))
        successes = {}
        for js in TESTS:
            w = witness(options, js)
            if w:
                successes[js] = {j:(ids(b), options[j][b]) for j,b in w.items()}
        print('disjoint x>=0', successes)
        reports[name] = (gaps, successes, minimum)
    free = changing(values, targets)
    print('changing without o19', {j:len(bs) for j,bs in free.items()})
    for js in TESTS:
        w = witness(free, sorted(js, key=lambda j:len(free[j])))
        print(js, w and {j:ids(b) for j,b in w.items()})
    return reports, free, values, targets


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('atf', type=Path)
    run(parser.parse_args().atf)
