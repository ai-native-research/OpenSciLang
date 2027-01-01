"""P009048 fixed-mask checks. Run python -B split.py ATF with phase.py and scales.py."""
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product

import phase
import scales


def run(path):
    v, t, roles = phase.read(path)
    marked = {i for i in v if roles.get(i) == 'B'}
    base = dict(v, **{})
    base[19] = 45
    slope = t[2] - sum(v[i] for i in marked)
    gap = sum(v.values()) - sum(v[i] for i in marked) - sum(t[j] for j in (1, 3, 4))
    floor = F(gap + base[19], slope)
    print('full x =', slope, '* q -', gap, 'minimum q', floor)
    allbits = sum(1 << i for i in v)
    counts, unique, excess = Counter(), set(), []

    def check(rows, q, extra, fixed=True):
        used = set()
        for j, bits in rows.items():
            ids = set(phase.ids(bits))
            assert used.isdisjoint(ids)
            used.update(ids)
            if fixed:
                mask = {roles[i] for i in ids if i != 5}
                for g in groups:
                    if ids.intersection(g):
                        assert ids.intersection(g) == {i for i in g if roles[i] in mask}
            value = sum(base[i] * (q if i in marked else 1) for i in ids)
            assert value + extra.get(j, 0) == t[j] * (q if j == 2 else 1)

    for cut, groups in phase.partitions(roles):
        sol, _, _, catalog = scales.solve(groups, roles, v, t)
        for q, hits in sol.items():
            for masks, x in hits:
                rows = dict(zip(scales.J, masks))
                owner, = [j for j in rows if rows[j] & phase.UNKNOWN]
                check(rows, q, {owner: x - 45})
                counts['original'] += 1
                counts['balanced'] += x == slope*q - gap

        # Store target minus selection as a + b*q. None denotes an identity.
        diff = {j: {} for j in t}
        roots = {j: defaultdict(list) for j in t}
        for bits in catalog:
            ids = set(phase.ids(bits))
            plain = sum(base[i] for i in ids - marked)
            scaled = sum(base[i] for i in ids & marked)
            for j in t:
                a = (0 if j == 2 else t[j]) - plain
                b = (t[j] if j == 2 else 0) - scaled
                diff[j][bits] = a, b
                if b and (q := F(-a, b)) > 0:
                    roots[j][q].append(bits)
                elif not a and not b:
                    roots[j][None].append(bits)

        def exact(js):
            finite = [set(roots[j]) for j in js if None not in roots[j]]
            assert finite
            for q in sorted(set.intersection(*finite)):
                if len(js) == 3:
                    counts['intact scales'] += 1
                choices = [roots[j].get(q, []) + roots[j].get(None, []) for j in js]
                for masks in product(*choices):
                    rows = dict(zip(js, masks))
                    if len(js) == 3:
                        counts['intact candidates'] += 1
                        print('intact', cut, q, {j: phase.ids(m) for j,m in rows.items()})
                    if not any(u & w for u,w in combinations(masks, 2)):
                        yield q, rows

        for js in combinations(t, 3):
            assert not list(exact(js)), 'disjoint intact candidate'
        for i, j in combinations(t, 2):
            k, l = sorted(set(t) - {i, j})
            for q, rows in exact((i, j)):
                counts['pairs'] += 1
                counts['large'] += q >= floor
                left = allbits ^ (rows[i] | rows[j])
                p, h = q.numerator, q.denominator
                by_value = defaultdict(list)
                for m, (a,b) in diff[l].items():
                    if m & left == m and a*h + b*p > 0:
                        by_value[a*h + b*p].append(m)
                for m, (a,b) in diff[k].items():
                    if m & left != m:
                        continue
                    y = a*h + b*p
                    n = left ^ m
                    if q >= floor and n in catalog:
                        c,d = diff[l][n]
                        z = c*h + d*p
                        check({**rows, k:m, l:n}, q, {k:F(y,h), l:F(z,h)})
                        excess.append((F(-min(y,z),h), cut, q, k, l, phase.ids(m), phase.ids(n)))
                    for n in by_value.get(y, ()):
                        if m & n:
                            continue
                        full = {**rows, k:m, l:n}
                        piece = F(y,h)
                        check(full, q, {k:piece, l:piece})
                        ordered = tuple(full[r] for r in t)
                        unique.add((q, k, l, piece, ordered))
                        counts[cut] += 1
                        counts['alone'] += not (m and n)
                        unused = phase.ids(left ^ m ^ n)
                        print('split', cut, q, (k,l), piece, list(map(phase.ids, ordered)), 'unused', unused)

        if cut == 'RLTB':
            check({1:bits_of(5,6,8,15,17,18,19,21), 2:bits_of(1,2,4,9,10,12,13,22,23),
                   4:bits_of(3)}, F(1), {4:749})

    free = {1:bits_of(1,12,20), 3:bits_of(4), 4:bits_of(3,13,15,16,21)}
    free[2] = allbits ^ sum(free.values())
    check(free, F(2), {2:528-45}, fixed=False)
    print(counts, 'unique', len(unique), 'max used', max(sum(m.bit_count() for m in s[-1]) for s in unique))
    print('completions', len(excess), 'minimum excess', min(excess))
    assert min(excess)[0] > 0


def bits_of(*ids):
    return sum(1 << i for i in ids)


if __name__ == '__main__':
    run(sys.argv[1])
