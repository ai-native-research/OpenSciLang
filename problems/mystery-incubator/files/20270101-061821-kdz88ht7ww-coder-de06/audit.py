"""Exhaustive residual-row audit of P009048. Python 3.9+, standard library."""
import argparse
import sys
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

sys.dont_write_bytecode = True
import phase
import scales


def audit(path):
    values, targets, roles = phase.read(path)
    full = sum(1 << i for i in values)
    marked = sum(1 << i for i in values if roles.get(i) == "B")
    triples = {}
    for name, groups in phase.partitions(roles):
        solutions = scales.solve(groups, roles, values, targets)[0]
        before = len(triples)
        for q, choices in solutions.items():
            for rows, x in choices:
                assert x is not None and x >= 0 and q > 0
                used = 0
                for j, mask in zip(scales.J, rows):
                    assert not used & mask
                    used |= mask
                    total = sum(x if i == 19 else values[i] * (q if roles.get(i) == "B" else 1)
                                for i in phase.ids(mask))
                    assert total == targets[j] * (q if j == 2 else 1)
                assert used & phase.UNKNOWN
                triples.setdefault((q, rows, x), (name, full ^ used))
        print(name, "scales", len(solutions), "triples", sum(map(len, solutions.values())),
              "new", len(triples) - before)

    # Independent necessary condition: q*b must be integral and at most 240.
    marked_sets = phase.sums([(1 << i, values[i]) for i in phase.ids(marked)])
    candidates = Counter()
    for (q, _, _), (name, unused) in triples.items():
        for mask, b in marked_sets:
            if b and not mask & ~unused and b % q.denominator == 0 and b*q <= 240:
                candidates[name, q, tuple(phase.ids(mask)), int(240-b*q)] += 1
    print("partition, q, marked rows, ordinary remainder", candidates)
    small = [v for i, v in values.items() if i != 19 and roles.get(i) != "B" and v <= 240]
    reachable = 1  # bit s records whether an ordinary subset totals s
    for v in small:
        reachable |= reachable << v
    print("ordinary pool", sorted(small))
    for remainder in sorted({240} | {key[-1] for key in candidates}):
        print("ordinary remainder", remainder, "reachable", bool(reachable >> remainder & 1))

    small_t = {((x-45)/2,q) for q,rows,x in triples if 45 < x < 47}
    print("N39B less than N01, (t,q)", sorted(small_t))
    assert len(small_t)==5 and not any(t.numerator==1 for t,q in small_t)
    print("t below 1/4", sorted((t,q) for t,q in small_t if t*4<1))
    @lru_cache(maxsize=256)
    def inventory(bits):
        # Retain a witness and multiplicity for each distinct subtotal.
        sums = {0: (0, 1)}
        for i in phase.ids(bits):
            for amount, (mask, count) in list(sums.items()):
                key = amount + values[i]
                witness, previous = sums.get(key, (mask | (1 << i), 0))
                sums[key] = witness, previous + count
        return sums

    hits, ways, physical, examples = Counter(), Counter(), Counter(), {}
    nearest = {}
    tests = [120*k for k in range(1, 10)] + ["240q"]
    checked = eligible = 0
    for (q, rows, x), (name, unused) in sorted(triples.items()):
        p, h = q.numerator, q.denominator
        goals = {t*h: [t] for t in tests[:-1]}
        goals.setdefault(240*p, []).append("240q")
        seen = set()
        eligible += x >= 45
        checked += (1 << len(phase.ids(unused))) - 1
        ordinary = inventory(unused & ~marked)
        for b, (mb, nb) in inventory(unused & marked).items():
            offset = b*p
            for a, (ma, na) in ordinary.items():
                if not (ma | mb):
                    continue
                amount = a*h + offset
                delta = amount - 240*h
                side = "below" if delta < 0 else "above"
                if side not in nearest or abs(delta)*nearest[side][1] < nearest[side][0]*h:
                    nearest[side] = (abs(delta), h, (name, q, x, rows, ma | mb, a, b))
                if amount in goals:
                    for test in goals[amount]:
                        seen.add(test)
                        ways[test] += na*nb
                        if test not in examples or examples[test][2] < 45 <= x:
                            examples[test] = (name, q, x, rows, ma | mb, a, b)
        hits.update(seen)
        if x >= 45:
            physical.update(seen)
    print("distinct triples", len(triples), "x>=45", eligible, "nonempty subsets", checked)
    print("target | triples | triples x>=45 | triple-subset pairs")
    for test in tests:
        print(test, hits[test], physical[test], ways[test])
    for side, (num, den, example) in nearest.items():
        print(side, "gap", Fraction(num, den))
        examples[side] = example
    for test, (name, q, x, rows, extra, a, b) in examples.items():
        print(test, name, "q", q, "x", x, "r1,r2,r4", list(map(phase.ids, rows)),
              "r3", phase.ids(extra), "a,b", a, b, "total", a+b*q)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atf", type=Path)
    audit(parser.parse_args().atf)
