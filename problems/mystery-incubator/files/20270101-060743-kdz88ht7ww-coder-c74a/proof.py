"""Run python -B proof.py proto_elamite.atf (Python 3.9+)."""
import hashlib
import re
import sys
from itertools import combinations
from pathlib import Path

DIGEST = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
PID = "P009048"
B = {"N1": 1, "N01": 1, "N14": 10, "N34": 60, "N51": 120, "N54": 1200}


def read(path):
    data = Path(path).read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("starter ATF SHA256 mismatch")
    bucket = int(hashlib.sha256(PID.encode("ascii")).hexdigest()[:8], 16) % 100
    assert bucket == 34 and bucket < 65 and PID not in {"P008212", "P009204"}
    block, = re.findall(rb"^&" + PID.encode() + rb" .*?(?=^&|\Z)", data, re.M | re.S)
    front, back = block.decode().split("@reverse")
    values, marked, labels = {}, set(), {}
    for side, body in (("o", front), ("r", back)):
        for n, label, qty in re.findall(r"^(\d+)\. ([^,\n]*),([^\n]*)", body, re.M):
            key = side + n
            if key == "o19":
                assert "N39B" in qty
                continue
            total, flags = 0, set()
            for token in qty.split():
                count, sign, frame = re.fullmatch(r"(\d+)\((N\d+)(@b)?\)#?", token).groups()
                total += int(count) * B[sign]
                flags.add(bool(frame))
            assert len(flags) == 1 and key not in values
            if flags.pop():
                marked.add(key)
            values[key] = total
            if side == "o":
                labels[int(n)] = label.split()
    assert set(labels) == set(range(1, 24)) - {19}
    assert marked == {"o4", "o8", "o17", "o21", "r2"}
    assert [values["r"+str(i)] for i in range(1, 5)] == [2084, 2590, 240, 1015]
    assert sum(values[k] for k in marked if k != "r2") == 993
    m = {i for i, words in labels.items() if any("M327" in w for w in words)}
    t = {i for i, words in labels.items() if "M354" in words}
    assert m == {3, 11, 14, 16, 20} and t == m | {7}
    print(PID, "SHA256 verified, retrospective bucket", bucket, "M327", sorted(m), "M354", sorted(t))
    return values, marked, labels, m, t


def mask(rows):
    return sum(1 << i for i in rows)


def rows(bits):
    return [i for i in range(1, 24) if bits >> i & 1]


def subsets(weights, target):
    # Each prefix bitset records exactly the sums reachable with that prefix.
    order = sorted(weights, key=weights.get)
    reachable = [1]
    for i in order:
        prev = reachable[-1]
        reachable.append(prev | prev << weights[i])

    def walk(k, need, chosen):
        if need == 0:
            yield chosen
        elif need > 0 and (reachable[k] >> need) & 1:
            i = order[k-1]
            yield from walk(k-1, need, chosen)
            yield from walk(k-1, need-weights[i], chosen | (1 << i))

    return list(walk(len(order), target, 0))


def join(left, right):
    # Bit j indexes a candidate for r2. Clear every candidate sharing a row.
    allow = [(1 << len(right)) - 1] * 24
    for j, b in enumerate(right):
        for i in rows(b):
            allow[i] ^= 1 << j
    for a in left:
        choices = allow[0]
        for i in rows(a):
            choices &= allow[i]
        while choices:
            low = choices & -choices
            yield a, right[low.bit_length()-1]
            choices -= low


def solve(source, denominator):
    values, marked, labels, m, t = source
    scaled = {k: v if k in marked else denominator*v for k, v in values.items()}
    weights = {i: scaled["o"+str(i)] for i in labels}
    goals = [scaled["r"+str(i)] for i in (1, 2, 4)]
    left, right, extra = [subsets(weights, g) for g in goals]
    base = list(join(left, right))
    full = [(a, b, c) for a, b in base for c in extra if not (a | b) & c]
    for assignment in base + full:
        assert sum(assignment) == (assignment[0] | assignment[1] | (assignment[2] if len(assignment)==3 else 0))
        for bits, goal in zip(assignment, goals):
            assert sum(weights[i] for i in rows(bits)) == goal
    return [(a, b, 0) for a, b in base], full


M = mask([3, 11, 14, 16, 20])
T = M | (1 << 7)
CORE = mask([3, 11, 14, 16])
PAIRS = [mask([i, i+1]) for i in (3, 7, 16, 20)]
MARK = mask([4, 8, 17, 21])


def require(group, bits):
    return [x for x in group if (x[0] | x[1]) & bits == bits]


def intact(bits, pair):
    return bits & pair in (0, pair)


def same(x, pairs=PAIRS):
    return all(intact(dest, p) for p in pairs for dest in x)


def one_way(x):
    return not (x[0] | x[2]) & MARK


def counts(group):
    selected = require(group, M)
    return (len(group), len(selected), len(require(group, T)),
            sum(same(x) for x in selected), sum(one_way(x) for x in selected),
            sum(all(intact(a | b, p) for p in PAIRS) for a, b, c in selected))


def show(title, x):
    print(title, *(f"r{i}={rows(bits)}" for i, bits in zip((1, 2, 4), x) if bits),
          "marked to plain", rows((x[0] | x[2]) & MARK),
          "broken pairs starting at", [rows(p)[0] for p in PAIRS if not same(x, [p])])


def main(path):
    source = read(path)
    base, full = solve(source, 1)
    print("parity: All M327 M354 Same One-way Union (last three within M327)")
    for title, group, expected in [
        ("r1 r2", base, (4744, 473, 305, 0, 117, 15)),
        ("r1 r2 r4", full, (1231, 17, 16, 0, 0, 4))]:
        result = counts(group)
        print(title, result)
        assert result == expected
    early = lambda x: same(x, PAIRS[:2])
    for title, group in [("core", require(full, CORE)), ("M", require(full, M)),
                         ("T", require(full, T)), ("no r4, M", require(base, M))]:
        print(title, "total, keep 3/4, keep 7/8, keep both, one-way, both and one-way",
              len(group), *(sum(same(x, [p]) for x in group) for p in PAIRS[:2]),
              sum(map(early, group)), sum(map(one_way, group)),
              sum(early(x) and one_way(x) for x in group))
    selected = require(full, M)
    assert require(full, CORE) == selected
    assert all(not early(x) and not one_way(x) for x in selected)
    assert [sum(same(x, [p]) for x in selected) for p in PAIRS[:2]] == [6, 7]
    assert sum(not a & MARK for a, b, c in selected) == 5
    assert all(b & ~MARK for a, b, c in base)
    forcing = []
    for k in range(7):
        for subset in combinations(rows(T), k):
            group = require(full, mask(subset))
            assert group
            if not any(early(x) or one_way(x) for x in group):
                forcing.append(subset)
    minimum = [s for s in forcing if len(s) == len(forcing[0])]
    assert minimum == [(3, 7, 11, 14), (3, 11, 14, 16)]
    print("minimum forcing subsets among 64", minimum)
    show("r1 stays plain", next(x for x in selected if not x[0] & MARK))
    show("Union but not Same", next(x for x in selected
         if all(intact(x[0] | x[1], p) for p in PAIRS) and len([p for p in PAIRS if not same(x,[p])]) == 1))
    omitted = [x for x in require(base, M) if early(x) and one_way(x)]
    assert len(omitted) == 1
    show("omit r4", omitted[0])
    for i in rows(CORE):
        relaxed = require(full, CORE ^ (1 << i))
        examples = [x for x in relaxed if early(x) and one_way(x)]
        assert len(examples) == (5 if i == 14 else 1)
        assert all(not (x[0] | x[1]) & (1 << i) for x in examples)
        show(f"release o{i} ({len(examples)}/{len(relaxed)})", examples[0])
    _, third = solve(source, 3)
    print("third", counts(third))
    assert counts(third) == (104, 1, 1, 0, 1, 0)
    assert not early(require(third, T)[0])
    show("third T", require(third, T)[0])
    print("All assertions passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main(sys.argv[1])
