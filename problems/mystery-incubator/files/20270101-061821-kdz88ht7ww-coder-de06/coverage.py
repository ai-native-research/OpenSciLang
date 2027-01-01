"""Exact labelled partitions of P009048. Run python coverage.py FILE.atf."""
import argparse
import hashlib
import re
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

WEIGHTS = dict(N01=1, N1=1, N14=10, N34=60, N51=120, N54=1200)
X = 1 << 19
ALL = (1 << 24) - 2


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_atf(path):
    raw = path.read_bytes()
    print("SHA256", hashlib.sha256(raw).hexdigest())
    records = re.split(r"(?m)^&", raw.decode("utf-8-sig"))
    record, = [r for r in records if r.startswith("P009048 ")]
    front, back = record.split("@reverse")
    plain, marked, targets, scaled = {}, {}, {}, {}
    for face, p, b in ((front, plain, marked), (back, targets, scaled)):
        for line in face.splitlines():
            if not re.match(r"^\d+\.", line):
                continue
            i = int(line.split(".")[0])
            tokens = line.split(",", 1)[1].split()
            require(i not in p and i not in b and tokens, line)
            if p is plain and i == 19:
                require(tokens == ["4(N14)", "5(N01)", "2(N39B)"], line)
                continue
            dest = b if "@b" in tokens[0] else p
            dest[i] = 0
            for token in tokens:
                m = re.fullmatch(r"(\d+)\((N\w+)(@b)?\)#?", token)
                require(m and bool(m[3]) == (dest is b), line)
                dest[i] += int(m[1]) * WEIGHTS[m[2]]
    require(len(re.findall(r"(?m)^19\.", front)) == 1 and
            set(plain) | set(marked) | {19} == set(range(1, 24)) and
            sum(plain.values()) == 6005 and marked == {4:120, 8:410, 17:461, 21:2}
            and targets == {1:2084, 3:240, 4:1015} and scaled == {2:2590},
            "Unexpected P009048 edition")
    return plain, marked, targets, scaled[2]


def subsets(rows, limit):
    pairs = [(0, 0)]
    for i, value in rows.items():
        pairs += [(s + value, mask | (1 << i)) for s, mask in pairs
                  if s + value <= limit]
    return pairs


def ids(mask):
    return [i for i in range(1, 24) if mask & (1 << i)]


def solve(plain, marked, targets, reverse2, keep3):
    bins = (3, 4, 1) if keep3 else (4, 1)
    d = sum(plain.values()) - sum(targets[j] for j in bins)
    D = reverse2 - sum(marked.values())
    print("Targets", sorted((*bins, 2)), "q = (x + %d)/%d" % (d, D))
    fixed = defaultdict(list)
    special = defaultdict(lambda: defaultdict(list))
    marks = subsets(marked, sum(marked.values()))
    for j in bins:
        t = targets[j]
        for a, mask in subsets(plain, t):
            # a + b*q + e*x = t. A positive slope gives exactly one root.
            for b, bm in marks:
                for e in (0, 1):
                    slope = b + e * D
                    rhs = D * (t - a) - b * d
                    if slope == 0:
                        if rhs == 0:
                            fixed[j].append(mask)
                    elif rhs >= 45 * slope and (not keep3 or rhs <= 62 * slope):
                        special[Fraction(rhs, slope)][j].append(mask | bm | e * X)

    def covers(extra, only_extra=False):
        def visit(k, used, changed):
            if k == len(bins):
                if changed or not only_extra:
                    yield {2: ALL ^ used}
                return
            j = bins[k]
            for new, choices in ((False, fixed[j]), (True, extra.get(j, ()))):
                if only_extra and not changed and not new and k == len(bins)-1:
                    continue
                for mask in choices:
                    if not used & mask:
                        for tail in visit(k+1, used | mask, changed or new):
                            tail[j] = mask
                            yield tail
        yield from visit(0, 0, False)

    def check(w, x):
        q = Fraction(d + x, D)
        for j, mask in w.items():
            total = sum(x if i == 19 else marked[i]*q if i in marked else plain[i]
                        for i in ids(mask))
            require(total == (reverse2*q if j == 2 else targets[j]), "Bad cover")

    generic = list(covers({}))
    print("Fixed subsets", {j:len(fixed[j]) for j in bins}, "generic", len(generic))
    for w in generic:
        check(w, 45)
        check(w, 62)
        if ids(w[1]) == [1,12,20] and ids(w[4]) == [6,9,13,18]:
            print("Universal", {j:ids(w[j]) for j in sorted(w)})
    counts = Counter()
    for x, options in sorted(special.items()):
        destinations = Counter()
        for w in covers(options, True):
            check(w, x)
            counts[x] += 1
            destinations[next(j for j in w if w[j] & X)] += 1
            if keep3 or (x == 45 and counts[x] == 1):
                print("Witness", x, "q", (d+x)/D, {j:ids(w[j]) for j in sorted(w)})
        if x in (45, 46, 47):
            destinations[2] += len(generic)
            print("x", x, "total", sum(destinations.values()), "o19", dict(destinations))
    print("Exceptional x and extra covers", len(counts), sum(counts.values()))
    short = [n for x,n in counts.items() if x <= 47]
    print("[45,47] exceptional x and extra covers", len(short), sum(short))
    if keep3:
        require(not generic and counts == {Fraction(93682,1599):1, 62:1}, "Four targets")
    else:
        require(len(generic) == 47 and [47+counts[x] for x in (45,46,47)] ==
                [130,113,120] and (len(short),sum(short)) == (48,1473), "Three targets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atf", type=Path)
    data = read_atf(parser.parse_args().atf)
    for mode in (True, False):
        solve(*data, keep3=mode)
