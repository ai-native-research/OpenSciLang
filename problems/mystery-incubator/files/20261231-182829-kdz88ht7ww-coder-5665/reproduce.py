"""P008349 (MDP 17, 151). Python 3.8+, standard library, offline.

python reproduce.py             replay the transcribed numerical premises
python reproduce.py FILE        also verify the corpus or P008349 ATF record

Trial scale only. # marks damage, ? uncertainty, [] restoration, [...] loss.
o10 has #?, r2 has #. Ignore o1 (header), r1 (lost), and all labels,
including the restored o14 label. Replace o13 [1(N01)] with arbitrary x > 0.
"""
import argparse
import hashlib
import re
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

SHA = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
ROW_SHA = "5726ddbae42d71e84daecbd13adc55308f5ad37c9e83da318d0d25517d42aa48"
ID = b"P008349"
OBVERSE = """4(N01) 1(N08A) 2(N30C) 1(N01) 1(N01) 2(N01) 1(N01)
4(N01) 1(N08A)#? 2(N30C) 1(N01) [1(N01)] 2(N01) 1(N01)""".split()
SUFFIX = "2(N01) 2(N01) 4(N01) 2(N01)".split()


def check(ok, message):
    if not ok:
        raise SystemExit(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(path):
    data = path.read_bytes()
    hits = list(re.finditer(rb"(?m)^&" + ID + rb"(?= )", data))
    check(len(hits) == 1, "Expected one P008349 record")
    block = data[hits[0].end():].partition(b"\n&")[0]
    lines = [s.strip() for s in block.splitlines() if s.strip() and not s.startswith(b"#")]
    check(sha(b"\n".join(lines)) == ROW_SHA, "P008349 raw row digest mismatch")
    rows = {}
    for line in lines:
        if line in (b"@obverse", b"@reverse"):
            face = chr(line[1])
        elif line[:1].isdigit():
            number, body = line.decode().split(". ", 1)
            rows[face + number] = body.split(",")[1].strip()
    check([rows["o%d" % i] for i in range(2, 16)] == OBVERSE, "Obverse mismatch")
    check([rows["r%d" % i] for i in range(3, 7)] == SUFFIX, "Reverse mismatch")
    print("Verified", "corpus SHA-256 and rows" if sha(data) == SHA else
          "P008349 rows only (whole file differs)", ROW_SHA)
    return rows


def amount(token):
    match = re.fullmatch(r"(\d+)\((N01|N08A|N30C)\)[#?]*", token)
    check(match, "Unexpected numeral " + token)
    return F(int(match[1]), {"N01": 1, "N08A": 2, "N30C": 30}[match[2]])


def enumerate_groups(source, targets, widths):
    # Combinations count each unordered group once. Equal targets remain distinct.
    options = {t: [] for t in targets}
    for width in widths:
        for group in combinations(source, width):
            known = sum(source[i] for i in group if i != 13)
            mask = sum(1 << i for i in group)
            for t in options:
                if 13 in group and known < t:
                    options[t].append((mask, group, t - known))
                elif 13 not in group and known == t:
                    options[t].append((mask, group, None))

    def visit(used, groups, x):
        if len(groups) == len(targets):
            yield groups, x
            return
        for mask, group, residual in options[targets[len(groups)]]:
            if not used & mask:
                yield from visit(used | mask, groups + (group,),
                                 x if residual is None else residual)

    return list(visit(0, (), None))



def masked(source, suffix):
    # Exhaust r3-r6 first. A free x would allow unbounded integers with o13.
    tails = enumerate_groups(source, suffix, (2,))
    check(all(x is not None for _, x in tails), "Unbounded branch with unused o13")
    spectrum = defaultdict(list)
    for groups, x in tails:
        used = set().union(*groups)
        for i, j in combinations(sorted(source.keys() - used), 2):
            total = source[i] + source[j]
            if total > 0 and total.denominator == 1:
                spectrum[int(total)].append((((i, j),) + groups, x))
    check(len(tails) == 450, "Unexpected suffix count")
    print("Masked r3-r6 allocations", len(tails), "all use o13")
    return spectrum


def counts(solutions):
    cross = [g for g, x in solutions if all(i < 9 <= j for i, j in g)]
    ordered = [g for g in cross if all(i < k and j < l
               for (i, j), (k, l) in zip(g, g[1:]))]
    return len(solutions), len(cross), len(ordered)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("atf", nargs="?", type=Path)
    path = parser.parse_args().atf
    bucket = int(sha(ID)[:8], 16) % 100
    check(bucket < 65, "Reserved bucket")
    print("P008349 retrospective bucket", bucket)
    rows = verify(path) if path else None
    if rows is None:
        print("Embedded transcription only. No source verification.")
    source = {i: None if i == 13 else amount(t) for i, t in enumerate(OBVERSE, 2)}
    suffix = tuple(map(amount, SUFFIX))
    spectrum = masked(source, suffix)
    print("r2 | all pairs | cross-block | increasing cross-block | x counts | example")
    for t, solutions in sorted(spectrum.items()):
        print(t, *counts(solutions), dict(Counter(str(x) for _, x in solutions)), solutions[0])
    check({t: counts(s) for t, s in spectrum.items()} == {
        1: (270, 72, 1), 5: (720, 72, 0), 8: (450, 108, 1)
    }, "Unexpected integer spectrum or counts")

    # Reveal the damaged target only after projection. Independently replay it.
    observed = "1(N01)#"
    check(rows is None or rows["r2"] == observed, "r2 transcription mismatch")
    targets = (amount(observed),) + suffix
    pairs = enumerate_groups(source, targets, (2,))
    check(Counter(pairs) == Counter(spectrum[targets[0]]), "Replay mismatch")
    check(counts(pairs) == (270, 72, 1), "Unexpected pair counts")
    check(all(g[0] == (3, 10) and g[3] == (7, 14) for g, _ in pairs),
          "Forced memberships failed")
    check(Counter(x for _, x in pairs) == {1: 90, F(29, 15): 180}, "Unexpected x")
    print("Revealed", observed, "forces (3,10) at r2 and (7,14) at r5 under pairs")
    for name, widths, expected, witness, value in [
        ("singletons allowed", (1, 2), 16746, ((5,), (7,), (14,), (2,), (6, 13)), F(1)),
        ("triples allowed", (2, 3), 810, ((4, 13), (5, 6), (8, 12), (7, 14), (3, 10, 15)), F(14, 15)),
    ]:
        solutions = enumerate_groups(source, targets, widths)
        check(len(solutions) == expected, "Unexpected relaxed count")
        check((witness, value) in solutions and witness[0] != (3, 10),
              "Missing counterexample")
        print(name, len(solutions), "counterexample r2-r6", witness, "x =", value)


if __name__ == "__main__":
    main()

