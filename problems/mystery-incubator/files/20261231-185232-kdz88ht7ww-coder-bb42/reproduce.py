"""Python 3.8+, standard library. Run python reproduce.py [ATF].

Without ATF, replay the embedded transcript. Only a matching CDLI export
enables source verification and the retrospective obverse census.
"""
import re
import sys
from fractions import Fraction as F
from hashlib import sha256
from itertools import product

SHA = "43510fdb1b7f089788b13ad0b7046fa190840a95a6d2766a6ddebe62e6d715d2"
BUCKETS = {"P008002": 42, "P008138": 51, "P008697": 60, "P009279": 13}
# Basis order for formal linear combinations. Embedded N30D stays in the label.
SIGNS = ("N01", "N39B", "N24", "N30C")
WEIGHTS = (120, 24, 12, 4)

# Explicit transcription checks include prefixes, damaged signs and lost amounts.
EXPECTED = {
    "P008002": {
        "o5": "|M305+M324~c| M264~a# , 2(N01)",
        "o6": "M263~b , 2(N01)",
        "o7": "M297~b , 2(N39B) 2(N30C)",
        "o8": "M054#? M264~a , 2(N01)",
        "o9": "M297 , 1(N39B)",
    },
    "P008138": {
        "o2": "|M195+M057|# M149~a M320 x M312~f x M297~b# , 5(N01)",
        "o3": "|M343~h+M354| M305 M388 M347 M097~h M004 M218 M263 , 1(N01)",
        "o4": "|M039~ca+1(N30D)| , 5(N01)",
        "o5": "M066 M259# M332~d M218 M263~b , 1(N01)",
        "o6": "|M039~c+1(N30D)| , 5(N01)",
        "o7": "M103~1 M111~a#? M263~b , 1(N01)",
        "o8": "M036 , 5(N01)",
        "r1": "M297#? , 5(N01) 2(N39B) 1(N24) 2(N30C)#",
    },
    "P008697": {
        "o2": "|M157+X| M263# , 2(N01)",
        "o3": "M248~a M021 , 1(N30C)",
        "o4": "M036# , 1(N39B)",
        "o5": "x x , 2(N01)",
        "o6": "M219 M296 M057~a2 |M039~c+1(N30D)| , 5(N01)",
        "o8": "x M297 , [...]",
        "r1": "M297# , 2(N39B) 1(N24) 1(N30C)",
    },
    "P009279": {
        "o4": "x M263~b#? , 1(N01)",
        "o5": "M297 , 1(N39B)",
    },
}


def bucket_of(pid):
    return int(sha256(pid.encode()).hexdigest()[:8], 16) % 100


def census(raw):
    flags = str.maketrans("", "", "#?!")
    seen, marked, plain = set(), set(), set()
    for block in re.split(rb"(?m)^&", raw)[1:]:
        pid = block.split(None, 1)[0].decode("ascii")
        if bucket_of(pid) > 64:
            continue
        assert pid not in seen
        seen.add(pid)
        face = ""
        for line in block.decode().splitlines():
            if line.startswith("@") and not line.startswith("@column"):
                face = line.split()[0]
            if face != "@obverse" or not re.match(r"^\d", line):
                continue
            left, _, amount = line.translate(flags).partition(",")
            labels = left.split()[1:]
            if not labels:
                continue
            # An interrupted amount still qualifies for the compound screen.
            if labels[-1] == "|M039~c+1(N30D)|":
                marked.add(pid)
            if labels[-1] == "M263" and re.fullmatch(
                    r"(?:\d+\(N(?:01|14|34)\) *)+", amount.strip()):
                plain.add(pid)
    joint = marked & plain
    assert len(seen) == 1017 and len(plain) == 23
    print('Plain M263 with complete exterior count:', len(plain))
    assert marked == {"P008138", "P008512", "P008697"}
    assert joint == {"P008138", "P008697"}
    print("Retrospective tablets (buckets 0..64):", len(seen))
    print("Obverse terminal |M039~c+1(N30D)|:", len(marked), *sorted(marked))
    print("Also terminal plain M263 with complete count:", len(joint), *sorted(joint))


def read_rows(raw, pid):
    bucket = bucket_of(pid)
    assert bucket == BUCKETS[pid] <= 64
    match = re.search(rb"(?ms)^&" + pid.encode() + rb" .*?(?=^&|\Z)", raw)
    assert match, pid
    lines = match.group().decode().splitlines()
    print(lines[0].strip(), "bucket", bucket)
    rows = {}
    face = None
    for line in lines:
        line = line.strip()
        if line in ("@obverse", "@reverse"):
            face = line[1]
        elif line == "@top":
            break
        elif re.match(r"^\d+\. ", line):
            number, content = line.split(". ", 1)
            key = face + number
            assert key not in rows
            rows[key] = content
    if pid == "P008697":
        assert "o7" not in rows
    for key, expected in EXPECTED[pid].items():
        assert rows[key] == expected, (pid, key, rows[key])
        print(" ", key, rows[key])
    return rows


def count(row):
    return int(re.fullmatch(r"(\d+)\(N01\)", row.split(", ")[1])[1])


def capacity(row):
    field = row.split(", ")[1]
    assert re.fullmatch(r"(?:\d+\(N\w+\)#? *)+", field)
    terms = [F(0)] * len(SIGNS)
    for n, sign in re.findall(r"(\d+)\((N\w+)\)", field):
        terms[SIGNS.index(sign)] += int(n)
    return tuple(terms)


def combine(*terms):
    return tuple(sum(k * vector[i] for k, vector in terms) for i in range(4))


def ticks(vector):
    return sum(k * weight for k, weight in zip(vector, WEIGHTS))


def accounts(A, H, K, rival):
    assert [count(A[k]) for k in ("o5", "o6", "o8")] == [2, 2, 2]
    assert [count(H["o" + str(i)]) for i in range(3, 9)] == [1, 5] * 3
    assert [count(K[k]) for k in ("o2", "o5", "o6")] == [2, 2, 5]
    a = combine((F(1, 2), capacity(A["o9"])))
    b = combine((F(1, 2), capacity(A["o7"])), (-1, a))
    h = combine((1, capacity(H["r1"])), (-1, capacity(H["o2"])), (-2, b))
    k = combine((1, capacity(K["r1"])), (-1, capacity(K["o3"])),
                (-1, capacity(K["o4"])))
    assert b == (0, F(1, 2), 0, 1)
    assert h == k == (0, 1, 1, 0)
    print("B = N39B. a = B/2, b = B/2 + N30C, H = K = B + N24")
    assert (ticks(a), ticks(b), ticks(h)) == (12, 16, 36)
    total = ticks(capacity(K["r1"]))
    third, fourth = (ticks(capacity(K[key])) for key in ("o3", "o4"))
    print("a, b =", ticks(a), ticks(b))
    print("H =", ticks(capacity(H["r1"])), "-", ticks(capacity(H["o2"])),
          "- 2 *", ticks(b), "=", ticks(h))
    print("K =", total, "-", third, "-", fourth, "=", ticks(k))
    alternative = ticks(capacity(rival["o5"])) / count(rival["o4"])
    assert alternative == 24 != ticks(b)
    print("P009279 only if flagged singleton exhausts o5: b =", alternative)

    # Relax only the equal M264~a rate across the two prefixes.
    a5, a8, b_alt, x, u, d, c, L = 13, 12, 15, 13, 1, 2, 2, 0
    assert 2*a5 + 2*b_alt == ticks(capacity(A["o7"])) == 56
    assert 2*a8 == ticks(capacity(A["o9"])) == 24
    after_o2 = ticks(capacity(H["r1"])) - ticks(capacity(H["o2"]))
    assert 2*b_alt + x + 5*(u+d+c) == after_o2 == 68
    assert 2*x + 5*d + L == ticks(k) == 36
    print("Prefix countermodel (a5 a8 b x u d c L):", a5, a8, b_alt, x, u, d, c, L)
    return ticks(h), ticks(b), total, third, fourth


def check_models(R, b, total, third, fourth):
    def spare(x, u, d, c):
        assert min(x, u, d, c) > 0 and x + 5 * (u + d + c) == R
        L = R - 2 * x - 5 * d
        assert L == 5 * (u + c) - x
        return L

    # Each individual positive integer rate is bounded by (R-1)//5.
    groups = {}
    for u, d, c in product(range(1, (R - 1) // 5 + 1), repeat=3):
        x = R - 5 * (u + d + c)
        if x > 0:
            L = spare(x, u, d, c)
            if L >= 0:
                groups.setdefault(x, []).append((u, d, c, L))
    summary = {x: (len(rows), sorted({r[3] for r in rows}))
               for x, rows in groups.items()}
    assert summary == {1: (15, [9, 14, 19, 24, 29]),
                       6: (10, [4, 9, 14, 19]), 11: (5, [4, 9])}
    print("x | ordered triples | distinct L")
    for x in sorted(summary):
        n, values = summary[x]
        print(x, n, " ".join(map(str, values)), sep=" | ")
    print("total", sum(map(len, groups.values())))
    assert spare(11, 2, 2, 1) == 4
    print("Shared M264~a rate: x | u | d | c | L | triples")
    for x, u, d, c, L in [(1, 1, 5, 1, 9), (6, 2, 2, 2, 14), (11, 2, 2, 1, 4)]:
        assert (u, d, c, L) in groups[x]
        print(x, u, d, c, L, len(groups[x]), sep=" | ")
    print("examples x u d c L")
    for rates, expected in [
        ((b, 1, 1, 2), -1),
        ((b, F(4, 5), F(4, 5), F(12, 5)), 0),
        ((b, F(6, 5), F(4, 5), 2), 0),
        ((b, F(3, 2), F(1, 2), 2), F(3, 2)),
    ]:
        L = spare(*rates)
        assert L == expected
        print(*rates, L)
    used = third + fourth + 2 * b + 5
    assert (used, total) == (65, 64)
    print("pooled (1,1,2) used", used, "against", total)
    for label, drop, expected in [("none", 0, -1), ("o3", third, 3),
                                  ("o4", fourth, 23), ("both", third + fourth, 27)]:
        assert total - used + drop == expected
        print("drop", label, "L =", total - used + drop)


def main():
    if not __debug__:
        sys.exit("Run without -O or -OO to enable verification.")
    if len(sys.argv) == 1:
        print("OFFLINE: embedded EXPECTED transcript only. No ATF verification or census.")
        records = EXPECTED
        for pid, rows in records.items():
            print(pid)
            for key, row in rows.items():
                print(" ", key, row)
    elif len(sys.argv) == 2:
        with open(sys.argv[1], "rb") as source:
            raw = source.read()
        digest = sha256(raw).hexdigest()
        assert digest == SHA, "Unexpected starter SHA-256: " + digest
        records = {pid: read_rows(raw, pid) for pid in BUCKETS}
        print("ATF VERIFIED: selected rows and SHA-256", digest)
        census(raw)
    else:
        sys.exit("Usage: python reproduce.py [ATF]")
    results = accounts(records["P008002"], records["P008138"],
                       records["P008697"], records["P009279"])
    check_models(*results)


if __name__ == "__main__":
    main()

