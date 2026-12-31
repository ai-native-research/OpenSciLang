"""Python 3.9+ and openpyxl. Print a CSV audit to stdout."""
import csv
import hashlib
import math
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
from statistics import mean

from openpyxl import load_workbook

FILE = "pnas.1904690116.sd01.xlsx"
SHA = "01189e1107701395c0b992f8a56296e3d98e18e8538fc7b6f7a8fd074f7ac7cf"
FLAGS = "L461 L468 L469 L472 L514 L634".split()


def read(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Dataset S1 SHA-256 mismatch")
    sheet = load_workbook(path, data_only=True)["2016 Orientation and Egg Count"]

    def females(start, end):
        rows = sheet.iter_rows(min_row=start, max_row=end, max_col=7, values_only=True)
        return {name: (None if eggs in (None, "-") else int(eggs),
                       -math.cos(math.radians(angle)), r)
                for name, angle, r, _, _, eggs, sex in rows if sex == "F"}

    b, c = females(23, 47), females(64, 77)
    assert (len(b), len(c)) == (18, 13) and set(FLAGS) <= b.keys() | c.keys()
    assert {i for i, (x, _, _) in {**b, **c}.items() if x is None} == {"L625", "L548", "L644"}
    return b, c


def ceiling(b, c, target, error, up):
    # Jointly most favorable endpoints. One beyond all measured intervals suffices.
    top = max(x for x in b + c if x is not None) + error + 1

    def endpoint(xs, high):
        return [(top if high else 0) if x is None else
                (x + error if high else max(0, x - error)) for x in xs]

    B, C = endpoint(b, up), endpoint(c, not up)

    def score(xs, t):
        return 2 * sum((x >= t) == up for x in xs) / len(xs) - 1

    vertices = sorted({(score(C, t), score(B, t)) for t in set(B + C + [top + 1, 0])})
    # In signed coordinates, intersect each chord with C = target.
    best = binary = -1
    for (x, y), (u, v) in combinations(vertices, 2):
        if x <= target <= u and x < u:
            value = y + (target - x) * (v - y) / (u - x)
            best = max(best, value)
            if x == y == -1 or u == v == 1:
                binary = max(binary, value)
    return best, binary


def witness(b, c, B, C):
    # Hypothetically put all missing counts at zero.
    support = {x or 0 for x in b}
    k = sum((x or 0) in support for x in c)
    other = (len(c) * C - k * B) / (len(c) - k)

    def f(x):
        return B if (x or 0) in support else other

    assert k == 6 and -1 <= f(2) < f(0) == f(7) <= 1
    for xs, target in [(b, B), (c, C)]:
        assert abs(mean(map(f, xs)) - target) < 1e-12


def check_cuts(b, c, B, C):
    measured = [[x for x in xs if x is not None] for xs in (b, c)]
    mb, mc = measured
    assert (len(mb), len(mc), mb.count(0), mc.count(0)) == (16, 12, 7, 4)
    # These cuts include both constant steps and every distinct measured tail.
    for t in {0, *(x + 1 for x in mb + mc)}:
        delta = sum(x >= t for x in mb) - sum(x >= t for x in mc)
        assert 0 <= delta <= 4
        # One missing C and two missing B can move delta by -1 through +2.
        # Reversing the signed step negates its difference of group sums.
        for d in (delta - 1, delta + 2):
            assert abs(2 * d - (18 - 13)) <= 7
    assert 18 * B - 13 * C > 7


def seven_flip_witness(b, c, B, C):
    # Leave positives unchanged. Assign missing B to 1 and missing C to 0.
    bs = [x or 1 for x in b]
    cs = [x or 0 for x in c]
    assert b.count(0) == 7 and min(bs) == 1 and cs.count(0) == 5
    high, target = Fraction(B), Fraction(C)
    low = (13 * target - 8 * high) / 5
    assert -1 <= low < high <= 1
    for xs, expected in ((bs, high), (cs, target)):
        assert mean(high if x >= 1 else low for x in xs) == expected


def minimum_flips(b, c, B, C):
    # For an increasing score all B zeros are interchangeable. Keep missing
    # counts free for ceiling(), which takes their favorable endpoints.
    zeros = b.count(0)
    rest = [None if x is None else x + 1 for x in b if x != 0]
    cs = [None if x is None else max(0, x - 1) for x in c]
    feasible = []
    for j in range(zeros + 1):
        bs = [1] * j + [0] * (zeros - j) + rest
        bound, _ = ceiling(bs, cs, C, 0, True)
        assert abs(B - bound) > 1e-12
        if B <= bound:
            feasible.append(j)
    assert feasible and feasible == list(range(feasible[0], zeros + 1))
    return feasible[0]


def main(path):
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions")
    groups = read(path)
    positive = [(s, r) for x, s, r in groups[0].values() if x is not None and x > 0]
    assert len(positive) == 9 and all(s > 0 and s * r > 0 for s, r in positive)
    minima = {"weighted": Counter(), "unit": Counter()}
    gaps = {}
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("excluded,projection,direction,error,B,C,ceiling,binary,shortfall,compatible".split(","))
    for bits in product([False, True], repeat=len(FLAGS)):
        drop = [i for i, flag in zip(FLAGS, bits) if flag]
        b, c = [[row for i, row in g.items() if i not in drop] for g in groups]
        counts = [[x for x, _, _ in g] for g in (b, c)]
        for mode in ("weighted", "unit"):
            B, C = [mean(s * r if mode == "weighted" else s for _, s, r in g) for g in (b, c)]
            assert B > C
            flips = minimum_flips(*counts, B, C)
            minima[mode][flips] += 1
            if not drop:
                assert flips == (5 if mode == "weighted" else 6)
                check_cuts(*counts, B, C)
                seven_flip_witness(*counts, B, C)
                witness(*counts, B, C)
            for up in (True, False):
                limit = 1 if drop else max(x for xs in counts for x in xs if x is not None) + 1
                for d in range(limit + 1):
                    bound, binary = ceiling(*counts, C, d, up)
                    ok = B <= bound + 1e-12
                    if d == 0:
                        assert not ok
                        key = (mode, up)
                        gaps[key] = min(gaps.get(key, math.inf), B - bound)
                    if d == 1 and up:
                        assert ok
                    out.writerow(["+".join(drop) or "none", mode, "up" if up else "down", d,
                                  B, C, bound, binary, B - bound, int(ok)])
                    if not drop and d >= 1 and B <= binary + 1e-12:
                        break
                if not drop:
                    assert B <= binary + 1e-12
    assert minima["weighted"] == {3: 8, 4: 36, 5: 20}
    assert minima["unit"] == {4: 16, 5: 32, 6: 16}
    assert {key: round(value, 6) for key, value in gaps.items()} == {
        ("weighted", True): 0.118808, ("weighted", False): 0.047788,
        ("unit", True): 0.224339, ("unit", False): 0.120216,
    }


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name(FILE))

