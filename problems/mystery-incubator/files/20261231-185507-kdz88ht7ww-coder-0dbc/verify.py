"""Check Zeh Data S1 with Python 3. Run python verify.py INPUT.csv > output.txt"""
import argparse
import csv
import hashlib
import io
from collections import Counter, defaultdict
from datetime import datetime
from fractions import Fraction
from itertools import combinations
from pathlib import Path

SHA256 = "ae64402df52eeb34d2c7426ac05691cef7495fe1b5594c57f3000a809a57dcf9"
# First index, number of trailing onsets to drop, bin width in minutes.
TESTS = {"a": (0, 0, 1), "b": (1, 0, 1), "c": (1, 1, 1), "d": (1, 1, 2)}


def runs(rows, dedup=False):
    tags = defaultdict(list)
    last = {}
    removed = 0
    for n, row in enumerate(rows, 1):
        if dedup and n > 1 and row == rows[n - 2]:
            removed += 1
            continue
        tag, stamp, _, theme, _ = row
        dt = datetime.strptime(stamp, "%m/%d/%Y %H:%M")
        t = dt.toordinal() * 1440 + dt.hour * 60 + dt.minute
        if t < last.get(tag, t):
            raise ValueError(f"Time reversal at data row {n}")
        last[tag] = t
        a = tags[tag]
        if not a or a[-1][0] != theme:
            a.append((theme, t, n))
    return tags, removed


def cycles(a):
    fives = [i for i, run in enumerate(a) if run[0] == "5"]
    for i in fives:
        if i + 1 == len(a) or a[i + 1][0] != "1":
            raise ValueError(f"No 1 after the 5 at row {a[i][2]}")
    result = []
    for p, q in zip(fives, fives[1:]):
        word, times, rows = zip(*a[p + 1:q + 1])
        if "NA" in word or "" in word:
            raise ValueError(f"Missing theme in rows {rows}")
        result.append((word, tuple(t - times[0] for t in times), rows))
    return len(fives), result


def bounds(x, y, first, drop, width):
    # A common intercept requires |dy - slope*dx| < width*(1 + slope).
    low, high = Fraction(0), float("inf")
    left, right = "positive slope", "unbounded"
    for i, j in combinations(range(first, len(x) - drop), 2):
        dx, dy = x[j] - x[i], y[j] - y[i]
        lower = Fraction(dy - width, dx + width)
        if lower > low:
            low, left = lower, (i + 1, j + 1)
        if dx > width:
            upper = Fraction(dy + width, dx - width)
            if upper < high:
                high, right = upper, (i + 1, j + 1)
    return low, high, left, right


def main(path):
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != SHA256:
        raise ValueError(f"Expected Zeh S1 SHA256 {SHA256}, got {digest}")
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""))
    if next(reader) != ["tagid", "datetime", "Depth", "theme", "label"]:
        raise ValueError("Unexpected header")
    rows = list(reader)
    if len(rows) != 27441:
        raise ValueError(f"Expected 27441 data rows, got {len(rows)}")
    tags, _ = runs(rows)
    clean, removed = runs(rows, True)
    if tags != clean:
        raise ValueError("Removing adjacent duplicates changed run onsets")
    blocks = {tag: cycles(a) for tag, a in tags.items()}
    print("Zeh S1 SHA256", digest)
    print(len(rows), "data rows.", removed, "adjacent duplicates removed with identical runs.")
    print(sum(n for n, _ in blocks.values()), "runs of 5, all followed by 1. No NA in cycles.")
    print("Rows start at 1 after the header. Minutes are relative to the first 1.")
    print("a = all, b = omit first 1, c = omit first 1 and last 5, d = c with 2-minute bins.")
    print("Bound witnesses are positions starting at 1 in the full vectors.")
    summary = []
    total = Counter()
    for tag, (n, items) in blocks.items():
        print(f"\n{tag} ({n} runs of 5)")
        counts = Counter()
        for k, (word, times, ids) in enumerate(items, 1):
            print(f"  Cycle {k}  themes {word}  minutes {times}  rows {ids}")
        for (i, (w, x, _)), (j, (v, y, _)) in combinations(enumerate(items, 1), 2):
            if w != v:
                continue
            print(f"  Pair {i}, {j}")
            counts["pairs"] += 1
            for name, args in TESTS.items():
                low, high, left, right = bounds(x, y, *args)
                sign = "<" if low < high else "=" if low == high else ">"
                counts[name, sign] += 1
                print(f"    {name}  slope > {low} at {left}, slope < {high} at {right}"
                      f"  L{sign}U  gap L-U = {low - high}")
        counts["cycles"] = len(items)
        summary.append((tag, counts))
        total.update(counts)

    print("\nEach test shows L<U (possible) / L=U (fails) / L>U (fails).")
    print("Tag         cycles pairs       a       b       c       d")
    for tag, counts in summary + [("Total", total)]:
        cells = ["/".join(str(counts[name, s]) for s in "<=>") for name in TESTS]
        print(f"{tag:11} {counts['cycles']:6} {counts['pairs']:5}", *(c.rjust(7) for c in cells))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Check exact affine timing bounds on Zeh S1.")
    parser.add_argument("csv", type=Path, help="original Data S1 CSV")
    main(parser.parse_args().csv)
