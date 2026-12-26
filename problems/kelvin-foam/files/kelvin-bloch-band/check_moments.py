"""Separate rational recomputation from the author's three saved arc outputs.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. Follows the internal
review's midpoint and bisection checks. No project or numerical library
imports. The physical enclosures on the individual arcs remain inputs.
"""

import gzip
import json
import sys
from bisect import bisect_right
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise
from math import ceil, floor
from pathlib import Path

BASE = Path(__file__).resolve().parent
S = 1 << 42
EPS = Q(1, 1 << 52)
TOP = Q(43, 10000)
Y = EPS / Q(6, 1000)


def root():
    """Adjacent dyadics bracketing Y^(1/25)."""
    unit = 1 << 112
    a, b = 0, unit
    while a + 1 < b:
        t = (a + b) // 2
        if t**25 * Y.denominator <= Y.numerator * unit**25:
            a = t
        else:
            b = t
    assert Q(a, unit) ** 25 <= Y < Q(b, unit) ** 25
    return Q(a, unit), Q(b, unit)


def tail(j, p):
    lo = hi = Q(0)
    for i, b in enumerate(((1,), (1, -2), (1, -4, 4))[j]):
        power = 25 * (i + 1) - 9 * p
        ends = [Q(25 * b, power) * (-TOP) ** p * r**power for r in root()]
        lo += min(ends)
        hi += max(ends)
    return lo, hi


def indices(family, table, nodes):
    knots = [Q(a[0]) * Q(2) ** a[1] for a in table]
    assert knots[0] == 0 and knots[-1] == 1
    for x, y in pairwise(knots):
        assert x < y
        d = 1 - y if family == "12" else min(x, 1 - y)
        if not d:
            assert y - x == EPS
            yield x, y, True
            continue
        n = max(ceil(8192 * (y - x)), ceil(128 * (y - x) / d))
        grid = {x + (y - x) * Q(i, n) for i in range(n + 1)}
        grid.update(z for z in nodes if x < z < y)
        for a, b in pairwise(sorted(grid)):
            yield a, b, False


def check_family(family, names, table, nodes, book, digest):
    with gzip.open(BASE / (family + ".jsonl.gz"), "rb") as f:
        data = f.read(4_000_001)
    assert len(data) <= 4_000_000 and sha256(data).hexdigest() == digest
    integral = {(s, i): [Q(0)] * 7 for s in names for i in range(20)}
    square = {k: Q(0) for k in integral}
    tips = set()
    regular = 0
    grid = indices(family, table, nodes)
    for line, (a, b, is_tail) in zip(data.splitlines(), grid, strict=True):
        u, v, qs, speed = json.loads(line)
        assert Q(u) == a and Q(v) == b
        i = bisect_right(nodes, (a + b) / 2) - 1
        length = nodes[i + 1] - nodes[i]
        assert nodes[i] <= a < b <= nodes[i + 1]
        if is_tail:
            assert not qs and not speed and b - a == EPS and i not in tips
            assert length == Q(".006")
            tips.add(i)
            continue
        regular += 1
        assert set(qs) == set(names) and 1 << 38 < speed <= 1 << 40
        cycle = names if family == "48" else (names[0], names[0], names[1])
        assert sum(qs[s][0] for s in cycle) <= 0 <= sum(qs[s][1] for s in cycle)
        left, right = (a - nodes[i]) / length, (b - nodes[i]) / length
        if i == 19:
            left, right = 1 - right, 1 - left
        odd_mean = 1 - left - right
        moment = (1, odd_mean, odd_mean**2 + (right - left) ** 2 / 3)
        for s, (l, h) in qs.items():
            assert l <= h
            lower = Q(l, 1 << 40)
            row = integral[s, i]
            for j, value in enumerate(moment):
                z = (b - a) * lower * value
                row[j] += z
                row[3 + j] += z * lower * length
            row[6] += (b - a) * Q(h, 1 << 40)
            terminal = i == 19 or (i == 0 and family != "12")
            if lower < 0:
                w = (length * lower) ** 2 * (right if terminal else 1)
                square[s, i] = max(square[s, i], w)
    assert tips == ({19} if family == "12" else {0, 19})
    for key, row in integral.items():
        expected, cost = book.pop(key)
        assert len(expected) == 7
        is_tip = key[1] in tips
        for j, z in enumerate(row):
            x = y = z
            if is_tip:
                lo, hi = tail(j % 3, 1 + j // 3) if j < 6 else tail(0, 1)
                x += lo if j < 6 else -hi
                y += hi if j < 6 else -lo
            l, h = expected[j]
            assert floor(S * x) == floor(S * y) == l + 2
            assert ceil(S * x) == ceil(S * y) == h - 2
            # Negative controls: reversed odd moment and repeated width.
            if j == 1:
                assert -S * x < l or -S * y > h
            if j == 0:
                width = nodes[key[1] + 1] - nodes[key[1]]
                assert S * y * width < l or S * x * width > h
        for r in root():
            q2 = square[key]
            if is_tip:
                q2 = max(q2, TOP**2 * r**7)
            # Compare squares to cover an exactly integral rounded cost.
            if q2 == 0:
                assert cost == 2
            else:
                assert (cost - 3) ** 2 < q2 * S * S <= (cost - 2) ** 2 and cost >= 3
    print(family, "regular, tails, rows", regular, len(tips), len(integral))
    return regular, len(tips)


def main(folder):
    payload = (folder / "research_v2/goal_b/goal_b_coercivity_cert.json").read_bytes()
    assert (
        sha256(payload).hexdigest()
        == "1a70abe424ed1fc6c62d67a3ddcd033a5ab9e1552e4cf2f7859cec071e2584bc"
    )
    cert = json.loads(payload)
    nodes = list(map(Q, cert["knots"]))
    assert len(nodes) == 21 and nodes[0] == 0 and nodes[-1] == 1
    assert all(a < b for a, b in pairwise(nodes))
    rel = "research_v2/cert/c1_curves_cert.json"
    raw = (folder / rel).read_bytes()
    assert sha256(raw).hexdigest() == cert["pins"][rel]
    tables = json.loads(raw)["tables"]
    hashes = {
        t[0]: t[1]
        for line in (BASE / "curves.txt").read_text().splitlines()
        if len(t := line.split()) == 2 and len(t[1]) == 64
    }
    raw = (BASE / "moments.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "795965bf7bdccf99efe8598089eb106f765c771a86bf478e2418afd9787baf2f"
    )
    rows = json.loads(raw)
    book = {(s, i): (z, c) for s, i, z, c in rows}
    assert len(book) == len(rows) == 140
    totals = [
        check_family(k, names, tables[k], nodes, book, hashes[k])
        for k, names in [
            ("48", ("a", "b", "2")),
            ("24", ("24", "flat24")),
            ("12", ("12", "flat12")),
        ]
    ]
    assert not book and list(map(sum, zip(*totals))) == [47356, 5]
    print("tail a0, b0 in grid units", *(float(S * tail(0, p)[0]) for p in (1, 2)))
    print("PASS: 980 intervals, 140 costs. Both negative controls fail on all 140 rows")


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("run without -O: check_moments.py ROOT")
    main(Path(sys.argv[1]))
