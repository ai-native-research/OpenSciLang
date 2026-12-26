"""Certify six one-sided bounds and the three global maxima. dainuofei, CC BY 4.0."""

import argparse
import csv
import sys
from pathlib import Path

from cert import orbits, step, witness
from line import (
    EPS,
    ETA,
    PAIRS,
    I,
    M,
    Q,
    Sample,
    State,
    decimal,
    dot,
    gauge,
    high,
    pair,
    require,
    up,
)
from refine import deviation, distance, refine, residual

HERE = Path(__file__).resolve().parent
FIELDS = ["20g", "sign", "index", "left", "right", "offset_times_1e44", "face"]
SAMPLES = (0, 10, 11)
SIGNS = (1, -1)


def other(a):
    k = a.data.k
    d = a.data
    rows = []
    totals = [Q(0)] * 4
    for i, orb in orbits().items():
        require(all(d.csv[q] == d.csv[i] and d.base[q] == d.base[i] for q in orb), "D4")
        j = min((j for j in I if d.base[j]), key=lambda j: sum(abs(gauge(a.y, a.a, j)[i])))
        y, _z, m, n, _dz, r, e = step(a, i, j)
        price = up(m * EPS + abs(dot(a.err, y)) + ETA * m)
        terms = (m, n, r, e)
        totals = [t + len(orb) * w for t, w in zip(totals, terms)]
        rows.append((i, j, len(orb), terms, price))
    T = d.T
    h = up(a.dist + EPS)
    g = a.gap
    L = distance(T, h, g)
    for _ in range(20):
        U = h + L * L * (1 + h)
        L = min(L, up(deviation(T, L, h, g, totals) + U * totals[1]))
        B = [p + residual(T, L, h, terms) for i, j, num, terms, p in rows]
        T = min(T, sum(row[2] * b for row, b in zip(rows, B)))
    print("base distance <=", decimal(T, 9), "tan <=", decimal(L, 12))
    print("  representative, multiplicity, upper bound")
    for (i, _, num, _, _), b in zip(rows, B):
        print(" ", PAIRS[i], num, decimal(b, 13))
    return max(b for row, b in zip(rows, B) if row[0] != high(k))


def read_models(path):
    """Read the fixed rational examples. Do not trust their signs or feasibility."""
    with path.open(newline="", encoding="utf-8") as src:
        reader = csv.reader(src)
        require(next(reader) == FIELDS, "header")
        rows = {}
        for item in reader:
            k, s, t, l, r, x, m = map(int, item)
            require(0 <= t < M and PAIRS[t] == (l, r) and (k, s, t) not in rows, "row")
            rows[k, s, t] = x, m
    require(set(rows) == {(k, s, t) for k in SAMPLES for s in SIGNS for t in I}, "keys")
    return rows


def study(a, rows):
    k = a.data.k
    print("20g =", k)
    other_bound = other(a)
    i = high(k)
    results = {}
    for s in SIGNS:
        f, j = pair(k, s)
        offset, aim = map(list, zip(*(rows[k, s, t] for t in I)))
        b = State(a.data, offset, a.vec).response()
        require(b.tau <= a.data.T and b.dist <= EPS, "infeasible")
        lines = [step(b, q, j) for q in I]
        results[s] = refine(b, f, j, aim, s, lines)
    require(max(other_bound, results[-1][1]) < results[1][0], "separation")
    multiplicity = len(orbits()[i]) * (2 if k == 0 else 1)
    require(multiplicity == 8, "symmetry")
    print(
        "maximum",
        PAIRS[i],
        "+",
        decimal(results[1][0], lower=True),
        decimal(results[1][1]),
        "models",
        multiplicity,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--propose", action="store_true", help="print examples as CSV instead of verifying"
    )
    parser.add_argument("--models", type=Path, default=HERE / "models.csv")
    args = parser.parse_args()
    if args.propose:
        out = csv.writer(sys.stdout, lineterminator="\n")
        out.writerow(FIELDS)
    else:
        rows = read_models(args.models)
    for k in SAMPLES:
        a = State(Sample(k), [0] * M).response()
        if args.propose:
            for s in SIGNS:
                b, _, _, aim = witness(a, s)
                for q, t in enumerate(PAIRS):
                    out.writerow([k, s, q, *t, b.offset[q], aim[q]])
        else:
            study(a, rows)
