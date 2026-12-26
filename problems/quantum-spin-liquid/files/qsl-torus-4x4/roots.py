"""Independent checks of four selected branches using only Python's standard library.
Highest-weight spaces and integer characteristic polynomials. dainuofei, CC BY 4.0.
The full-space exclusion and interval coverage are separate checks in run.py.
"""

import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, lcm
from operator import mul
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O.")

SITES = tuple(range(16))


def group(label):
    # X is represented by (0,pi); its point stabilizer omits x,y exchanges.
    for dx, dy, rx, ry, xy in product(
        range(4), range(4), (1, -1), (1, -1), range(1 if label == "X" else 2)
    ):
        parity = {"G": 0, "B": xy, "M": dx + dy, "X": dy}[label]
        p = []
        for i in SITES:
            x, y = i % 4, i // 4
            if xy:
                x, y = y, x
            p.append((dx + rx * x) % 4 + 4 * ((dy + ry * y) % 4))
        yield p, (-1) ** parity


def orbits(label, m):
    actions = list(group(label))
    assert len({tuple(p) for p, s in actions}) == (64 if label == "X" else 128)
    for p, s in actions:
        assert sorted(p) == list(SITES)
        for edges in bonds():
            assert {frozenset((p[i], p[j])) for i, j in edges} == set(map(frozenset, edges))
    index = {}
    reps = []
    for v in combinations(SITES, m):
        if v in index:
            continue
        signs = {}
        valid = True
        for perm, s in actions:
            z = tuple(sorted(perm[i] for i in v))
            if z in signs and signs[z] != s:
                valid = False
            signs[z] = s
        if valid:
            reps.append(v)
        assert signs[v] == 1 or not valid
        assert not any(z in index for z in signs)
        index.update({z: s * len(reps) if valid else 0 for z, s in signs.items()})
    assert len(index) == comb(16, m)
    return reps, index


def raising(index, n, m):
    # Rows of the total raising operator on orbit amplitudes.
    rows = set()
    for w in combinations(SITES, m - 1):
        row = [0] * n
        for i in SITES:
            if i not in w:
                k = index[tuple(sorted((*w, i)))]
                if k:
                    row[abs(k) - 1] += 1 if k > 0 else -1
        if any(row):
            if next(x for x in row if x) < 0:
                row = [-x for x in row]
            rows.add(tuple(row))
    return sorted(rows)


def kernel(rows):
    # Fraction-free row elimination with primitive pivot rows.
    A = list(rows)
    n = len(A[0])
    pivots = []
    for j in range(n):
        i = len(pivots)
        k = next((k for k in range(i, len(A)) if A[k][j]), None)
        if k is None:
            continue
        A[i], A[k] = A[k], A[i]
        pivots.append(j)
        p = A[i][j]
        for r, row in enumerate(A):
            if r == i or not row[j]:
                continue
            q = row[j]
            new = [p * x - q * y for x, y in zip(row, A[i])]
            g = gcd(*new)
            A[r] = [x // g for x in new] if g else new
    assert all(not any(row) for row in A[len(pivots) :])
    assert all(A[i][j] and all(not A[i][k] for k in pivots if k != j) for i, j in enumerate(pivots))
    free = [j for j in range(n) if j not in pivots]
    d = lcm(*(A[i][j] for i, j in enumerate(pivots)))
    Q = [[int(j == f) * d for f in free] for j in range(n)]
    for i, j in enumerate(pivots):
        Q[j] = [-A[i][f] * (d // A[i][j]) for f in free]
    for row in rows:
        support = [(x, R) for x, R in zip(row, Q) if x]
        assert all(sum(x * R[j] for x, R in support) == 0 for j in range(len(free)))
    return Q, free, d


def block(label):
    m = 8 if label in ("G", "B") else 7
    reps, index = orbits(label, m)
    rows = raising(index, len(reps), m)
    Q, free, d = kernel(rows)
    print(label, "orbit amplitudes", len(reps), "spin dimension", len(free), "multiplier", 4 * d)
    assert len(free) == {"G": 31, "B": 27, "M": 35, "X": 60}[label]
    H, J = (restrict(edges, reps, index, Q, free, d) for edges in bonds())
    # Orbit multiplicities give a positive Gram matrix on the kernel.
    counts = [0] * len(reps)
    for k in index.values():
        if k:
            counts[abs(k) - 1] += 1
    assert min(counts) > 0
    gram = [[sum(c * x * y for c, x, y in zip(counts, v, w)) for v in zip(*Q)] for w in zip(*Q)]
    for R in H, J:
        form = [[sum(map(mul, r, c)) for c in zip(*R)] for r in gram]
        assert form == list(map(list, zip(*form)))
    return H, J, 4 * d


def bonds():
    nn, diag = [], []
    for x, y in product(range(4), repeat=2):
        a, b = x + 4 * y, (x + 1) % 4 + 4 * y
        c, d = (a + 4) % 16, (b + 4) % 16
        nn.extend([(a, b), (a, c)])
        diag.extend([(a, d), (b, c)])
    assert len(set(map(frozenset, nn + diag))) == 64
    return nn, diag


def restrict(edges, reps, index, Q, free, d):
    # Integer orbit images of 4 H Q. The free rows of Q are d I.
    images = []
    for r, v in enumerate(reps):
        assert index[v] == r + 1
        out = [0] * len(free)
        for x, y in edges:
            if (x in v) == (y in v):
                out = [a + b for a, b in zip(out, Q[r])]
                continue
            k = index[tuple(sorted(set(v) ^ {x, y}))]
            out = [a - b for a, b in zip(out, Q[r])]
            if k:
                sign = 2 if k > 0 else -2
                out = [a + sign * b for a, b in zip(out, Q[abs(k) - 1])]
        images.append(out)
    W = [images[i] for i in free]
    for row, v in zip(Q, images):
        assert all(sum(map(mul, row, col)) == d * x for col, x in zip(zip(*W), v))
    return W


def polynomial(A):
    """det(z I + A), coefficients from leading to constant."""
    # For A=[[a,R],[C,M]], expand the Schur complement of zI+M
    # at infinity. Convolve its coefficients with det(zI+M) and
    # keep nonnegative powers. No division and no floating point.
    coeff = [1]
    for i in reversed(range(len(A))):
        col = [1, A[i][i]]
        row = A[i][i + 1 :]
        v = [r[i] for r in A[i + 1 :]]
        M = [r[i + 1 :] for r in A[i + 1 :]]
        for k in range(len(row)):
            col.append(-sum(map(mul, row, v)))
            if k + 1 < len(row):
                v = [-sum(map(mul, r, v)) for r in M]
        coeff = [sum(map(mul, coeff, col[j::-1])) for j in range(len(col))]
    trace = sum(A[i][i] for i in range(len(A)))
    square = sum(sum(map(mul, r, c)) for r, c in zip(A, zip(*A)))
    assert coeff[1] == trace and 2 * coeff[2] == trace**2 - square
    return coeff


def lowest(block, g, steps=152):
    """Independent dyadic enclosure, starting with broad norm bounds."""
    assert g >= 0
    x, y, d = block
    a, b = g.numerator, g.denominator
    coeff = polynomial([[b * h + a * j for h, j in zip(r, s)] for r, s in zip(x, y)])
    unit = d * (a + b)
    lower, upper = -25 * unit, 9 * unit
    isolated = False
    for j in range(1, steps + 1):
        mid = lower + upper
        # Test z=0 in q(z)=2^(j*n) p((z-mid)/2^j).
        if not isolated:
            q = [1]
            for k, c in enumerate(coeff[1:], 1):
                q = [1] + [r - mid * v for r, v in zip(q[1:] + [c << (k * j)], q)]
            # All roots are real. Strictly positive coefficients mean
            # there is no nonnegative root. Strictly positive nonconstant
            # coefficients and q(0)<=0 isolate one such root.
            below = min(q) > 0
            isolated = min(q[:-1]) > 0 and q[-1] <= 0
        else:
            v = 1
            for k, c in enumerate(coeff[1:], 1):
                v = (c << (k * j)) - mid * v
            below = v > 0
        if below:
            lower, upper = mid, upper * 2
        else:
            lower, upper = lower * 2, mid
    den = (d * b) << steps
    assert isolated and 0 < upper - lower == 34 * unit
    return F(lower, den), F(upper, den)


def difference(x, y):
    return x[0] - y[1], x[1] - y[0]


def divide(x, y):
    assert y > 0
    return x[0] / y, x[1] / y


def check_grid(blocks, root):
    with (root / "grid.csv").open(encoding="utf-8") as fp:
        data = list(csv.DictReader(fp))
    assert [F(row["g"]) for row in data] == sorted(
        {F(i, 20) for i in range(41)} | {F(".48"), F(".52")}
    )
    for row in data:
        g = F(row["g"])
        # Compare the specified branches, without assuming their order here.
        base, sing, m, x = (lowest(blocks[key], g) for key in "GBMX")
        trip = min(m, x)
        assert trip[1] < max(m, x)[0]
        assert row["k_t"] == ("M" if trip == m else "X")
        gs, gt = difference(sing, base), difference(trip, base)
        site = divide(base, 16)
        for key, lo, hi in [(base, "E0_lo", "E0_hi"), (site, "per_site_lo", "per_site_hi")]:
            assert F(row[lo]) <= key[0] < key[1] <= F(row[hi])
            assert F(row[hi]) - F(row[lo]) == F(1, 10**36)
        assert min(gs, gt)[1] < max(gs, gt)[0]
        checks = {
            "E0": base,
            "E0_per_site": site,
            "Es": sing,
            "Et": trip,
            "gap_s": gs,
            "gap_t": gt,
            "gap_normalized": divide(min(gs, gt), 1 + g),
        }
        for name, (lo, hi) in checks.items():
            center = F(row[name])
            err = F(1, 2 * 10**30)
            assert center - err < lo < hi < center + err, (g, name)
    print(len(data), "grid rows, incl. all outward enclosures PASS", flush=True)


def check_crossings(blocks):
    for p, q, c in [
        ("M", "B", "0.40780125748543398289"),
        ("M", "X", "0.55560540895780699884"),
        ("B", "X", "1.24675527836966583748"),
    ]:
        for i in (0, 1):
            g = F(c) + F(i, 10**20)
            lo, hi = difference(lowest(blocks[p], g), lowest(blocks[q], g))
            assert hi < 0 if i == 0 else lo > 0
        print(p, q, c, "crossing signs PASS", flush=True)


def check_minimum(blocks):
    # E(g) in each fixed spin and space sector is concave. Use
    # outward secants to bound both derivatives without eigenvectors.
    h = F(1, 10**23)
    low = F("0.041778585272917266409509216353")
    for i in (0, 1):
        g = F("0.66912156339723956736") + F(i, 10**20)
        s = {}
        E = {}
        for k in "GB":
            l, E[k], r = (lowest(blocks[k], t, steps=184) for t in (g - h, g, g + h))
            s[k] = difference(r, E[k])[0] / h, difference(E[k], l)[1] / h
        v = divide(difference(E["B"], E["G"]), 1 + g)
        lo, hi = difference(difference(s["B"], s["G"]), v)
        assert hi < 0 if i == 0 else lo > 0
        if i == 0:
            start = g, E["G"][1], s["G"][1]
        else:
            # On the small g interval use a chord of B and the upper
            # supporting line of G at the left end. Check the right end.
            left, base, slope = start
            assert E["B"][0] - base - slope * (g - left) > low * (1 + g)
        assert low < v[0] < v[1] < low + F(1, 10**30)
    print("normalized gap and derivative signs PASS", flush=True)


if __name__ == "__main__":
    blocks = {k: block(k) for k in "GBMX"}
    check_grid(blocks, Path(__file__).resolve().parent)
    check_crossings(blocks)
    check_minimum(blocks)
    print("PASS")
