"""Malcolm, Cockrell & Brower (1993), Tables 2, 5, 6. Python 3.
https://downloads.regulations.gov/APHIS-2013-0043-4500/attachment_3.pdf
Integer D and Blanco mass m, exact fractional V mass within cells.
Only the V fingerprint is tested. Florida includes dates through May 5.
"""
from fractions import Fraction as F
from itertools import product


def rows(n, percentages):
    # Whole percentages, distance no more than 0.5 percentage point.
    ranges = [[i for i in range(n+1) if 2*abs(100*i-p*n) <= n]
              for p in percentages]
    return [r for r in product(*ranges) if sum(r) == n]


# Order: viridis, humistrata, syriaca, indeterminate.
west = rows(114, [4, 0, 87, 10])
south = rows(133, [3, 4, 84, 9])
north = rows(629, [84, 6, 6, 5])
assert west == [(4, 0, 99, 11)]
assert south == [(4, 5, 112, 12)]
assert len(north) == 35 and min(r[0] for r in north) == 526
# Results near Table 5 report 35 syriaca. This is one compatible row,
# not a claim to have recovered the raw northern counts.
assert (526, 35, 35, 33) in north
assert not rows(19, [0, 26, 69, 5])  # SE printed 69% is problematic.
print("Western South", west, "South", south, "North rows", len(north))
print("North min V", min(r[0] for r in north), "also feasible with S=35")

MALE, FEMALE = 449, 197
N = MALE + FEMALE
SLACK = N - min(r[0] for r in north)  # includes 646-629 unaccounted for
WEST = west[0][0] + west[0][3]
FL = south[0][0] + south[0][3] - WEST
assert (WEST, FL, SLACK) == (15, 1, 120)


def vertices(D, m):
    # The non-Blanco and Blanco male counts x and y lie in a rectangle
    # clipped by the total male bounds. Integer D,m imply integer vertices.
    a = D - m
    L, U = max(0, D-FEMALE), min(D, MALE)
    pairs = {(x, y) for x in (0, a) for y in (0, m)}
    for z in (L, U):
        pairs.update((x, z-x) for x in (0, a))
        pairs.update((z-y, y) for y in (0, m))
    for x, y in pairs:
        if 0 <= x <= a and 0 <= y <= m and L <= x+y <= U:
            yield x, a-x, y, m-y


def best(D, m, K, fl):
    # For fixed labels send each sex to its best non-Blanco cell.
    # Maximize the resulting linear objective over the vertices.
    # Only source V budgets are constrained, other labels are pooled.
    options = []
    for dst in vertices(D, m):
        for fm, ff in product([False, True], repeat=2):
            # If fm or ff is true, Florida supplies this sex outside Blanco.
            # April LA (37,24) is dominated by April TX (28,17) since
            # all K<=16 possible western V labels fit in either TX cell.
            sizes = (28, 17, 5, 3)  # April TX M,F then Blanco TX M,F
            gains = [F(t, s) for t, s in zip(dst, sizes)]
            if fm:
                gains[0] = 0
            if ff:
                gains[1] = 0
            # Each source slot adds the same gain within a cell. Fill
            # the K slots with highest gains across both TX periods.
            labels = [0]*4
            left = K
            for i in sorted(range(4), key=gains.__getitem__, reverse=True):
                labels[i] = min(left, sizes[i])
                left -= labels[i]
            # 0, 1 or 2 FL labels all fit in either sex.
            extra = fl*max(F(dst[0]*fm, 6), F(dst[1]*ff, 13))
            score = sum(t*g for t, g in zip(labels, gains)) + extra
            options.append((score, dst, tuple(labels), fm, ff))
    return max(options)


for K, fl, slack in [(WEST, FL, SLACK), (16, 0, 120), (14, 2, 120), (15, 1, 124)]:
    # The remaining N-D may all be V. Thus D minus maximal V cannot exceed slack.
    upper = max(D for D in range(N+1) if D-best(D, 0, K, fl)[0] <= slack)
    print("West", K, "FL", fl, "non-V allowance", slack, "non-Blanco max", upper)
    minima = []
    for D in (323, 324, 646):
        first = next(m for m in range(D+1) if D-best(D, m, K, fl)[0] <= slack)
        minima.append(first)
        score, dst, labels, fm, ff = best(D, first, K, fl)
        print("D", D, "min Blanco", first, "max V mass", score,
              "non-Blanco M,F then Blanco M,F", dst,
              "TX labels", labels, "FL chosen M,F", fm, ff)
    if (K, fl, slack) == (WEST, FL, SLACK):
        assert upper == 313
        assert minima == [80, 81, 403]
