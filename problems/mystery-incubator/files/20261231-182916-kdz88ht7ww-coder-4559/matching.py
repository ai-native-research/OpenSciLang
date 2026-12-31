"""Run with Python 3.8+. All angles in degrees clockwise from north."""
from itertools import combinations
from math import atan, degrees, radians, sin

# Guerra & Reppert (2013), first -> delayed retest, same arm only.
# https://cms-tenant2.umassmed.edu/globalassets/reppert-lab/publications/currentbiologycold.pdf
# https://www.umassmed.edu/globalassets/reppert-lab/publications/currentbiologysupplement.pdf
# extract.py used vector marks then manually located colored centers.
# Round displayed hundredths to nearest integer, half up.
# Keep the nearby 298.41 and 298.62 marks separate. Positions are not animal IDs.
ARMS = {
    "3B->S2C": ([7,16,37,39,50,62,68,281,286,297,305,310],
                 [126,180,194,204,208,225]),
    "3C->S2D": ([28,29,51,53,83,298,299,313,330,332,344],
                 [143,187,198,203]),
}
WINDOWS = [(0,113), (0,120), (0,135), (90,90), (0,156)]


def solve(first, second, e, lo, hi):
    # For each retest, list eligible first indices and a feasible turn.
    rows = []
    for y in second:
        row = {}
        for i, x in enumerate(first, 1):
            d = (y-x) % 360
            for z in (d-360, d, d+360):
                turn = max(lo, z-2*e)
                if turn <= min(hi, z+2*e):
                    row[i] = turn
                    break
        rows.append(row)

    # Any subset S of retests can use at most |neighbors(S)| first dots.
    n = len(rows)
    upper, subset, neighbors = n, (), set()
    for size in range(1, n+1):
        for s in combinations(range(n), size):
            pool = set().union(*(rows[j] for j in s))
            bound = n-size+len(pool)
            if bound < upper:
                upper, subset, neighbors = bound, s, pool

    # Exhibit that many disjoint edges, or fail loudly.
    def search(j, used, pairs):
        if len(pairs) == upper:
            return pairs
        if len(pairs)+n-j < upper:
            return None
        for i, turn in rows[j].items():
            if i not in used:
                found = search(j+1, used | {i}, pairs+[(j+1, i, turn)])
                if found is not None:
                    return found
        return search(j+1, used, pairs)

    witness = search(0, set(), [])
    assert witness is not None
    return upper, witness, [j+1 for j in subset], sorted(neighbors)


if __name__ == "__main__":
    print("Equinox maximum", 2*degrees(atan(1/sin(radians(42+17/60)))))
    print("e window arm count (retest,first,turn) S neighbors [1-based]")
    for e in (5, 10, 15):
        for lo, hi in WINDOWS:
            total = 0
            for name, (a,b) in ARMS.items():
                result = solve(a,b,e,lo,hi)
                print(e, (lo,hi), name, *result)
                total += result[0]
            print("total", total)
    for name, (a,b) in ARMS.items():
        cap = next(h for h in range(361) if solve(a,b,5,0,h)[0] == len(b))
        for h in (cap-1, cap):
            print("cap check", name, h, *solve(a,b,5,0,h))

