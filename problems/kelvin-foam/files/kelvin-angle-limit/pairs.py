"""Integer half-space pair intersections and outward rational bounds for two 88-face cells.

Run from the project root with python3 -I -B -S and the path of this file.
Only the adjacent planes88.txt is read. No floating point or geometry library.
dainuofei, OpenAI Codex (GPT-6), CC BY 4.0
https://creativecommons.org/licenses/by/4.0/
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path


def check(condition):
    if not condition:
        raise ArithmeticError("invalid polyhedron or interval comparison")


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])


def read_planes():
    rows = Path(__file__).with_name("planes88.txt").read_text(encoding="ascii").splitlines()
    data = [tuple(map(int, row.split())) for row in rows]
    check(len(data) == 88 and all(len(p) == 4 and p[3] == 10**7 for p in data))
    return [p[:3] for p in data], 10**7


def tetrahedral():
    seeds = [
        (9775, 2028, 793),
        (7250, 3979, -5628),
        (7604, 464, -6428),
        (9392, 1201, -3243),
        (7977, 5623, 2217),
        (8513, 4906, -1893),
        (5782, 5782, 5782),
        (8402, 2665, 4740),
    ]
    normals = set()
    for x in seeds:
        for j in range(3):
            a, b, c = x[j:] + x[:j]
            for u in (-1, 1):
                for v in (-1, 1):
                    normals.add((u * a, v * b, u * v * c))
    check(len(normals) == 88)
    return sorted(normals), 10000


def edges(q, H):
    # Signed axes have nearby unit normals. Every perpendicular foot is interior.
    for k in range(3):
        for sign in (-1, 1):
            check(any(sign * v[k] > 0 and 36 * v[k] ** 2 > 25 * dot(v, v) for v in q))
    for i, a in enumerate(q):
        check(all(dot(a, b) < dot(a, a) for j, b in enumerate(q) if j != i))
    # Parametrize the entire line by X = (z+t*w)/W. All other planes
    # yield one-dimensional upper or lower bounds on t.
    for i, j in combinations(range(len(q)), 2):
        a, b = q[i], q[j]
        w = cross(a, b)
        W = dot(w, w)
        if not W:
            continue
        z = tuple(H * (u + v) for u, v in zip(cross(b, w), cross(w, a)))
        check(dot(a, z) == dot(b, z) == H * W and dot(w, z) == 0)
        lo = hi = None
        for r in q:
            A, B = dot(r, w), H * W - dot(r, z)
            if A == 0:
                if B < 0:
                    break
            elif A > 0:
                if hi is None or A * hi > B:
                    hi = F(B, A)
            else:
                if lo is None or A * lo > B:
                    lo = F(B, A)
            if lo is not None and hi is not None and hi < lo:
                break
        else:
            check(lo is not None and hi is not None and lo < hi)

            def vertex(t, W=W, z=z, w=w, i=i, j=j):
                x = tuple((u + t * v) / W for u, v in zip(z, w))
                values = [dot(r, x) for r in q]
                check(max(values) == values[i] == values[j] == H and values.count(H) == 3)
                return x

            yield i, j, W, hi - lo, vertex(lo), vertex(hi)


GRID = 10**22
STEP = F(1, GRID)


def lower(x, k=2):
    n = (x * GRID**k) // 1
    check(n > 0)
    if k == 2:
        r = isqrt(n)
    else:
        r, end = 0, 1 << ((n.bit_length() + k - 1) // k)
        while end - r > 1:
            y = (r + end) // 2
            if y**k > n:
                end = y
            else:
                r = y
    t = F(r, GRID)
    check(t**k <= x < (t + STEP) ** k)
    return t


def atan(x, count):
    check(0 < x < 1)
    y, total = -x * x, F(0)
    for j in range(count - 1, -1, -1):
        total = total * y + F(1, 2 * j + 1)
    return total * x


def inside(label, a, b, low, places=12):
    step = F(1, 10**places)
    low = F(low)
    check(low < a <= b < low + step)

    def show(x):
        z = x * 10**places
        check(z.denominator == 1)
        u, v = divmod(z.numerator, 10**places)
        return str(u) + "." + str(v).zfill(places)

    print(show(low), "<", label, "<", show(low + step))


def proof(q, H, case):
    # pi/4 = atan(1/2)+atan(1/3).
    pi0 = 4 * sum(atan(F(1, i), 40) for i in (2, 3))
    pi1 = 4 * sum(atan(F(1, i), 41) for i in (2, 3))
    degree, vertices = Counter(), Counter()
    weights = [F(0)] * len(q)
    L0 = L1 = B0 = B1 = F(0)
    for i, j, W, gap, x, y in edges(q, H):
        degree.update([i, j])
        vertices.update([x, y])
        v = dot(q[i], q[j])
        check(v > 0 and 4 * W < v * v)
        # Area of the triangle from the perpendicular foot to this edge,
        # times the norm of the face normal. V is rational.
        for k in (i, j):
            weights[k] += gap * H * (dot(q[k], q[k]) - v) / (2 * W)
        R = lower(W)
        low, high = gap / (R + STEP), gap / R
        diff = tuple(a - b for a, b in zip(x, y))
        check(low * low <= dot(diff, diff) <= high * high)
        beta0 = atan(R / v, 26)
        beta1 = atan((R + STEP) / v, 27)
        check(0 < beta0 < beta1 < pi0 / 3)
        # Enclose the positive contributions on one common grid before
        # summing, to avoid huge common denominators.
        L0 += (low * GRID) // 1
        L1 += (high * GRID) // 1 + 1
        B0 += (low * (pi0 / 3 - beta1) * GRID) // 1
        B1 += (high * (pi1 / 3 - beta0) * GRID) // 1 + 1
    L0, L1, B0, B1 = (x / GRID for x in (L0, L1, B0, B1))
    check(Counter(degree.values()) == {5: 12, 6: 76})
    check(len(vertices) == 172 and set(vertices.values()) == {3})
    check(sum(degree.values()) == 516)
    print("3828 pairs, 172 vertices, 258 edges, 12 pentagons, 76 hexagons")
    sq = [dot(a, a) for a in q]
    V = sum(H * z / (3 * r) for z, r in zip(weights, sq))
    A0 = sum(z / (lower(r) + STEP) for z, r in zip(weights, sq))
    A1 = sum(z / lower(r) for z, r in zip(weights, sq))
    u = lower(V, 3)
    S0, S1 = A0 / (u + STEP) ** 2, A1 / u**2
    F0, F1 = B0 / (u + STEP), B1 / u
    Z = F("5.0393")
    if case == "T":
        inside("raw V", V, V, "4.333493026182")
        inside("raw A", A0, A1, "13.006105826327")
        inside("Lambda", L0 / (u + STEP), L1 / u, "38.746449477135")
        inside("unit S", S0, S1, "4.893150218863")
        inside("unit -D", F0, F1, "24.835876086276")
        c, N = F("7.9056"), 5701
        a, b, neg = map(F, ["5.0392920588", "5.0392920822", "5.03930479"])
    else:
        inside("raw V", V, V, "4.334382293575")
        inside("raw A", A0, A1, "13.007895010101")
        inside("Lambda", L0 / (u + STEP), L1 / u, "38.750283800480")
        inside("unit S", S0, S1, "4.893153957999")
        inside("unit -D", F0, F1, "24.839850303624")
        c, N = F("7.9069"), 5702
        a, b, neg = map(F, ["5.039295146343", "5.039295169680", "5.03930788"])
    check((pi0 * c - F1) * (N - 1) > 1 and 9**2 < 100 < (N - 1) * c)
    h = c * N
    size = lower(243 * h * h, 4)
    mean0, mean1 = (N * S0 + size) / (N + 1), (N * S1 + size + STEP + 6 / h) / (N + 1)
    check(a < mean0 < mean1 < b < Z)
    check(S1 + (size + STEP) / (2 * N) < Z)
    check(((N - 1) * S0 + lower(243 * (c * (N - 1)) ** 2, 4)) / N > neg > Z)
    print("type", case, "n", N + 1, "total D > 0, mean < 5.0393; same rule fails at", N)


if __name__ == "__main__":
    proof(*read_planes(), "A")
    proof(*tetrahedral(), "T")
