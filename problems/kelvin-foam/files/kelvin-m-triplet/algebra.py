"""Lower bounds by monotone integer rounding and sequential scalar congruences.
All matrices keyed on ONE upper triangle, off diagonal stored once.
No numerical factorization is requested. No fixed-width arithmetic.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache

UNIT = 1 << 84


def pair(i, j):
    return (i, j) if i <= j else (j, i)


def conservative(a, factor=UNIT):
    # Diagonal rounding is downward. Each rounded off-diagonal is charged
    # one extra unit at BOTH ends. The returned integer matrix is <= factor*a.
    z = defaultdict(int)
    for (i, j), v in a.items():
        assert i <= j and type(v) in (Q, int)
        k, rem = divmod(v.numerator * factor, v.denominator)
        z[i, j] += k
        if i < j and rem:
            z[i, i] -= 1
            z[j, j] -= 1
    return {a: b for a, b in z.items() if b}


def pull(z, a, rows, coeff=1):
    # pull back polynomials, once per unordered local entry
    for (i, j), v in a.items():
        if not rows[i] or not rows[j]:
            continue
        for x, c in rows[i].items():
            for y, d in rows[j].items():
                if i == j and x > y:
                    continue
                z[pair(x, y)] += v * c * d * coeff * (2 if x == y and i != j else 1)


def qform(a, x):
    return sum(z * x[i] * x[j] * (1 if i == j else 2) for (i, j), z in a.items())


def min_degree(a, n):
    """Exact greedy minimum degree. Only for small remaining systems."""
    edges = [set() for i in range(n)]
    for (i, j), z in a.items():
        if i < j and z:
            edges[i].add(j)
            edges[j].add(i)
    seq = []
    todo = set(range(n))
    while todo:
        i = min(todo, key=lambda k: (len(edges[k]), k))
        seq.append(i)
        for j in edges[i]:
            edges[j].update(edges[i])
            edges[j].remove(i)
            edges[j].remove(j)
        todo.remove(i)
    return seq


def reduce(a, order, prefix, require_pd=False):
    # Entries are integral in one global unit. Only the permutation is symbolic.
    n = len(order)
    assert sorted(order) == list(range(n)) and 0 <= prefix <= n
    inv = {k: i for i, k in enumerate(order)}
    rows = [{} for i in range(n)]
    for (i, j), z in a.items():
        assert type(z) is int and 0 <= i <= j < n
        r, c = pair(inv[i], inv[j])
        assert c not in rows[r]
        if z:
            rows[r][c] = z
    minus = 0
    work = 0
    m = None
    for l in range(prefix):
        cols = rows[l]
        d = cols.pop(l, 0)
        assert d and (d > 0 or not require_pd), ("pivot", l, d)
        if d < 0:
            minus += 1
        m = min(m, abs(d)) if m is not None else abs(d)
        # floor of negative update, <= the exact element. Each off-diagonal
        # error is <1, regardless of the pivot sign; pay size-1 on diagonals.
        links = sorted((i, v) for i, v in cols.items() if v)
        dim = len(links)
        work += dim * (dim + 1) // 2
        for j, (i, v) in enumerate(links):
            assert i > l
            row = rows[i]
            row[i] = row.get(i, 0) + (-v * v) // d - (dim - 1)
            for k, w in links[j + 1 :]:
                row[k] = row.get(k, 0) + (-v * w) // d
        rows[l] = None
    out = {(i - prefix, j - prefix): w for i in range(prefix, n) for j, w in rows[i].items() if w}
    return out, minus, m, work


@lru_cache(None)
def dissection(edges):
    mid = [(u // 21 + v // 21, u % 21 + v % 21) for u, v in edges]

    def split(ids, l, h):
        if len(ids) <= 1:
            return ids
        axis = int(h[0] - l[0] < h[1] - l[1])
        k = (l[axis] + h[axis]) // 2
        assert l[axis] < k < h[axis]
        cut = [j for j in ids if mid[j][axis] == 2 * k]
        left = [j for j in ids if mid[j][axis] < 2 * k]
        right = [j for j in ids if mid[j][axis] > 2 * k]
        L = l.copy()
        R = h.copy()
        L[axis] = k
        R[axis] = k
        return split(left, l, R) + split(right, L, h) + cut

    return split(list(range(len(mid))), [0, 0], [20, 20])


def test():
    # Check pullback in particular when different coordinates map to a common scalar.
    a = {(i, j): Q(17 * i - 13 * j - 3, 3 + i + j) for i in range(8) for j in range(i, 8)}
    M = [{l: ((5 * i + 1) * (7 * l + 1)) % 11 - 5 for l in range(4)} for i in range(8)]
    b = defaultdict(Q)
    pull(b, a, M)
    for k in range(12):
        v = [Q(1 + i * k, k + 9 + i) for i in range(4)]
        w = [sum(v[j] * z for j, z in m.items()) for m in M]
        assert qform(b, v) == qform(a, w)
    for d in [-1, 1]:
        m = {(0, 0): 7 * d, (0, 1): 3, (0, 2): -10, (1, 1): 11, (1, 2): 2, (2, 2): -10}
        out, neg, _mn, _ = reduce(m, [0, 1, 2], 1)
        assert neg == int(d < 0)
        R = {
            (i - 1, j - 1): m[i, j] - Q(m[0, i] * m[0, j], 7 * d) - out[i - 1, j - 1]
            for i in [1, 2]
            for j in range(i, 3)
        }
        assert R[0, 0] >= 0 and R[1, 1] >= 0 and R[0, 0] * R[1, 1] >= R[0, 1] ** 2
