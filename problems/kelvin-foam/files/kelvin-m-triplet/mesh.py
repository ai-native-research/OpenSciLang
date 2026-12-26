"""Straight triangle geometry, direct barycentric gradients, and Hardy charges.
Geometric inequalities for the welded surface are inputs. No repository code.
"""

from functools import lru_cache
from itertools import combinations, product
from types import SimpleNamespace as NS

from geometry import EG, grid, root, up
from inputs import Q, raw


def side(q, i):
    return [(21 * i, 21 * (i + 1)), (i, i + 1), (420 + i, 421 + i), (20 + 21 * i, 41 + 21 * i)][q]


outer = {side(q, i): 20 * q + i for q, i in product(range(4), range(20))}
TP = [[(0, 0), (0, 19), (19, 19)], [(19, 0), (19, 19), (0, 19)], [(19, 0), (19, 19)]]


# upper logarithm by halving argument until <=1.1, then alternating series
def log_upper(x):
    def near(y):
        assert Q(1) <= y <= Q("1.1")
        v = y - 1
        return up(sum((-1) ** (i - 1) * v**i / i for i in range(1, 28)))

    z = 1
    while x > Q("1.1"):
        x = root(x, 2, 100)[1]
        z *= 2
    return z * near(x)


@lru_cache(None)
def cap(f, a):
    if f == 2:
        return Q(0), Q(0)
    b = Q(".085")
    assert 0 < a < Q(".007") and Q("1.016") ** 2 > 1 + Q(".175") ** 2
    I = Q(25, 32) * root(a**32, 25)[1]
    L = I * (log_upper(b / a) * b * b / (b * b - a * a) + Q(9, 32))
    d = Q("1.25") * Q("1.016") * Q(".23") ** 2
    return up(9 * d * Q("1.016") ** 2 * L), up(Q(9, 4) * d * I / (b * b - a * a))


def xy(u):
    return (grid[u // 21], grid[u % 21])


def grad(v):
    a, b, c = map(xy, v)
    D = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    H = []
    for i in range(3):
        r, s = xy(v[i - 2]), xy(v[i - 1])
        H.append(((r[1] - s[1]) / D, (s[0] - r[0]) / D))
    for j in range(2):
        assert tuple(sum(xy(v[i])[j] * H[i][k] for i in range(3)) for k in range(2)) == (
            int(j == 0),
            int(j == 1),
        )
        assert sum(w[j] for w in H) == 0
    return abs(D) / 2, H


def cells(i, j):
    z = 21 * i + j
    sq = [z, z + 1, z + 21, z + 22]
    diag = {z + 1, z + 21} if (i, j) in [(0, 19), (19, 0)] else {z, z + 22}
    vvs = [v for v in combinations(sq, 3) if diag.issubset(v)]
    # First stored triangle meets the right side of the rectangle, in both splits.
    return sorted(vvs, key=lambda v: z + 21 in v and z + 22 in v, reverse=True)


def ordered(i, j, pair):
    """Centroids in local thirds. Metric 0 has x-centroid 2/3, even at a flipped corner."""
    reflected = i + j == 19 and i * j == 0
    wanted = [(2, 2), (1, 1)] if reflected else [(2, 1), (1, 2)]
    centers = []
    for row in pair:
        if len(row) != 3 or len(set(row)) != 3:
            return False
        xy = [(p // 21 - i, p % 21 - j) for p in row]
        if not all(x in (0, 1) and y in (0, 1) for x, y in xy):
            return False
        centers.append(tuple(map(sum, zip(*xy))))
    return centers == wanted


def norm(M, u, v):
    a, b, c = M
    x, y = u
    z, t = v
    return a * x * z + b * (x * t + y * z) + c * y * t


@lru_cache(None)
def triangles():
    tags = {}
    out = [[], [], []]
    inp = raw("goal")
    assert [tuple(x) for x, v in inp["cells"]] == list(product(range(3), range(20), range(20)))
    caps = [[list(map(Q, row)) for row in group] for group in inp["caps"]]
    for (f, i, j), (_, low, high, data) in inp["cells"]:
        d = list(map(Q, low))
        h = list(map(Q, high))
        assert len(d) == len(h) == len(caps[f])
        assert all(0 <= a < b for a, b in zip(d, h))
        near = [r for r, z in enumerate(d) if z <= Q(".085")]
        assert len(near) <= 1
        corner = (i, j) in TP[f]
        g, m = Q(0), Q(0)
        if near:
            c = near[0]
            a = caps[f][c][0]
            g, m = cap(f, a)
            if corner:
                assert c == TP[f].index((i, j)) and h[c] < a
                assert min(r for n, r in enumerate(d) if n != c) > Q(".17")
                m = Q(0)
        assert not corner or near
        dist = min(Q(".14"), *d)
        assert g + EG < Q(".01")
        # New upper directly from the distance; avoid subtracting an upstream annulus.
        if corner or f == 2:
            V = Q(0)
        else:
            assert dist > 0
            V = up(Q(".23") ** 2 * root(dist ** (-18), 25)[1], 1 << 52)
            assert V**25 * dist**18 >= Q(".23") ** 50
        pair = cells(i, j)
        assert ordered(i, j, pair) and not ordered(i, j, pair[::-1])
        for v, (abc, ell, l, r) in zip(pair, data, strict=True):
            a, b, c = map(Q, abc)
            ell, l, r = map(Q, [ell, l, r])
            assert 0 < l <= r and min(ell, a, c) > 0
            beta = ell * a * c
            assert 0 < beta < 1
            B = (ell * a * a, ell * a * b, ell * (b * b + c * c))
            inv = (B[2] / beta**2, -B[1] / beta**2, B[0] / beta**2)
            A, L = grad(v)
            edges = [tuple(x for x in v if x != z) for z in v]
            ix = [1160 + outer[t] if t in outer else tags.setdefault(t, len(tags)) for t in edges]
            diam = 0
            for x, y in edges:
                e = tuple(p - q for p, q in zip(xy(x), xy(y)))
                diam = max(diam, norm(inv, e, e))  # h_K^2/ell
            # Diameter check only. The two halves share the same three unoriented edge vectors.
            aux = inp["local_bounds"][800 * f + len(out[f])]
            assert Q(aux[4]) == diam * ell
            st = [[A * norm(B, x, y) for y in L] for x in L]  # P1 (CR is four times this).
            out[f].append(
                NS(
                    f=f,
                    v=v,
                    edges=edges,
                    ix=ix,
                    B=B,
                    inv=inv,
                    beta=beta,
                    L=L,
                    st=st,
                    area=A,
                    l=l,
                    r=r,
                    g=g,
                    m=m,
                    V=V,
                    cap=V * r * A,
                    d=diam,
                )
            )
    assert len(tags) == 1160 and all(len(z) == 800 for z in out)
    for f in range(3):
        assert sum(t.area for t in out[f]) == 1
        assert sorted({i for t in out[f] for i in t.ix}) == list(range(1240))
    return out
