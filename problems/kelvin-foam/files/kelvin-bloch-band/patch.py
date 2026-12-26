"""Rational patch bounds and 5 by 5 compression with an inertia witness.

dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. See record for hypotheses.
Uses the unmodified verify.py of kelvin-odd-gap for the reference assembly,
CR mesh and exact integer LDL residuals. Floating solves only propose bounds.
"""

import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from arcs import read_pin
from geometry import BITS, endpoint

if not __debug__:
    raise SystemExit("run without -O")

PREV = Path("problems/kelvin-foam/files/kelvin-odd-gap").resolve()
read_pin(
    PREV / "verify.py",
    "59e9803f46f6f11c5af10d21a8dc7d578ec58383c91ff98c431f6361f1d40c6f",
)
sys.path.insert(0, str(PREV))
import verify as v

assert Path(v.__file__).resolve() == PREV / "verify.py"

JREL, EG, EM = F(".000002062"), F(".000010624"), F(".001209")
CR = F(".1893")
UNIFORM = F(".23"), F(".23"), F(0)
BY_TYPE = F(".1481"), F(".2242"), F(0)
N = 20
M = 1240
PITCH = 30


def sqrt_up(x):
    if not x:
        return F(0)
    return F(1 + isqrt((x.numerator << 120) // x.denominator), 1 << 60)


def check_bridge(d):
    for key, c in [
        ("j", JREL),
        ("G_relative", JREL),
        ("eps_grad", EG),
        ("eps_mass", EM),
    ]:
        assert 0 < F(d["bridge"][key]) <= c


def bulk(f, a, density=UNIFORM):
    # Only the radial bulk part of Prop. 3.5 is charged, using the supplied
    # welded Hessian bounds. The signed boundary terms are handled separately.
    if f == 2:
        return F(0), F(0)
    b, z = F(".085"), F("1.016")
    assert F(0) < a < F(".007") and 1 + F(".175") ** 2 < z * z
    assert F("1.032") * F("1.082") ** 2 < F("1.25")
    # delta=1/8, no angular derivative trace loss here
    ann = b * b - a * a
    I = v.upper_power(a, 32) * F(25, 32)
    L = I * (v.upper_log(b / a) * b * b / ann + F(25, 32) - F(1, 2))
    scale = F("1.25") * z * density[f] ** 2
    return scale * z * z * 9 * L, scale * F(9, 4) * I / ann


def tip_trace(vs, z, t, ell, abc):
    # Coordinates 0<y<x<1 run from z to t, then to r.
    (r,) = [p for p in vs if p not in (z, t)]
    e = (t[0] - z[0], t[1] - z[1])
    w = (r[0] - t[0], r[1] - t[1])
    assert all(x * x + y * y == 1 for x, y in (e, w)) and e[0] * w[0] + e[1] * w[1] == 0
    a, b, c = abc

    def norm2(x, y):
        return ((c * x) ** 2 + (a * y - b * x) ** 2) / (ell * (a * c) ** 2)

    A2 = max(norm2(*e), norm2(e[0] + w[0], e[1] + w[1]))
    Y2 = norm2(*w)
    L = CR**2 * max(A2, Y2)
    U = 2 * L + 2 * sqrt_up(A2 * L)
    W = 4 * L + 4 * sqrt_up(A2 * U)
    return W + 2 * sqrt_up(Y2 * U)


def minorant(m, ratio):
    # Lower A - ratio*(B-aa^T), via entrywise intervals and a row sum.
    a = [F(x + y, 2 << BITS) for x, y in m[:6]]
    r = [F(y - x, 2 << BITS) for x, y in m[:6]]
    assert min(r) >= 0 and ratio > 0
    G = [[F(0)] * 2 for i in range(2)]
    for i, j in product(range(2), repeat=2):
        h = i + j
        c = a[h] - ratio * (a[3 + h] - a[i] * a[j])
        d = r[h] + ratio * (
            r[3 + h] + r[i] * abs(a[j]) + r[j] * abs(a[i]) + r[i] * r[j]
        )
        G[i][j] += c
        G[i][i] -= d
    assert G[0][1] == G[1][0]
    return G


def edges_on_square(vs):
    return [tuple(sorted(vs[:i] + vs[i + 1 :])) for i in range(3)]


def local(
    d,
    ref,
    caps,
    rows,
    budget,
    alpha=F(0),
    delta=F(".19"),
    eps=F(".007"),
    theta=F(".22"),
    *,
    density=UNIFORM,
):
    _, moments, inner = ref
    nodes = list(map(F, d["knots"]))
    assert nodes[1] == 1 - nodes[-2] == F(".006") and N == v.N
    side_data = {(s, i): (m, F(cost, 1 << BITS)) for s, i, m, cost in rows}
    used = set()
    matrix = [defaultdict(F) for i in range(3)]
    mass = [defaultdict(F) for i in range(3)]
    recenter = [defaultdict(F) for i in range(3)]
    kap = high = F(0)
    amin = F(1)

    def index(e):
        if e in inner:
            return inner[e]
        a, i = v.side(e)
        return 1160 + a * N + i

    aux = iter(d["local_bounds"])
    assert len(density) == 3 and density[2] == 0
    assert all(lo <= x <= hi for lo, x, hi in zip(BY_TYPE, density, UNIFORM))
    prices = [[bulk(f, x[0], density) for x in row] for f, row in enumerate(caps)]
    for (f, i, j), (_, lo, hi, metrics) in d["cells"]:
        active = [idx for idx, x in enumerate(lo) if F(x) <= F(".085")]
        assert len(active) <= 1
        corner = (i, j) in v.TIPS[f]
        g, ring = prices[f][active[0]] if active else (F(0), F(0))
        old = caps[f][active[0]][3] if active else F(0)
        if corner:
            assert active == [v.TIPS[f].index((i, j))]
            assert F(hi[active[0]]) < caps[f][active[0]][0]
            ring = F(0)
        stroke = 1 - EG - (1 + JREL) * alpha - g
        assert stroke > 0
        for vs, (abc, ell, j0, j1) in zip(v.triangles(i, j), metrics, strict=True):
            abc = list(map(F, abc))
            a, b, c = abc
            ell, j0, j1 = map(F, (ell, j0, j1))
            _, V, _, _, h2, _, _ = map(F, next(aux))
            V = (V - old) * (density[f] / F(".23")) ** 2 if not corner else F(0)
            if not corner:
                dist = min([F(".14")] + list(map(F, lo)))
                assert dist > 0 and V >= 0 and V**25 * dist**18 >= density[f] ** 50
            labs = edges_on_square(vs)
            ix = list(map(index, labs))
            # CR gradient vectors times unsigned area, up to common sign.
            rot = [
                (nodes[x[1]] - nodes[y[1]], nodes[y[0]] - nodes[x[0]])
                for x, y in [(vs[h - 1], vs[h - 2]) for h in range(3)]
            ]
            area = abs(rot[0][0] * rot[1][1] - rot[1][0] * rot[0][1]) / 2
            Z = [(a * x + b * y, c * y) for x, y in rot]
            assert h2 == max(x * x + y * y for x, y in Z) / (a * c) ** 2
            ck = CR**2 * j1 * h2 / ell
            tk = CR * (1 + CR) * h2 / (area * ell)
            m, flux = area * j1 / 3, area * (j0 + j1) / 6
            loss = (1 + 1 / eps) * (V / delta + ring) * ck
            K = matrix[f]
            for m1, t1 in enumerate(ix):
                x, y = Z[m1]
                mass[f][t1] += m
                K[M, t1] += flux
                recenter[f][t1] += m * V
                K[t1, t1] -= (1 + eps) * (V / delta + ring) * m
                for m2, t2 in enumerate(ix):
                    if t1 >= t2:
                        X, Y = Z[m2]
                        K[t1, t2] += stroke * ell * (x * X + y * Y) / area
            nedge = 0
            for h, edge in enumerate(labs):
                sl = v.side(edge)
                if sl is None:
                    continue
                name = v.TRACE[f][sl[0]]
                if not name or name == "8":
                    continue
                nedge += 1
                rev = name.startswith("-")
                s = name.lstrip("-")
                l = N - 1 - sl[1] if rev else sl[1]
                assert (s, l) not in used
                used.add((s, l))
                buf, C = side_data[s, l]
                z, t = edge[::-1] if rev else edge
                if l == 19:
                    z, t = t, z
                if endpoint(s, l):
                    assert corner and all(u in (0, N) for u in z)
                    est = tip_trace(vs, z, t, ell, abc)
                else:
                    est = tk
                cost = theta + C * est
                high = max(high, cost)
                loss += cost
                H = minorant(buf, tk / theta)
                pairs = [
                    (int(jj == h), int(x == t) - int(x == z)) for jj, x in enumerate(vs)
                ]
                for (x, y), u in zip(pairs, ix):
                    for (X, Y), v2 in zip(pairs, ix):
                        if u >= v2:
                            K[u, v2] += (
                                x * X * H[0][0]
                                + (x * Y + y * X) * H[0][1]
                                + y * Y * H[1][1]
                            )
            assert nedge <= 1
            ak = stroke - loss
            assert ak > 0, (f, i, j, float(ak), float(loss))
            amin = min(amin, ak)
            kap = max(kap, ck / ak)
    assert next(aux, None) is None and used == set(side_data) and len(used) == 140
    assert 0 < delta < 1 and min(theta, eps) > 0
    for f, K in enumerate(matrix):
        assert set(mass[f]) == set(range(M))
        B = sum(recenter[f].values())
        if f == 2:
            assert B == 0
            continue
        m = budget[f]
        assert 0 < m < B, (f, m, float(B))
        k = 1 / delta - 1
        w = (1 + eps) * k * k / (k * B - (1 - delta) * (B - m))
        assert 0 < w * B <= (1 + eps) * (1 + k)
        # Eliminating the final scalar creates +w times the rank-one square.
        for i, x in recenter[f].items():
            if x:
                K[M + 1, i] += x
        K[M + 1, M + 1] = -1 / w
    if not alpha and (delta, eps, theta) == (F(".19"), F(".007"), F(".22")):
        assert amin > F(".66318") and kap < F(".000265536") < F(".000266")
        if density == BY_TYPE:
            assert kap < F(".000259")
    print(
        "Patches: min a, max c/a, max edge loss",
        *[float(x) for x in (amin, kap, high)],
        flush=True,
    )
    return matrix, mass, moments, nodes, kap


def proposal(A, R):
    n = R.shape[1]
    rows, cols = zip(*A)
    L = sp.csc_matrix((list(map(float, A.values())), (rows, cols)), shape=(n, n))
    D = (L + sp.tril(L, k=-1).T).tocsc()
    # KKT solve with prescribed whole-side means, including the pressure.
    T = sp.bmat([[D, sp.csc_matrix(R.T)], [sp.csc_matrix(R), None]], format="csc")
    rhs = np.zeros((n + 5, 5))
    rhs[n:, :] = -np.eye(5)
    y = sla.splu(T).solve(rhs)[n:, :]
    assert np.max(abs(y - y.T)) < 1e-6
    return (y + y.T) / 2


def compress(data, lam, p, guard=F(1, 1 << 18)):
    matrix, mass, moments, nodes, _ = data
    bits = 1 << PITCH
    result = []
    for f in range(3):
        neg = int(f != 2)
        n = M + 1 + neg
        A = matrix[f].copy()
        for i, m in mass[f].items():
            A[i, i] -= lam * m
        if p:
            A[M, M] -= moments[f][0] / p
        vals = [
            (
                i,
                divmod(i - 1160, N)[0],
                nodes[(i - 1160) % N + 1] - nodes[(i - 1160) % N],
            )
            for i in range(1160, M)
        ] + [(M, 4, F(1))]
        R0 = np.zeros((5, n))
        for i, j, y in vals:
            R0[j, i] = float(y)
        s = proposal(A, R0)
        S = [
            [
                F(round(float(x) * bits), bits) - guard * int(i == j)
                for j, x in enumerate(row)
            ]
            for i, row in enumerate(s)
        ]
        assert S[-1][-1] < 0 and all(
            S[i][j] == S[j][i] for i, j in product(range(5), repeat=2)
        )
        for i, u, x in vals:
            for j, w, y in vals:
                if i >= j:
                    A[i, j] -= x * y * S[u][w]
        # A scaling is needed because verify.py uses an absolute shift.
        # The Schur complement removes the one negative recentering scalar.
        B = {key: val * 1024 for key, val in A.items() if val}
        cnt, _, margin = v.inertia_bound(B, n, neg)
        print(
            "  patch",
            f + 1,
            "n- <=",
            cnt,
            "LDL margin",
            float(margin),
            "S44",
            float(S[4][4]),
        )
        result.append(S)
    return result
