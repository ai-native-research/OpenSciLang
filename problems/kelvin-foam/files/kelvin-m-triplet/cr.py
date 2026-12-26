"""Conservative comparison on CR edge averages. All arithmetic is rational.

Three single-chart matrices are compressed before the signed global assembly.
No upstream code is executed. See the proof for the retained nonnegative terms.
"""

import itertools
from collections import defaultdict
from types import SimpleNamespace as NS

from algebra import UNIT, conservative, dissection, pair, pull, reduce
from geometry import EG, EM, J, grid, mu, su
from inputs import SCALE, Q
from mesh import norm, triangles
from topology import names

theta = Q(".99")
cr = Q(".1893")
eps = Q(".007")
tau = Q(".22")


def trace_minor(row, ratio):
    # A free constant can be subtracted from rv before estimating the cross
    # term with zero-mean e. Use a midpoint proposal c(v), then integrate
    # (rv-c(v))^2 directly. No interval product of two uncertain moments.
    c = [(x + y) / 2 for x, y in row[:2]]

    def bound(i, j, op):
        l = [(1, i + j), (-ratio, 3 + i + j), (ratio * c[i], j), (ratio * c[j], i)]
        return sum(op(v * row[k][0], v * row[k][1]) for v, k in l) - ratio * c[i] * c[j]

    l = bound(0, 1, min)
    r = bound(0, 1, max)
    return bound(0, 0, min) - (r - l) / 2, (l + r) / 2, bound(1, 1, min) - (r - l) / 2


def endpoint(t, x, y):
    a, b, c = ((z // 21, z % 21) for z in [x, y, next(p for p in t.v if p != x and p != y)])
    e = tuple(r - s for r, s in zip(b, a))
    w = tuple(r - s for r, s in zip(c, b))
    d = tuple(r - s for r, s in zip(c, a))
    assert sum(u * u for u in e) == sum(u * u for u in w) == 1 and sum(u * u for u in d) == 2
    a2 = max(norm(t.inv, e, e), norm(t.inv, d, d))
    y2 = norm(t.inv, w, w)
    L = cr**2 * max(a2, y2)
    U = 2 * L + 2 * su(a2 * L)
    return 4 * L + 4 * su(a2 * U) + 2 * su(y2 * U)


def base(mom, cost, delta, price=0):
    assert 0 < delta < 1 and price >= 0
    boost = price > 0
    out = []
    k = G = D = Q(0)
    amin = 1
    for f, tt in enumerate(triangles()):
        stiff = defaultdict(Q)
        H = defaultdict(Q)
        d = [Q(0)] * 1240
        m = d.copy()
        W = d.copy()
        edges = [None] * 1240
        g = a0 = b0 = Q(0)
        used = set()
        margins = []
        for t in tt:
            c = cr * cr * t.r * t.d
            tr = cr * (1 + cr) * t.d / t.area
            stroke = 1 - EG - t.g
            assert stroke >= theta
            vbase = t.V / delta
            rem = stroke - (1 + 1 / eps) * c * (vbase + t.m)
            a0 += t.area * t.l
            g += t.area * ((t.l + t.r) / 2) ** 2 / t.l
            b0 += t.area * ((t.r - t.l) / 2) ** 2 / t.l
            nr = 0
            for j, z in enumerate(t.ix):
                assert edges[z] in (None, t.edges[j])
                edges[z] = t.edges[j]
                mass = t.r * t.area / 3
                m[z] += mass
                W[z] += (t.l + t.r) * t.area / 6
                d[z] += t.cap / 3
                stiff[z, z] -= (1 + eps) * (vbase + t.m) * mass
                if boost:
                    H[z, z] += price * (1 + eps) * vbase * mass
                for i in range(j + 1):
                    pos = pair(z, t.ix[i])
                    stiff[pos] += 4 * stroke * t.st[i][j]
                if z < 1160:
                    continue
                q, jj = divmod(z - 1160, 20)
                name = names[f][q]
                if name in ("", "8"):
                    continue
                nr += 1
                x, y = t.edges[j]
                if name.startswith("-"):
                    name = name[1:]
                    jj = 19 - jj
                    x, y = y, x
                if jj == 19:
                    x, y = y, x
                edge = name, jj
                assert edge not in used
                used.add(edge)
                tip = jj == 19 or (jj == 0 and "12" not in name)
                rem -= tau + cost[edge] * (endpoint(t, x, y) if tip else tr)
                # CR coordinates are indexed by opposite vertices.
                xm = t.ix[t.v.index(x)]
                ym = t.ix[t.v.index(y)]
                aa, ab, bb = trace_minor(mom[edge], tr / tau)
                stiff[z, z] += aa
                stiff[pair(z, ym)] += ab
                stiff[pair(z, xm)] -= ab
                stiff[xm, xm] += bb
                stiff[ym, ym] += bb
                stiff[pair(xm, ym)] -= bb
            assert nr <= 1 and rem > 0
            margins.append((rem, c))
            k = max(k, c / rem)
            amin = min(amin, rem)
        assert len(used) == [60, 40, 40][f] and all(edges) and min(m) > 0
        assert sum(d) == sum(t.cap for t in tt)
        G = max(G, g / a0)
        D = max(D, b0 / a0)
        # Equivalent coefficient obtained by simplifying k_b=(1-delta)/delta.
        omega = (
            (1 + eps) * (1 - delta) / (delta * ((1 - delta) * sum(d) + delta * mu[f]))
            if f < 2
            else Q(0)
        )
        assert omega * sum(d) <= (1 + eps) / delta
        out.append(
            NS(
                f=f,
                K=stiff,
                H=H,
                m=m,
                W=W,
                d=d,
                edges=edges,
                omega=omega,
                area=a0,
                delta=delta,
                price=price,
                margins=margins,
            )
        )
    assert amin > Q(".66318")
    B2 = ((1 + J) * su(D) + J * su(G)) ** 2
    return NS(loc=out, k=k, amin=amin, G=G, D=D, B2=B2, boost=boost)


def matvec(M, v):
    out = [Q(0)] * 1240
    for (i, j), c in M.items():
        out[i] += c * v[j]
        if i != j:
            out[j] += c * v[i]
    return out


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def compress(t, lam, pen, reps=None, trace="all"):
    # 1240 CR, pressure difference, plus 1 (or 2 independent) bulk centers.
    # Additional y columns test all representatives of a fixed type in one
    # elimination. Only one will be active at a time for each actual patch.
    boost = reps is not None
    a = t.K.copy()
    if boost:
        for ij, x in t.H.items():
            a[ij] -= x
    nc = (1 + int(boost)) * int(t.f != 2)
    for i in range(1240):
        a[i, i] -= lam * t.m[i]
        if pen:
            a[i, 1240] += t.W[i]
        for j in range(nc):
            a[i, 1241 + j] += t.d[i]
    a[1240, 1240] = -t.area / pen if pen else Q(-1)  # discarded column in p=0 sectors
    if nc:
        a[1241, 1241] = -1 / t.omega
        if boost:
            a[1242, 1242] = -1 / (t.price * t.omega)
    total = 1241 + nc
    slot = {}
    Hq = Mq = Q(0)
    if boost:
        for key, T, n in reps:
            v = [Q(T[i] + T[j], 2 * SCALE) for i, j in t.edges]
            s = dot(t.d, v)
            Ht = matvec(t.H, v)
            for i, q in enumerate(Ht):
                a[i, total] = q
            if nc:
                a[1242, total] = -s
            a[total, total] = -dot(Ht, v)
            Hq += n * (dot(Ht, v) - t.price * t.omega * s * s)
            Mq += n * (
                (1 + eps) / t.delta * sum(x * y * y for x, y in zip(t.d, v)) - t.omega * s * s
            )
            slot[key] = total - 1160
            total += 1
    # Every internal pivot must be positive. Rounding gives a lower Schur matrix.
    order = dissection(tuple(t.edges[:1160])) + list(range(1160, total))
    a, neg, pm, ops = reduce(conservative(a), order, 1160, require_pd=True)
    assert neg == 0
    length = total - 1160
    ntr = 20
    if trace != "all":
        rows, ntr = trace_coordinates(trace)
        cut = 80 - 4 * ntr
        rows += [{i: 1} for i in range(80, length)]
        out = defaultdict(int)
        pull(out, a, rows)
        a, ng, mn, work = reduce(conservative(out, 1), list(range(length)), cut, require_pd=True)
        assert ng == 0
        pm = min(pm, mn)
        ops += work
        length -= cut
        slot = {k: i - cut for k, i in slot.items()}
    return NS(A=a, pm=pm, work=ops, n=length, ntr=ntr, slot=slot, nc=nc, H=Hq, T=Mq)


def trace_coordinates(trace):
    """Mean and first moment of the segment averages. Local rows written in terms
    of a basis of the discarded kernel followed by retained variables.
    """
    widths = [b - a for a, b in itertools.pairwise(grid)]
    rows = [{} for i in range(80)]
    if trace == "two":
        n = 2
        slope = [1 - a - b for a, b in itertools.pairwise(grid)]
        assert sum(d * x for d, x in zip(widths, slope)) == 0
        for q in range(4):
            r = 72 + 2 * q
            for i in range(20):
                rows[20 * q + i] = {r: 1, r + 1: slope[i]}
            k = q * 18
            # Two pivot segments 6 and 13 have opposite slopes.
            for i in range(20):
                if i in (6, 13):
                    continue
                rows[20 * q + i][k] = 1
                for j in (6, 13):
                    rows[20 * q + j][k] = -widths[i] * (1 + slope[i] / slope[j]) / (2 * widths[j])
                k += 1
            for j in range(q * 18, k):
                for w in ([1] * 20, slope):
                    assert (
                        sum(widths[i] * w[i] * rows[20 * q + i].get(j, 0) for i in range(20)) == 0
                    )
    else:
        raise ValueError(trace)
    return rows, n


def coarse(b, lam, pen):
    assert not b.boost
    matrices = [compress(t, lam, pen, trace="two") for t in b.loc]
    return NS(matrices=matrices, trace="two", lam=lam, pen=pen, C=0, boost=False)


def assemble(space, local):
    blocks, r, p, _ncr, _pp = space
    n = local.matrices[0].ntr
    nt = n * r
    count = nt + p
    if p:
        assert local.pen > 0
    y = count + sum(local.matrices[f].nc for k, f, *_ in blocks)
    a = defaultdict(int)
    for k, f, m, sides, w in blocks:
        M = local.matrices[f]
        v = []
        for q, row in enumerate(sides):
            rev = names[f][q].startswith("-")
            for i in range(n):
                j = i
                fac = 1
                if rev:
                    if local.trace == "two":
                        fac = (-1) ** i
                    else:
                        j = n - 1 - i
                v.append({b * n + j: fac * z for b, z in row.items()})
        v.append({nt + i: z for i, z in w.items()})
        v.extend({count + i: 1} for i in range(M.nc))
        count += M.nc
        if local.boost:
            v.extend({} for _ in M.slot)
            v[M.slot[k]] = {y: 1}
        assert len(v) == M.n
        pull(a, M.A, v, m)
    assert y == count
    if local.boost:
        a[y, y] += local.C * UNIT
        count += 1
    a = conservative(a, 1)
    # Negative columns after interior elimination may acquire cross terms.
    # Verify strict negative definiteness independently with the opposite matrix.
    aux = {(i - nt, j - nt): -v for (i, j), v in a.items() if i >= nt}
    d = count - nt
    if d:
        _, m, _, _ = reduce(aux, list(range(d)), d, True)
        assert not m
    return a, count, d


def transfer(b, lam, pen, k=None):
    if k is None:
        assert not b.boost
        k = b.k
    paid = 13 * pen * k * b.G
    loss = Q(13, 12) * pen * b.B2
    assert 0 <= paid < 1
    value = (1 / (1 / lam + k / (1 - paid)) - EM - loss) / (1 + J)
    assert value > 0
    return value
