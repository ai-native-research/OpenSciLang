"""Bounds on mean stiffness for Kelvin M via Coons first variation, exact arithmetic."""

from functools import lru_cache
from itertools import pairwise, product
from types import SimpleNamespace as NS

from boundary import POINT_ERR, A, D, G, U, coarse, s2, s3, s5, size, vadd, vmul, vsub
from geometry import fmt, grid, su, up
from inputs import Q
from mesh import triangles


def proj(f, v, cyc=False):
    x, y, z = v if not cyc else (v[2], v[0], v[1])
    a = [((z - 2 * x) / s5, y), ((z - x) / s2, -(x + y + z) / s3), (y, -z)][f]
    return tuple(round(z * G) for z in a)


def build_arcs(n, N):
    arcs = {k: coarse(k, N, n) for k in ("12", "24", "48")}
    H = n * 1000
    order = [int(k * 1000) for k in grid]
    co = [a * n + j * (b - a) for a, b in pairwise(order) for j in range(n)] + [H]
    assert co == [H - z for z in co[::-1]]

    def arc(f, key, cyc=False, flip=False):
        # position at each fine node in units 1/(G*H), constant velocity in 1/G.
        chunks, gap = arcs[key]
        chunks = list(chunks)
        v = [proj(f, r[1], cyc) for r in chunks]
        end = U if key == "48" else A
        Y = [vmul(proj(f, end, cyc), H)]
        for r, x, b0, a0 in zip(chunks[::-1], v[::-1], co[:0:-1], co[-2::-1], strict=True):
            assert r[0] * H == b0 - a0
            Y.append(vsub(Y[-1], vmul(x, b0 - a0)))
        Y.reverse()
        start = {"12": None, "24": D, "48": A}[key]
        head = size(vsub(Y[0], vmul(proj(f, start, cyc), H))) / (G * H) if start else Q(1)
        if key == "48":
            assert head < Q("1e-10")
        err = gap + POINT_ERR
        tot = sum(r[2] for r in chunks)
        p = Q(0)
        for k0, r in enumerate(chunks):
            q = min(head + p, tot - p - r[2])
            # In each bin the fluctuating part needs to be counted only once.
            chunks[k0] = (*r[:6], up(err + r[3] + q))
            p += r[2]
        left = up(min(head, tot) + err)
        if flip:
            Y = Y[::-1]
            v = [vmul(z, -1) for z in v[::-1]]
            chunks = chunks[::-1]
        return NS(Y=Y, V=v, err=chunks, gap=gap, start=left)

    def line(x, y, error):
        # x,y positions themselves may differ by sub-unit rounding after projecting the slope.
        d = tuple(round(Q(q, H)) for q in vsub(y, x))
        tr = up(error + Q("2e-10"))
        nodes = [vadd(x, vmul(d, s)) for s in co]
        w = [Q(b - a, H) for a, b in pairwise(co)]
        return NS(
            Y=nodes,
            V=[d] * len(w),
            err=[(z, None, tr * z, tr * z, tr * tr * z, 0, tr) for z in w],
            gap=Q(0),
            start=tr,
        )

    f1 = (arc(0, "48", True), arc(0, "12"), arc(0, "48", flip=True))
    f2 = (
        line(vmul(proj(1, (Q(1, 2),) * 3), H), vmul(proj(1, U), H), POINT_ERR),
        arc(1, "24"),
        arc(1, "48", flip=True),
    )
    top = arc(2, "12")
    f3 = (line(vmul(proj(2, (0, 0, 1)), H), top.Y[0], top.start), arc(2, "24"), top)
    # The F3 top-left corner S has an additional error from integrating arc 12.
    return co, [f1, f2, f3], top.start


def moment(A, B, C, H, co, n, i, j, diagonal, right):
    # Split a coarse triangle into n^2 similar triangles. On each subtriangle
    # of this construction the proxy D(Phi) is affine.
    vv = [0] * 4
    sq = [0] * 3
    count = 0
    P01, P11 = C.Y[0], C.Y[-1]
    d = vsub(P11, P01)
    for r, q in product(range(n), repeat=2):
        a = n * i + r
        b = n * j + q
        if not diagonal:
            if (right and r < q) or (not right and r > q):
                continue
            cut = r == q
        else:
            if (right and r + q < n - 1) or (not right and r + q > n - 1):
                continue
            cut = r + q == n - 1
        # velocities scaled by G*H^2
        h = vsub(vmul(C.V[a], H), d)
        DX = [vadd(vmul(vsub(B.Y[k], A.Y[k]), H), vmul(h, co[k])) for k in (b, b + 1)]
        DY = []
        for k0 in (a, a + 1):
            u = co[k0]
            y = vadd(vmul(A.V[b], (H - u) * H), vmul(B.V[b], u * H))
            z = vsub(vmul(vsub(C.Y[k0], P01), H), vmul(d, u))
            DY.append(vadd(y, z))
        v = [DX[y] + DY[x] for x, y in [(0, 0), (1, 0), (0, 1), (1, 1)]]
        for hit in (right,) if cut else (False, True):
            omit = (0 if hit else 3) if diagonal else (2 if hit else 1)
            tri = [t for k0, t in enumerate(v) if k0 != omit]
            z = tuple(map(sum, zip(*tri)))
            for a0 in range(4):
                vv[a0] += z[a0]
            for x, y, u, w in tri + [z]:
                sq[0] += x * x + y * y
                sq[1] += x * u + y * w
                sq[2] += u * u + w * w
            count += 1
    assert count == n * n
    scale = G * H * H
    x, y, u, w = (Q(z, 3 * count * scale) for z in vv)
    pt = (x * x + y * y, x * u + y * w, u * u + w * w)
    var = tuple(Q(z, 12 * count * scale * scale) - d0 for z, d0 in zip(sq, pt))
    assert x * w > u * y and min(var[0], var[2]) >= 0 and var[0] * var[2] >= var[1] * var[1]
    return pt, var


def velocities(E, i, n, high):
    # Normalized marginal density is 2x at the side with two vertices at x=1.
    rows = E.err[n * i : n * (i + 1)]
    assert len(rows) == n
    if not high:
        rows = rows[::-1]
    w = grid[i + 1] - grid[i]
    assert all(r[0] * n == w for r in rows)
    p = max(r[-1] for r in rows)
    s = [2 * sum(r[k] * (j + 1) for j, r in enumerate(rows)) / (n * w) for k in (3, 4)]
    return (
        p,
        up(s[0] + 2 * E.gap / w + Q("1e-10")),
        up(su(s[1]) + su(2 * max(r[5] for r in rows) * E.gap / w) + Q("1e-10")),
    )


def frob(M, N):
    return M[0] * N[0] + 2 * M[1] * N[1] + M[2] * N[2]


def det(A):
    return A[0] * A[2] - A[1] * A[1]


def alt(A):
    return A[2], -A[1], A[0]


def maxeig(A, B):
    tr = frob(A, B)
    return (tr + su(tr * tr - 4 * det(A) * det(B))) / 2


def gmetric(t, pt, var, dx, dy):
    # H=B/beta, det H=1. Trace-free projection on H.
    h = vmul(t.B, 1 / t.beta)
    assert det(h) == 1
    j = (t.l + t.r) / 2
    g = vmul(alt(pt), 1 / j)
    dev = vsub(g, vmul(h, frob(alt(h), g) / 2))
    assert frob(dev, alt(h)) == 0
    es, et = su(h[0]), su(h[2])
    linear = su(maxeig(pt, h)) * (es * dx[0] + et * dy[0]) / j
    quad = (su(frob(var, h)) + es * dx[1] + et * dy[1]) ** 2 / (2 * j)
    den = (1 / t.beta - t.beta) * (t.r - t.l) / (4 * j)
    slope = [Q(".11"), Q(".175"), 0][t.f]
    lift = t.r * slope**2 / (2 * t.beta * j * (1 + slope**2))
    drift = up(linear + quad + den + lift)
    # Elementary compatibility checks on the estimated tensor and area.
    assert su(-det(dev)) < drift + (1 / t.beta - t.beta) / 2
    return NS(
        h=h,
        j=j,
        pt=pt,
        var=var,
        dev=dev,
        linear=up(linear),
        quad=up(quad),
        den=up(den),
        lift=up(lift),
        drift=drift,
    )


@lru_cache(None)
def allmetrics(n=8, N=32):
    co, arcs, s_err = build_arcs(n, N)
    res = []
    for f, tt in enumerate(triangles()):
        A, B, C = arcs[f]
        E = s_err + POINT_ERR if f == 2 else 2 * POINT_ERR
        M = []
        for z, t in enumerate(tt):
            i, j = divmod(z // 2, 20)
            right = z % 2 == 0
            diag = (i, j) in [(0, 19), (19, 0)]
            hix = sum(int(x // 21 == i + 1) for x in t.v) == 2
            hiy = sum(int(x % 21 == j + 1) for x in t.v) == 2
            assert hix == right and hiy == (right == diag)
            L = velocities(A, j, n, hiy)
            R = velocities(B, j, n, hiy)
            T = velocities(C, i, n, hix)
            dx = [L[0] + R[0] + grid[j + 1] * (E + T[k]) for k in [1, 2]]
            dy = [(1 - grid[i]) * L[k] + grid[i + 1] * R[k] + T[0] + E for k in [1, 2]]
            pt, var = moment(A, B, C, n * 1000, co, n, i, j, diag, right)
            m = gmetric(t, pt, var, dx, dy)
            M.append(m)
        print(
            "G",
            f + 1,
            "integrated drift, components, max, area(model)",
            fmt(
                *[
                    sum(t.area * getattr(m, k) for t, m in zip(tt, M))
                    for k in ["drift", "linear", "quad", "den", "lift"]
                ],
                max(m.drift for m in M),
                sum(su(det(m.pt)) * t.area for t, m in zip(tt, M)),
            ),
        )
        res.append(M)
    return res
