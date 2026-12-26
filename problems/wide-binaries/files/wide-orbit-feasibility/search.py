"""Joint feasibility. Binary64 chooses candidate directions and feasible points.
Only Arb inequalities decide feasibility/exclusion. See proof.md for details.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6).
"""

import math
from collections import Counter, deque

import orbit as m
from orbit import A, dot, light, need, norm, sq

ZERO = (A(0),) * 8


def direction(v, columns, b, radius):
    """Maximize a support bound on the circle, approximately. No proof via this maximization."""
    xx, yy, xy = (sum(c[i] * c[j] for c in columns) for i, j in ((0, 0), (1, 1), (0, 1)))
    if b is None:
        return 0.0, math.copysign(1.0, v[1])

    def score(x, y):
        n2 = xx * x * x + yy * y * y + 2 * xy * x * y
        return x * v[0] + y * v[1] - b * abs(x) - radius * math.sqrt(max(0.0, n2))

    def at(t):
        return score(math.cos(t), math.sin(t))

    # Include the cusp and refine around the strongest direction.
    t = math.atan2(v[1], v[0])
    w = math.pi / 4
    mid = max((t + i * w for i in range(8)), key=at)
    lo, hi = mid - w, mid + w
    for _ in range(23):
        a, d = (2 * lo + hi) / 3, (lo + 2 * hi) / 3
        if at(a) > at(d):
            hi = d
        else:
            lo = a
    u = (hi + lo) / 2
    return max(
        ((math.cos(u), math.sin(u)), (0.0, 1.0), (0.0, -1.0), (math.cos(t), math.sin(t))),
        key=lambda p: score(*p),
    )


def velocity(pair, x, y):
    """Nominal projected velocity including the part conditioned on the parallaxes."""
    p, q, z1, z2 = pair.parameters(x, y)
    half = pair.e * y / 2
    mean = pair.p0 + pair.px * x + pair.pm * y
    inv = 1 / (p * q)
    l, r = pair.l, pair.r
    v = tuple(
        (mean * pair.gdif[j] + half * pair.gsum[j] + p * z2 * r.a[j] - q * z1 * l.a[j]) * inv
        for j in (0, 1)
    )
    return p, q, mean, v


def free_columns(pair, p, q):
    return tuple(
        (x / t, y / t)
        for (x, y), t in ((pair.l.b, -p), (pair.l.c, -p), (pair.r.b, q), (pair.r.c, q))
    )


class Decision:
    def __init__(self, pair, radius, tenths, cap=50, depth=None, stop=50000):
        self.a = pair
        need(0 < radius <= 8 and 0 < tenths and (cap is None or cap >= 0), "parameters")
        self.r = radius
        self.factor = A(tenths) / 10
        self.cap = cap
        self.b = None if cap is None else 2 * pair.sh * cap
        self.depth = depth
        self.stop = stop
        self.stats = Counter()
        self.max_level = 0

    def accepts(self, point):
        cost, depth, needmass = self.a.witness(point, self.cap)
        return (
            cost <= sq(self.r)
            and needmass < self.factor
            and (self.depth is None or abs(depth) <= self.depth)
        )

    def guess(self, x, y, rem, p, q, u):
        """Try using up the remaining budget in a supporting direction."""
        cols = [tuple(map(float, c)) for c in free_columns(self.a, p, q)]
        b = None if self.b is None else float(self.b)
        v = tuple(map(float, u))
        n = direction(v, cols, b, math.sqrt(max(0.0, float(rem))))
        along = dot(v, n) - (0 if b is None else b * abs(n[0]))
        if rem <= 0:
            return n, None
        # Allocation to flux errors is optional. Here start at zero.
        coeff = tuple(dot(n, c) for c in cols)
        c2 = dot(coeff, coeff)
        step = min(math.sqrt(max(0.0, float(rem)) / c2), max(0.0, along / c2))
        point = (x, y, *(A(-g * step * (1 - 1e-10)) for g in coeff), A(0), A(0))
        return n, point

    def exclude(self, x, y, remaining, depmin, n):
        """Sufficient certificate of exclusion for the entire x,y rectangle."""
        p, q, _mean, u = velocity(self.a, x, y)
        need(p > 0 and q > 0, "parallax denominator")
        l, r = self.a.l, self.a.r
        dmin = m.D0 * self.a.sh * (1 / p.upper() + 1 / q.upper()) * (1 + sq(depmin)).sqrt()
        pl = max(p.lower(), (l.p - l.e * self.r).lower())
        ql = max(q.lower(), (r.p - r.e * self.r).lower())
        total = light(l.mag(pl, 0)) + light(r.mag(ql, 0))
        escape = (2 * m.V0 * self.factor * total / dmin).sqrt()
        # m_i(f) <= m_i(0) + L_i max(f,0). Concavity of sqrt handles both fluxes.
        scale = escape / (2 * total)
        n = tuple(map(A, n))
        size = norm(*n)
        penalty = A(0) if self.b is None else self.b * abs(n[0])
        need(size > 0 and (self.b is not None or n[0] == 0), "support vector")
        # Bound each projection before dividing by parallax.
        budget = sq(scale * size) * (sq(l.lip) + sq(r.lip))
        for s, z in ((l, pl), (r, ql)):
            budget += (sq(dot(s.b, n)) + sq(dot(s.c, n))) / sq(z)
        support = dot(u, n) - penalty
        return support > size * escape + (budget * remaining).sqrt()

    def run(self):
        """Search rectangles in the orthogonal parallax coordinate and true difference."""
        if self.accepts(ZERO):
            self.stats["origin"] += 1
            return ZERO
        a = self.a
        rad = A(self.r)
        Y = 2 * rad
        while not Y > abs(a.d0) + rad:
            Y *= 2
        if self.depth is not None:
            if self.depth == 0:
                Y = A(0)
            else:
                pmax = (a.l.p + a.r.p + (a.l.e + a.r.e) * rad) / 2
                while Y * a.yfac > 2 * pmax * self.depth:
                    Y /= 2
        queue = deque([(-rad, rad, -Y, Y, 0)])
        while queue:
            x0, x1, y0, y1, lev = queue.popleft()
            self.max_level = max(self.max_level, lev)
            self.stats["visited"] += 1
            if self.stats["visited"] > self.stop or lev > 84:
                raise RuntimeError(
                    (
                        a.i,
                        self.r,
                        self.factor,
                        self.cap,
                        self.depth,
                        self.stats,
                        (x0, x1, y0, y1),
                        lev,
                    )
                )
            x = x0.union(x1)
            y = y0.union(y1)
            rem = (sq(rad) - sq(x.abs_lower()) - sq((y - a.d0).abs_lower())).upper()
            if rem < 0:
                self.stats["budget"] += 1
                continue
            mean = a.p0 + a.px * x + a.pm * y
            need(mean > 0, "positive parallax")
            depmin = a.yfac * y.abs_lower() / mean.upper()
            if self.depth is not None and depmin > self.depth:
                self.stats["depth"] += 1
                continue
            xc, yc = (x0 + x1) / 2, (y0 + y1) / 2
            need(x0 < xc < x1 and (y0 < yc < y1 or y0 == yc == y1 == 0), "no gap")
            p, q, _, v = velocity(a, xc, yc)
            rest = sq(rad) - sq(xc) - sq(yc - a.d0)
            n, point = self.guess(xc, yc, rest, p, q, v)
            if point is not None and self.accepts(point):
                self.stats["found"] += 1
                return point
            if (y0 == 0 or y1 == 0) and yc != 0 and sq(xc) + sq(a.d0) < sq(rad):
                pt, qt, _, vt = velocity(a, xc, A(0))
                _, on_sky = self.guess(xc, A(0), sq(rad) - sq(xc) - sq(a.d0), pt, qt, vt)
                if on_sky is not None and self.accepts(on_sky):
                    self.stats["found"] += 1
                    return on_sky
            if self.exclude(x, y, rem, depmin, n):
                self.stats["escape"] += 1
                continue

            # Prefer splitting the difference while the range crosses the
            # tiny near-sky-plane region. The heuristic only orders cuts.
            dy = float(y1 - y0)
            dx = float(x1 - x0)
            split = dy > 0 and (
                dy > dx
                or (
                    dy > 0.25 * (1 + abs(float(depmin))) * float(mean / a.yfac)
                    and dx < max(0.125, math.sqrt(8 * dy))
                )
            )
            if split:
                one = (x0, x1, y0, yc, lev + 1)
                two = (x0, x1, yc, y1, lev + 1)
                if yc >= 0:
                    one, two = two, one
            else:
                one = (x0, xc, y0, y1, lev + 1)
                two = (xc, x1, y0, y1, lev + 1)
                if xc >= 0:
                    one, two = two, one
            queue.extend((two, one))
        return None
