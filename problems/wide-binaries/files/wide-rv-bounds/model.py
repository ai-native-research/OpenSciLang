"""Profile line-of-sight velocities at the native measurement position and at trial points.
CC BY 4.0, dainuofei with OpenAI Codex (GPT-6). See methods.md.
"""

import math
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "wide-orbit-feasibility"))
import cartesian
import orbit as m
import search
from orbit import A, dot, light, need, sq

sys.path.pop(0)

ZERO = search.ZERO
R = 5


def clip(x, bounds):
    if bounds is None:
        return x
    lo, hi = bounds
    return x.max(lo).min(hi)


@dataclass(frozen=True)
class Region:
    """Two finite intervals or free coordinates. 'diff' instead bounds v2-v1 only."""

    left: tuple | None = None
    right: tuple | None = None
    diff: tuple | None = None

    def __post_init__(self):
        if self.diff is not None:
            need(self.left is None and self.right is None, "region")
        for b in self.left, self.right, self.diff:
            if b is not None:
                need(b[0] <= b[1], "reversed interval")


def box(obs, k, b):
    if obs is None:
        return None
    value, err = obs
    h = k * err + b
    return value - h, value + h


def stars(observations, k=3, b=0.5):
    return Region(*(box(v, k, b) for v in observations))


def difference(observations, rho=-1, k=3, b=0.5):
    if None in observations:
        return Region()
    (v1, s1), (v2, s2) = observations
    # rho is -1, 0 or +1. For 0 take an Arb enclosure, not a rounded RMS.
    if rho == 0:
        w = k * (sq(A(s1)) + sq(A(s2))).sqrt() + 2 * b
        c = A(v2) - A(v1)
        return Region(diff=(c - w, c + w))
    need(abs(rho) == 1, "rho")
    w = k * abs(s2 - rho * s1) + 2 * b
    return Region(diff=(v2 - v1 - w, v2 - v1 + w))


def minimum(a, u, reg):
    """Profile an RV rectangle, including rays and point intervals.
    Clipping always gives admissible candidates. No decision of infeasibility here.
    """
    x, y, z = u
    s, c = a.sh, a.ch
    if reg.diff is not None or reg == FREE:
        return (A(0), y, z + c * clip(-z / c, reg.diff))
    if reg.right is None:
        # v2 free. Keep only the direction orthogonal to (s,0,c).
        d = c * x - s * z
        h = 2 * c * s
        r = d + h * clip(-d / h, reg.left)
        return c * r, y, -s * r
    if reg.left is None:
        d = c * x + s * z
        h = 2 * c * s
        r = d + h * clip(-d / h, reg.right)
        return c * r, y, s * r

    j = sq(c) - sq(s)
    vals = [(clip((z / c - x / s) / 2, reg.left), clip((-z / c - x / s) / 2, reg.right))]
    for v1 in reg.left:
        vals.append((v1, clip(j * v1 - s * x - c * z, reg.right)))
    for v2 in reg.right:
        vals.append((clip(j * v2 - s * x + c * z, reg.left), v2))
    vec = [(x + s * (v1 + v2), y, z + c * (v2 - v1)) for v1, v2 in vals]
    # Any one candidate can certify a solution.
    return min(vec, key=lambda v: float(dot(v, v)))


def free_motion(a, p, q):
    """Numerators of the contributions of b1,c1,b2,c2 divided by trial parallax."""
    return tuple(
        (sign * x / par, sign * y / par, -a.sh * x / (a.ch * par))
        for star, par, sign in ((a.l, p, -1), (a.r, q, 1))
        for x, y in (star.b, star.c)
    )


def velocity(a, x, y):
    # search.velocity avoids subtracting two broad, near-identical intervals.
    p, q, mean, (u, v) = search.velocity(a, x, y)
    _, _, z1, z2 = a.parameters(x, y)
    w = -a.sh / a.ch * ((a.l.g0[0] + a.l.a[0] * z1) / p + (a.r.g0[0] + a.r.a[0] * z2) / q)
    return p, q, mean, (u, v, w)


FREE = Region()


class State:
    """The admissible astrometric point does not depend on the spectroscopy."""

    def __init__(self, a, t):
        x, y, *_, f, g = t
        self.point = t
        self.cost = sq(x) + sq(y - a.d0) + sum(map(sq, t[2:]))
        if not self.cost <= R**2:
            return
        p, q, mean, v = velocity(a, x, y)
        cols = free_motion(a, p, q)
        self.xyz = tuple(j + dot(c, t[2:6]) for j, c in zip(v, zip(*cols)))
        r = m.D0 * a.sh * (1 / p + 1 / q) * (1 + sq(a.yfac * y / mean)).sqrt()
        mass = light(a.l.mag(p, f)) + light(a.r.mag(q, g))
        self.limit = m.V0 * 22 / 10 * mass / r

    def fits(self, a, reg):
        if not self.cost <= R**2:
            return False
        residual = minimum(a, self.xyz, reg)
        return dot(residual, residual) < self.limit


def limits(a, width=5, factor10=11, angles=False, drift=False):
    """Global necessary condition. No ellipsoid: grant each column its full range."""
    need(0 <= width <= 8, "width")
    s = a.sh
    sm, sp, cm = s, s, a.ch
    if angles:
        # ra_error is sigma(alpha*), a tangent-plane uncertainty; define this
        # test by dividing it by cos(delta_hat) for the RA coordinate.
        eps = sum((t.era / (m.PI * t.dec / 180).cos() + t.edec) for t in (a.l, a.r))
        eps *= width / (2 * m.D0)
        sm, sp = s - eps, s + eps
        cm = (1 - sq(sp)).sqrt()
    need(0 < sm and sp < 1, "angle range")
    mass = inv = tsum = A(0)
    for t in (a.l, a.r):
        low = t.p - width * t.e
        mass += light(t.mag(low, width))
        inv += 1 / (t.p + width * t.e)
        tsum += m.K * (m.norm(*t.local[0]) + width * m.norm(t.ea, t.eb)) / low
    vmax = (2 * m.V0 * factor10 * mass / (10 * m.D0 * sm * inv)).sqrt()
    maximum = (vmax + sp * tsum) / cm
    if not drift:
        return maximum
    # Time in au/(km/s). For an initially bound outer binary r > smin/2
    # throughout: a first crossing would require even more travel than this.
    time = A(6 * 31557600 * 1000) / 149597870700
    smin = m.D0 * sm * inv
    W = m.V0 * factor10 * mass / 10
    floor = smin - time * (4 * W / smin).sqrt()
    need(floor > smin / 2, "first crossing")
    speed = 1000
    accel = time * W / sq(floor)
    projection = []
    for star in a.l, a.r:
        lower = m.D0 / (star.p + width * star.e) - time * speed
        need(lower > 0, "distance")
        projection.append(time * speed**2 / lower)
    return maximum, accel, tuple(projection)


def gap(reg):
    """Distance of the admissible v2-v1 interval from zero."""
    if reg.diff is not None:
        l, h = reg.diff
    elif reg.left is not None and reg.right is not None:
        l, h = reg.right[0] - reg.left[1], reg.right[1] - reg.left[0]
    else:
        return A(0)
    return A(0).max(l).max(-h)


def certify_cartesian(a, row, state, reg):
    """Rebuild from native variables. RV extrema from least squares in ICRS."""
    total, _, inputs = cartesian.native(row, a, state.point)
    need(total <= 25 and abs(total - state.cost) < A("1e-18"), ("cost", a.i))
    n, x, u, m1 = cartesian.position(*inputs[0])
    r, y, v, m2 = cartesian.position(*inputs[1])
    d = m.sub(y, x)
    g = m.sub(v, u)
    plus, minus = cartesian.add(r, n), m.sub(r, n)
    avg = -dot(minus, g) / dot(minus, minus)
    diff = -2 * dot(plus, g) / dot(plus, plus)
    if reg.diff is not None:
        diff = clip(diff, reg.diff)
    trial = [(clip(avg - diff / 2, reg.left), clip(avg + diff / 2, reg.right))]
    for t in reg.left or ():
        b = -dot(r, m.sub(g, cartesian.scale(n, t)))
        trial.append((t, clip(b, reg.right)))
    for t in reg.right or ():
        b = dot(n, cartesian.add(g, cartesian.scale(r, t)))
        trial.append((clip(b, reg.left), t))

    def evaluate(h, k):
        q = tuple(i + k * j - h * l for i, j, l in zip(g, r, n))
        return dot(q, q)

    vmin = min((evaluate(*t) for t in trial), key=float)
    proj = minimum(a, state.xyz, reg)
    esc2 = A(132712440018000000000) * 22 * (m1 + m2) / (149597870700 * 10000000 * dot(d, d).sqrt())
    need(abs(esc2 - state.limit) < A("1e-18"), ("scale", a.i))
    need(abs(vmin - dot(proj, proj)) < A("1e-16"), ("profile", a.i))
    need(vmin < esc2, ("Cartesian energy", a.i))


def view(a, reg, xy):
    """A direction orthogonal to any unbounded RV motion. Also return its penalty."""
    i, j, k = map(A, xy)
    s, c = a.sh, a.ch

    def low(coef, bounds):
        return (coef * bounds[0]).min(coef * bounds[1])

    if reg.diff is not None:
        return (A(0), j, k), low(c * k, reg.diff)
    if reg == FREE:
        return (A(0), j, A(0)), A(0)
    if reg.right is None:
        return (c * i, j, -s * i), low(2 * c * s * i, reg.left)
    if reg.left is None:
        return (c * i, j, s * i), low(2 * c * s * i, reg.right)
    return (i, j, k), low(s * i - c * k, reg.left) + low(s * i + c * k, reg.right)


def excluded(a, reg, x, y, rem, vec):
    """Sufficient support inequality for the entire parallax rectangle."""
    p, q, h, v = velocity(a, x, y)
    need(p > 0 and q > 0 and h > 0, "parallax")
    n, bound = view(a, reg, vec)
    length = dot(n, n).sqrt()
    if not length > 0:
        return False
    lhs = dot(n, v) + bound
    if not lhs > 0:
        return False
    dep = a.yfac * y.abs_lower() / h.upper()
    rmin = m.D0 * a.sh * (1 / p.upper() + 1 / q.upper()) * (1 + sq(dep)).sqrt()
    pm = max(p.lower(), (a.l.p - a.l.e * R).lower())
    qm = max(q.lower(), (a.r.p - a.r.e * R).lower())
    mt = light(a.l.mag(pm, 0)) + light(a.r.mag(qm, 0))
    esc = (m.V0 * 22 / 10 * mt / rmin).sqrt()
    costsq = sum(sq(dot(n, col)) for col in free_motion(a, pm, qm))
    costsq += sq(length * esc / (2 * mt)) * (sq(a.l.lip) + sq(a.r.lip))
    return lhs > length * esc + (rem * costsq).sqrt()


def proposals(a, reg, x, y, iters=4):
    """Numerical proposals only. Every accepted inequality uses interval arithmetic."""
    p, q, _, u = velocity(a, x, y)
    rem = max(0.0, float(25 - sq(x) - sq(y - a.d0)))
    cols = free_motion(a, p, q)
    v = u
    t = None
    for _ in range(iters):
        n = minimum(a, v, reg)
        if reg.diff is None and ((reg.left is None) != (reg.right is None)):
            vec = (float(n[0] / a.ch), float(n[1]), 0.0)
        else:
            vec = tuple(map(float, n))
        yield vec, t
        coefs = tuple(float(dot(n, col)) for col in cols)
        n2 = dot(coefs, coefs)
        if rem <= 0 or n2 <= 0:
            return
        # Minimise the supporting projection with the available PM budget.
        step = min(math.sqrt(rem / n2), float(dot(n, n)) / n2)
        delta = tuple(A(-j * step * (1 - 1e-9)) for j in coefs)
        t = (x, y, *delta, A(0), A(0))
        v = tuple(j + dot(c, delta) for j, c in zip(u, zip(*cols)))


def split(a, reg, stats, cap=30000):
    """Cover the disk in x,y, or find a strict witness. A limit is never a decision."""
    need(abs(a.d0) + 5 < 16, "initial y range")
    stack = [(A(-5), A(5), A(-16), A(16), 0)]
    nodes = 0
    while stack:
        L, H, D, U, level = stack.pop()
        nodes += 1
        stats["boxes"] += 1
        need(nodes <= cap and level < 96, ("unresolved", a.i, nodes, level))
        x, y = L.union(H), D.union(U)
        rem = (25 - sq(x.abs_lower()) - sq((y - a.d0).abs_lower())).upper()
        if rem < 0:
            continue
        xc, yc = (L + H) / 2, (D + U) / 2
        need(L < xc < H and D < yc < U, "split")
        for vec, pt in proposals(a, reg, xc, yc, 5 if level > 10 else 2):
            z = State(a, pt) if pt is not None else None
            if z is not None and z.fits(a, reg):
                return z
            if excluded(a, reg, x, y, rem, vec):
                break
        else:
            # The escape speed changes most rapidly near y=0.
            dx, dy = float(H - L), float(U - D)
            scale = float(a.p0 / a.yfac) + float(y.abs_lower())
            if dy > dx or (dy > 0.25 * scale and dx < max(0.125, math.sqrt(8 * dy))):
                b = [(L, H, D, yc, level + 1), (L, H, yc, U, level + 1)]
                if yc < 0:
                    b.reverse()
            else:
                b = [(L, xc, D, U, level + 1), (xc, H, D, U, level + 1)]
                if xc < 0:
                    b.reverse()
            stack.extend(reversed(b))
    return None


class Evaluate:
    """One cache of candidate states for one pair, shared across all speed models."""

    def __init__(self, row, old, base, stats, agis=False):
        a = self.a = Updated(row) if agis else m.Pair(row, old)
        self.row = row
        self.stats = stats
        self.states = [State(a, ZERO)]
        self.dmax = limits(a)
        self.base = base
        self.no = {}
        self.before = {}
        for cap, key in ((None, "free"), (50, "main")):
            pt = search.Decision(a, 5, 11, cap=cap).run()
            need(base is None or (pt is None) == (base[key] == "N"), ("baseline", a.i, key))
            self.no[cap] = pt is None
            self.before[cap] = pt
            if pt is not None and pt != ZERO:
                self.states.append(State(a, pt))

    def test(self, reg):
        """Return a proof label and, for constructive cases, an admissible state."""
        a = self.a
        if self.no[None]:
            return "F", None
        if gap(reg) > self.dmax:
            return "D", None
        if self.no[50] and reg.diff is None:
            # If just one velocity is bounded, the other must still be close
            # for a bound state. Enclose the mean, then reuse the old proof.
            for interval in reg.left, reg.right:
                if interval is None:
                    continue
                lim = max(abs(v).upper() for v in interval) + self.dmax / 2
                for cap, key in ((50, "main"), (100, "rv100"), (500, "rv500"), (1000, "rv1000")):
                    if lim <= cap:
                        if cap not in self.no:
                            pt = search.Decision(a, 5, 11, cap=cap).run()
                            need(
                                self.base is None or (pt is None) == (self.base[key] == "N"),
                                ("cap", a.i, cap),
                            )
                            self.no[cap] = pt is None
                        if self.no[cap]:
                            return "M", None
                        break
        for j, t in enumerate(self.states):
            if t.fits(a, reg):
                return ("Z" if j == 0 else "W"), t
        self.stats["searches"] += 1
        out = split(a, reg, self.stats)
        if out is None:
            return "S", None
        self.states.append(out)
        return "W", out

    def run(self, reg):
        label, state = self.test(reg)
        if state is not None:
            certify_cartesian(self.a, self.row, state, reg)
        self.stats[label] += 1
        return label, state


class Updated(m.Pair):
    """DR4 AGIS only, old photometry. Adapted from dainuofei's orbit.Pair.
    The old common-distance statistic u is not used or recomputed here.
    """

    def __init__(self, r):
        self.i = int(r["row1"])
        l, t = self.l, self.r = m.Star(r, 1), m.Star(r, 2)
        d = m.sub(l.sight, t.sight)
        self.sh = dot(d, d).sqrt() / 2
        self.ch = (1 - self.sh**2).sqrt()
        need(0 < self.sh < A(".01"), "DR4 angle")
        pole = m.unit(m.cross(l.sight, t.sight))
        for star in l, t:
            star.project(pole, self.ch)
        self.e = m.norm(l.e, t.e)
        self.a, self.b = l.e / self.e, t.e / self.e
        self.p0 = l.p * self.b**2 + t.p * self.a**2
        self.d0 = (l.p - t.p) / self.e
        self.px = l.e * self.b
        self.pl, self.pr = l.e * self.a, t.e * self.b
        self.pm = (self.pl - self.pr) / 2
        self.gdif = m.sub(t.g0, l.g0)
        self.gsum = tuple(x + y for x, y in zip(l.g0, t.g0))
        self.yfac = self.e * self.ch / (2 * self.sh)
