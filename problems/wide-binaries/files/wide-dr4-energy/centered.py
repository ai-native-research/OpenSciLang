"""Extra sufficient exclusion test near inflation thresholds. See methods.md.
Only used for the main physical model. Builds on wide-orbit-feasibility/search.py
by the same author. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from functools import lru_cache

from energy import A, dot, m, norm, search, sq


@lru_cache(maxsize=1)
def concavity():
    _, b, c, d, e = m.ML
    for j in range(2048):
        g = 6 + A(21) / 8192 * A(j).union(A(j + 1))
        k = -A(5) / 2 * (b + g * (2 * c + g * (3 * d + 4 * e * g)))
        second = 2 * c + g * (6 * d + 12 * e * g)
        m.need(0 < k and k * k - k + 25 * second / (4 * m.LN10) < 0, "flux concavity")


def photometry(s, p):
    """Mass at nominal flux and its parallax derivative."""
    g = s.mag(p, 0)
    _, b, c, d, e = m.ML
    h = b + g * (2 * c + g * (3 * d + 4 * e * g))
    mass = m.light(g)
    return mass, 5 * mass * h / p


def project(s, n):
    return dot(s.g0, n), dot(s.a, n), sq(dot(s.b, n)) + sq(dot(s.c, n))


class Tight(search.Decision):
    def exclude(self, x, y, remaining, depmin, n):
        if super().exclude(x, y, remaining, depmin, n):
            return True
        if not remaining > 0 or x.rad() > 1 or y.rad() > 1:
            return False
        n = tuple(map(A, n))
        a = self.a
        l, r = a.l, a.r
        g, u, c = project(l, n)
        h, v, d = project(r, n)
        z = 4 * sq(a.sh)
        H = sq(a.e)
        E = norm(*n) * (2 * m.V0 * self.factor / m.D0).sqrt()
        V = self.b * abs(n[0])
        p, q, z1, z2 = a.parameters(x, y)
        if not (p > 0 and q > 0):
            return False
        L, Lp = photometry(l, p)
        U, Uq = photometry(r, q)
        mass = L + U
        s2 = H * sq(y.abs_lower()).union(sq(y.abs_upper())) + z * p * q
        if not (mass > 0 and s2 > 0):
            return False
        s = s2.sqrt()
        esc = E * (p * q * mass / s).sqrt()
        # Constant throughout this box. Valid for feasible fluxes by the
        # tangent bound at zero. Young's inequality handles both fluxes.
        k1, k2 = (p * Lp / (2 * l.fg)).abs_upper(), (q * Uq / (2 * r.fg)).abs_upper()
        kk = (sq(E) * p * q * (sq(k1) + sq(k2)) / (4 * s * mass)).upper()
        t = ((c / sq(p.mid()) + d / sq(q.mid()) + kk) / remaining).sqrt().mid() / 2
        if not t > 0:
            return False

        def derivative(P, Q, Z1, Z2, Y, B):
            slope = v * Z2 / q - u * Z1 / p + (g + u * z1) * P / sq(p) - (h + v * z2) * Q / sq(q)
            log_s = (2 * H * y * Y + z * (P * q + p * Q)) / (2 * s2)
            speed = esc * ((Lp * P + Uq * Q) / mass + P / p + Q / q - log_s) / 2
            return slope - speed + (c * P / p**3 + d * Q / q**3) / (2 * t) + 2 * t * B

        dx = derivative(a.px, a.px, a.b, a.a, 0, x)
        dy = derivative(a.pl, -a.pr, a.a, -a.b, 1, y - a.d0)
        X, Y = x.mid(), y.mid()
        P, Q, Z1, Z2 = a.parameters(X, Y)
        speed = (
            E
            * (
                (m.light(l.mag(P, 0)) + m.light(r.mag(Q, 0)))
                * P
                * Q
                / (H * sq(Y) + z * P * Q).sqrt()
            ).sqrt()
        )
        margin = (h + v * Z2) / Q - (g + u * Z1) / P - V - speed
        margin -= t * (sq(self.r) - sq(X) - sq(Y - a.d0)) + (c / sq(P) + d / sq(Q) + kk) / (4 * t)
        return margin > dx.abs_upper() * x.rad() + dy.abs_upper() * y.rad()

    def run(self):
        """Exclude only. Shrink the depth coordinate quickly near zero."""
        a = self.a
        m.need(a.bound >= self.r == 5 and self.cap == 50 and self.depth is None, "main case")
        concavity()
        for source in (a.l, a.r):
            m.need(
                source.fixed is None and 6 < source.bright and source.faint < A(45) / 4,
                "flux domain",
            )
        Y = A(1)
        while not Y > abs(a.d0) + 5:
            Y *= 2
        todo = [(A(-5), A(5), -Y, Y, 0)]
        while todo:
            x0, x1, y0, y1, level = todo.pop()
            self.stats["visited"] += 1
            if level > 108 or self.stats["visited"] > self.stop:
                raise RuntimeError((a.i, level, self.stats))
            x, y = x0.union(x1), y0.union(y1)
            remaining = (25 - sq(x.abs_lower()) - sq((y - a.d0).abs_lower())).upper()
            if remaining < 0:
                continue
            mean = a.p0 + a.px * x + a.pm * y
            m.need(mean > 0, "positive mean")
            depmin = a.yfac * y.abs_lower() / mean.upper()
            X, Y = (x0 + x1) / 2, (y0 + y1) / 2
            m.need(x0 < X < x1 and y0 < Y < y1, "subdivision")
            p, q, _, v = search.velocity(a, X, Y)
            cols = [tuple(map(float, c)) for c in search.free_columns(a, p, q)]
            n = search.direction(
                tuple(map(float, v)), cols, float(self.b), float(remaining.sqrt())
            )
            if self.exclude(x, y, remaining, depmin, n):
                continue
            weight = max(1.0, float(a.yfac / mean.upper() / (1 + depmin)))
            if float(y1 - y0) * weight > float(x1 - x0):
                todo.extend(((x0, x1, y0, Y, level + 1), (x0, x1, Y, y1, level + 1)))
            else:
                todo.extend(((x0, X, y0, y1, level + 1), (X, x1, y0, y1, level + 1)))
