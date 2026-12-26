"""Shared geometry for the X-point tests. CC BY 4.0, dainuofei / OpenAI Codex (GPT-6)."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product

from model import (
    AREA,
    JREL,
    MIN_CURV,
    SCALE,
    SIGNS,
    display,
    edges,
    node,
    sqrt_up,
    v,
    vertices,
)

# We pay these three constants on the remainder after subtracting y*T.
GAMMA, ETA, H = F(".35"), F(".6"), F(4)
THETA = F(".99")
LAMBDA = (F("1.010"), F("1.2125"))
PENALTY = (F(4), F(0))


@dataclass
class Triangle:
    f: int
    p1: list
    cr: list
    z: list
    area: F
    det: F
    ell: F
    j0: F
    j1: F
    cap: F

    @property
    def beta(self):
        return self.det * self.ell


def mesh(src):
    """The same orientation and V_K as in patch.local, uniform .23 on F1,F2."""
    inner = src.ref[2]
    aux = iter(src.d["local_bounds"])
    out = []
    for f, i, j, vs, z, area, det, ell, j0, j1, lo in vertices(src.d):
        _, val, *_ = next(aux)
        active = [k for k, t in enumerate(lo) if t <= F(".085")]
        assert len(active) <= 1
        old = src.caps[f][active[0]][3] if active else F(0)
        val = F(val) - old if (i, j) not in v.TIPS[f] and f != 2 else F(0)
        assert val >= 0
        ids = []
        for r in range(3):
            edge = tuple(sorted(vs[:r] + vs[r + 1 :]))
            if edge in inner:
                ids.append(inner[edge])
            else:
                q, t = v.side(edge)
                ids.append(1160 + 20 * q + t)
        out.append(
            Triangle(f, [node(*p) for p in vs], ids, z, area, det, ell, j0, j1, val * j1 * area)
        )
    assert next(aux, None) is None and len(out) == 2400
    return out


def down(x):
    return F((x.numerator << 64) // x.denominator, 1 << 64)


def up(x):
    return -down(-x)


def tensors(t, gram):
    """Trace and eigenvalue difference of pooled, normalized gradient products."""

    def term(a, b):
        return sum(t.z[i][a] * gram[i][j] * t.z[j][b] for i, j in product(range(3), repeat=2)) / (
            4 * t.area * t.det
        )

    x, u, z = term(0, 0), term(0, 1), term(1, 1)
    assert min(x, z, x * z - u * u) >= 0
    return x + z, min(x + z, sqrt_up((x - z) ** 2 + 4 * u * u))


def integral(interval, value):
    a, b = interval
    return (a * value, b * value) if value >= 0 else (b * value, a * value)


def gradient_floor(tr, gap, beta):
    # The minimum of tr*(sqrt(1+r^2)-beta) - gap*r for r in [0,d].
    m, d = (1 / beta + beta) / 2, (1 / beta - beta) / 2
    if gap * m >= tr * d:
        return d * (tr - gap)
    return max(0, sqrt_up(tr**2 - gap**2) - F(1, 1 << 60) - beta * tr)


def shifted(t, values, center):
    """Contribution to integral with a common constant removed."""
    # Three linear or six quadratic Bernstein basis functions integrate equally.
    assert len(values) in (3, 6)
    mid = (t.j0 + t.j1) * t.area * (sum(values) / len(values) - center) / 2
    rad = (t.j1 - t.j0) * t.area * sum(abs(x - center) for x in values) / (2 * len(values))
    return mid - rad, mid + rad


def upper_bulk(data, budget):
    """An upper bound given both a total budget and triangle capacities."""
    if not budget:
        return F(0)
    # Maximize sum c_K*m_K with 0 <= m_K <= cap_K and sum m_K <= budget.
    left, total = budget, F(0)
    for value, cap in sorted(data, reverse=True):
        take = min(cap, left)
        total += take * value
        left -= take
        if not left:
            break
    assert not left
    return total


def robin(src, field, radius):
    # The true-reference difference is charged separately, on whole faces.
    cost = cross_lo = cross_hi = square = spread = F(0)
    for f, a, b, mom in edges(src.rows):
        aa, ab, bb = field.gram(f, a, a), field.gram(f, a, b), field.gram(f, b, b)
        wa, wb, ww = field.linear(f, a), field.linear(f, b), field.square(f)
        # e(x)=m+d(1-2x), so coefficients are m.m, 2m.d, d.d.
        for q, val in zip(
            mom[:3], [(aa + 2 * ab + bb) / 4, (aa - bb) / 2, (aa - 2 * ab + bb) / 4]
        ):
            cost += integral(q, val)[1]
        for q, val in zip(mom[:2], [wa + wb, wa - wb]):
            l, h = integral(q, val)
            cross_lo += l
            cross_hi += h
        square += ww * mom[0][1]
        # Density minus its lower step/power approximant is nonnegative.
        diff = mom[6][1] - mom[0][0]
        assert diff >= 0
        spread += diff * (
            max(aa + 2 * radius * abs(wa), bb + 2 * radius * abs(wb)) + radius**2 * ww
        )
    upper = cost + max(-cross_lo, cross_hi) * radius + max(0, square) * radius**2 + spread
    # L^2 boundary error < 2.4e-6 per receiving face, perimeter < 4.
    # Sum of suprema on parts of a face bounds its supremum.
    sup = sum(
        m * (F(max(map(abs, u)), SCALE) + radius * abs(w)) ** 2
        for group in field.groups
        for m, u, w in group
    )
    error = F(".0000048") * sup
    print(
        "Robin: step at T, integrated gap cost, material charge, upper",
        display(cost, spread, error, upper + error),
    )
    return upper + error


class Estimates:
    def __init__(self, src, grid, field):
        case = SIGNS.index(field.sig)
        lam = LAMBDA[case]
        e_upper = independent = e_extra = m_extra = bulk = F(0)
        m_lo = m_hi = w_lo = w_hi = z_lo = z_hi = F(0)
        curves = []
        for f in range(3):
            c = sum(field.gram(f, a, a) for a in range(441)) / 441
            b = sum(field.linear(f, a) for a in range(441)) / 441
            q = field.square(f)
            l, h = integral(AREA[f], c)
            x, y = integral(AREA[f], b)
            w_lo += AREA[f][0] * q
            w_hi += AREA[f][1] * q
            worst = mh = F(0)
            caps, mins = [], []
            for t in grid:
                if t.f != f:
                    continue
                g = [[field.gram(f, a, k) for k in t.p1] for a in t.p1]
                line = [field.linear(f, a) for a in t.p1]
                # Degree two Bernstein coefficients and exact affine mass.
                vals = [g[i][j] for i in range(3) for j in range(i + 1)]
                av = sum(vals) / 6
                low, high = shifted(t, vals, c)
                l += low
                h += high
                low, high = shifted(t, line, b)
                x += low
                y += high
                mh += t.j1 * t.area * av
                worst = max(worst, 1 - t.j0 / t.j1)
                mins.append((min(vals), max(map(abs, line))))
                caps.append((max(vals), t.cap))
                tr, gap = tensors(t, g)
                beta = t.beta
                independent += up(tr / beta)
                e_upper += up(((1 / beta + beta) * tr + (1 / beta - beta) * gap) / 2)
                coeff = GAMMA * THETA / (GAMMA + THETA * (1 / beta**2 - 1))
                e_extra += down(coeff * gradient_floor(tr, gap, beta))

            assert 0 < l <= h
            m_extra += ETA * lam / (ETA + lam * worst) * max(0, mh - h)
            bulk += upper_bulk(caps, src.mu[f])
            m_lo += l
            m_hi += h
            z_lo += x
            z_hi += y
            curves.append(mins)
        self.gain_g, self.gain_m, self.bulk = e_extra, m_extra, bulk
        print("Reference M(T) and (T,W)", display(m_lo, m_hi, z_lo, z_hi))
        print(
            "Reference M(W), E upper pooled / separate", display(w_lo, w_hi, e_upper, independent)
        )
        flux = max(abs(z_lo), abs(z_hi)) + JREL * sqrt_up(w_hi * m_hi)
        w_min = (1 - JREL) * w_lo
        if case == 0:
            assert w_min > F("25.61") and flux > 0
            radius = flux / w_min
        else:
            assert w_min == flux == 0
            radius = F(0)
        mass = (1 - JREL) * m_lo - flux * radius
        # Pointwise lower bound on the sum of the corrected squares. The
        # pulled-back TRUE squared-curvature measure is common to the copies.
        curv = sum(
            MIN_CURV[f] * max(0, min(t - 2 * radius * r for t, r in data))
            for f, data in enumerate(curves)
        )
        print(
            "True |flux|, |correction|, mass lower, curvature lower",
            display(flux, radius, mass, curv),
        )
        r = robin(src, field, radius)
        assert mass > 0
        self.table = m_lo, m_hi, z_lo, z_hi, radius, mass, e_upper, independent, curv, r
        self.upper = ((1 + JREL) * e_upper + r - curv) / mass
        assert self.upper > 0
        separate = ((1 + JREL) * independent + r - curv) / mass
        print("Rayleigh upper pooled / separate", display(self.upper, separate))
        print("CR gains G, J and anchor bulk upper", display(e_extra, m_extra, bulk))
