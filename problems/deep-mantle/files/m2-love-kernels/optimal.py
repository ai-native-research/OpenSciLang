"""How large must compensation above 100 km be?

The candidate search need not be reliable. Bounds for all measurable
profiles use only the pointwise enclosures, a feasible linear system
and the integral triangle inequality. See twins.md.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
from itertools import pairwise

from flint import arb, arb_mat, arb_poly, fmpq
from kernel import Transfer, integrate

# Rough guesses from a preliminary 1 km grid. Only used to find candidates.
STARTS = {
    (2, 391): ([264], "1.71"),
    (2, 667): ([311, 526], "1.15"),
    (2, 1050): ([986], "0.43"),
    (3, 391): ([208, 337], "2.85"),
    (3, 667): ([324, 564], "1.18"),
    (3, 1050): ([478, 880], "0.68"),
    (4, 391): ([146, 202, 273, 353], "7.10"),
    (4, 667): ([138, 196, 370, 578], "2.95"),
    (4, 1000): ([149, 153, 340, 649, 903], "1.21"),
    (4, 1050): ([371, 703, 957], "0.995"),
    (4, 1200): ([436, 827, 1105], "0.78"),
}


def col(row):
    return arb_mat([[v] for v in row])


def dot(a, b):
    return sum(v * w for v, w in zip(a, b, strict=True))


def point(panels, x, m, slope=False):
    panel = next(t for t in panels if t.left <= x <= t.right)
    t = arb((x - panel.left) / (panel.right - panel.left))
    if slope:
        # Derivative of the interpolant only, not an enclosure for K'.
        return [p.derivative()(t) / (panel.right - panel.left) for p in panel.kernels[:m]]
    return panel.point(t)[:m]


def cuts_to_rows(panels, H, m, cuts):
    edges = [100, *cuts, H]
    assert all(x < y for x, y in pairwise(edges)), edges
    return [integrate(panels, x, y)[:m] for x, y in pairwise(edges)]


def proposal(panels, m, H, steps=8):
    first, c = STARTS[m, H]
    cuts = [fmpq(j) for j in first]
    c = arb(c).mid()
    b = integrate(panels, 0, 100)[:m]
    l = (
        arb_mat([b] + [point(panels, j, m) for j in cuts[: m - 1]])
        .solve(col([-1] + [0] * (m - 1)))
        .mid()
        .entries()
    )
    n = len(cuts)
    signs = [(-1) ** (j + 1) for j in range(n + 1)]
    for _ in range(steps):
        rows = cuts_to_rows(panels, H, m, cuts)
        area = [dot(signs, u) for u in zip(*rows, strict=True)]
        w = [point(panels, z, m) for z in cuts]
        f = (
            [v + c * r for v, r in zip(b, area, strict=True)]
            + [dot(q, l) for q in w]
            + [dot(b, l) + 1]
        )
        j = [
            [2 * c * signs[i] * v for i, v in enumerate(q)] + [a] + [0] * m
            for q, a in zip(zip(*w, strict=True), area, strict=True)
        ]
        for i, z in enumerate(cuts):
            v = [0] * (n + 1)
            v[i] = dot(point(panels, z, m, True), l)
            j.append(v + w[i])
        j.append([0] * (n + 1) + b)
        step = arb_mat(j).mid().solve(col(f).mid())
        x = (col(cuts + [c] + l) - step).mid().entries()
        cuts = [q.fmpq() for q in x[:n]]
        c = x[n]
        l = x[n + 1 :]
    return cuts, c, l


def L1(panels, H, l, minimum=100):
    # Enclose integral of |l.K|. On sign-indefinite intervals, use an
    # absolute upper bound and zero lower bound or subdivide further.
    count = 0
    total = arb(0)
    for panel in panels:
        start, stop = max(minimum, panel.left), min(H, panel.right)
        if start >= stop:
            continue
        d = panel.right - panel.left
        poly = sum((p * a for p, a in zip(panel.kernels[: len(l)], l, strict=True)), arb_poly([]))
        # Put the high-order tail into the constant ball. 0 <= t <= 1.
        poly = arb_poly(poly.coeffs()[:52]) + arb(0, sum(q.abs_upper() for q in poly.coeffs()[52:]))
        primitive = poly.integral()
        todo = [((start - panel.left) / d, (stop - panel.left) / d, 0)]
        while todo:
            a, b, n = todo.pop()
            mid = (a + b) / 2
            val = poly(arb(mid) + arb(0, arb((b - a) / 2).upper()))
            if val > 0 or val < 0:
                total += d * abs(primitive(arb(b)) - primitive(arb(a)))
            elif n >= 50:
                bound = val.abs_upper() * (b - a) * d
                total += arb(0, bound.upper())
            else:
                todo.extend([(a, mid, n + 1), (mid, b, n + 1)])
                continue
            count += 1
    assert total > 0
    return total, count


def verify(panels, m, H, trial):
    cuts, c, l = trial
    rows = cuts_to_rows(panels, H, m, cuts)
    b = integrate(panels, 0, 100)[:m]
    tail = [(-1) ** (i + 1) * c for i in range(m, len(rows))]
    rhs = -col(b)
    for q, amp in zip(rows[m:], tail, strict=True):
        rhs -= col(q) * amp
    a = arb_mat(rows[:m]).transpose()
    assert abs(a.det()) > 0
    x = a.solve(rhs)
    upper = max(t.abs_upper() for t in x.entries() + tail)
    den, n = L1(panels, H, l)
    lower = (abs(dot(l, b)) / den).lower()
    print(
        m,
        H,
        "C",
        arb((upper + lower) / 2, (upper - lower).upper()).str(20),
        "L1 leaves",
        n,
        flush=True,
    )
    print("    switches", *[arb(v).str(16) for v in cuts])
    assert lower <= upper and upper - lower < arb("1e-21"), (lower, upper)
    return lower, upper


def threshold(panels):
    # Full four constraints; solve only to propose locations.
    cuts, _, _ = proposal(panels, 4, 1050)
    b = integrate(panels, 0, 100)[:4]
    H = fmpq(1050)
    for _ in range(8):
        rows = cuts_to_rows(panels, H, 4, cuts)
        f = [dot([-1, 1, -1, 1], u) + v for u, v in zip(zip(*rows, strict=True), b, strict=True)]
        j = arb_mat(
            [
                [v * t for t in point(panels, z, 4)]
                for z, v in zip(cuts + [H], [-2, 2, -2, 1], strict=True)
            ]
        ).transpose()
        x = (col(cuts + [H]) - j.mid().solve(col(f).mid())).mid().entries()
        cuts = [t.fmpq() for t in x[:3]]
        H = x[3].fmpq()
    prec = 10**15
    q = (H * prec).floor()
    for j in [q, q + 1]:
        stop = fmpq(j, prec)
        STARTS[4, stop] = (cuts, "1")
        lo, hi = verify(panels, 4, stop, proposal(panels, 4, stop))
        if j == q:
            assert lo > 1
        else:
            assert hi < 1
    print("transition in km", q, q + 1, "divided by", prec)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--second", action="store_true")
    args = p.parse_args()
    obj = Transfer(384, 97, 33) if args.second else Transfer()
    y, panels = obj.solve()
    for m, H in tuple(STARTS):
        verify(panels, m, H, proposal(panels, m, H))
    threshold(panels)
