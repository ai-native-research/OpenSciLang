"""Count complete families of levels on [0,1], with rational certificates.
Run using run.py. dainuofei, CC BY 4.0.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import pairwise

from positive import positive, rank_term
from witness import B, G, M, X, down, sqrt_up, trial, up

Y = "0+/2-/0/+"
HALF = F(1, 2)
COST = F(7, 40)
# EVEN uses hundredths, ODD uses thousandths of u. The two partitions can differ.
EVEN = [0, 5, 15, 25, 30, 34, 36, 38, 39, 40, 42, 45, 55, 70, 100]
ODD = [0, 200, 300, 340, 350, 355, 359, 360, 370, 400, 450, 550, 700, 1000]


def penalty(key):
    return HALF if key in (G, B, Y) else F(0)


@dataclass
class Cell:
    left_end: F
    right_end: F
    active: tuple
    thresholds: tuple
    slack: int
    tests: int

    def at(self, u):
        return (
            (self.right_end - u) * self.thresholds[0] + (u - self.left_end) * self.thresholds[1]
        ) / (self.right_end - self.left_end)


def barrier(square, left_end, right_end, active):
    """Certify one rank-one update per active block, zero for all others."""
    center = (left_end + right_end) / 2
    c = penalty(active[0])
    states, lifts = {}, {}
    for key in active:
        block = square.blocks[key]
        vec = block.eigen(1 - center, center, c=c)[1][:, 0]
        w = trial(block, 1 - center, center, vec=vec, c=c)
        states[key] = w
        lifts[key] = rank_term(block, [vec])
        var = w.variance(1 - center, center, c)
        assert var < F(1, 10**46)
        # After the endpoint tests the next energy is > rho + 1/100.
        assert w.identify(100 * sqrt_up(var)) == (0 if c else 1)
    thresholds = []
    slacks = []
    for u in [left_end, right_end]:
        highest = max(w.ray(1 - u, u, c) for w in states.values())
        t = F(up(highest, 4)) + F(1, 100)
        assert t - highest >= F(1, 100)
        thresholds.append(t)
        for key, block in square.blocks.items():
            if key[-1] == active[0][-1]:
                slacks.append(positive(block, 1 - u, u, t, lifts.get(key), c))
            elif not c:
                # On even spins >=2 this penalised operator lies BELOW K.
                slacks.append(positive(block, 1 - u, u, t - 6 * COST, c=-COST))
    return Cell(left_end, right_end, active, tuple(thresholds), min(slacks), len(slacks))


def cover(square):
    cells = []
    for nodes, den in ((EVEN, 100), (ODD, 1000)):
        assert nodes[0] == 0 and nodes[-1] == den and nodes == sorted(set(nodes))
        for i, j in pairwise(nodes):
            if nodes is EVEN:
                active = (G, B, Y) if i == 0 else (G, B)
            elif j <= 355:
                active = (M,)
            elif i >= 359:
                active = (X,)
            else:
                active = (M, X)
            cell = barrier(square, F(i, den), F(j, den), active)
            cells.append(cell)
    return cells


@dataclass
class Point:
    low: F
    high: F
    slope_low: F
    slope_high: F
    w: object


class Estimates:
    def __init__(self, square, cells):
        self.square = square
        self.cells = cells
        self.points = {}
        self.margins = []

    def at(self, key, u):
        u = F(u)
        if (key, u) in self.points:
            return self.points[key, u]
        cut = max(
            cell.at(u)
            for cell in self.cells
            if cell.left_end <= u <= cell.right_end and key in cell.active
        )
        block = self.square.blocks[key]
        c = penalty(key)
        w = trial(block, 1 - u, u, c=c)
        rho, var = w.ray(1 - u, u, c), w.variance(1 - u, u, c)
        assert cut - rho > F(9, 1000) and var < F(1, 10**46)
        eta = sqrt_up(var) / (cut - rho)
        assert w.identify(eta) == (0 if c else 1)
        slope = w.j - w.h
        p = Point(rho - var / (cut - rho), rho, slope - 96 * eta, slope + 96 * eta, w)
        self.points[key, u] = p
        return p

    def difference(self, first, second, u, derivative=False):
        x, y = self.at(first, u), self.at(second, u)
        if derivative:
            return x.slope_low - y.slope_high, x.slope_high - y.slope_low
        return x.low - y.high, x.high - y.low

    def increasing(self, first, second, left_end, right_end):
        # Both block minima are concave in u.
        bound = self.at(first, right_end).slope_low - self.at(second, left_end).slope_high
        assert bound > 0
        return bound

    def above(self, first, second, left_end, right_end, gap=F(0)):
        """Lower chord of first minus affine upper ray for second."""
        assert 0 <= left_end < right_end <= 1
        todo = [(F(left_end), F(right_end))]
        margins = []
        while todo:
            a, b = todo.pop()
            mid = (a + b) / 2
            w = self.at(second, mid).w
            margin = (
                min(self.at(first, u).low - w.ray(1 - u, u, penalty(second)) for u in (a, b)) - gap
            )
            if margin > 0:
                margins.append(margin)
            else:
                assert b - a > F(1, 2**80), (first, second, a, b)
                todo.extend([(a, mid), (mid, b)])
        self.margins.append((first, second, left_end, right_end, gap, len(margins), min(margins)))


def u_of(g):
    return g / (1 + g)


def bracket(value):
    """Treat the last decimal as a grid index. Return adjacent g values and u."""
    g = F(value)
    step = F(1, 10 ** len(value.split(".")[1]))
    return g, g + step, u_of(g), u_of(g + step)


# Endpoints found in exploratory bisections, verified afresh here.
CROSS = [
    (M, B, ".28", ".30", "0.40780125748543398289"),
    (M, X, ".355", ".359", "0.55560540895780699884"),
    (B, X, ".54", ".57", "1.24675527836966583748"),
]
ARGMIN = "0.66912156339723956736"
MINLO = F("0.041778585272917266409509216353")
MINHI = MINLO + F(1, 10**30)


def order(est):
    # At u=0, B and Y are equal by the hidden-permutation check in levels.py.
    y = est.increasing(Y, B, F(0), F(".05"))
    print("d(Y-B)/du on [0,0.05] >", down(y, 8))
    for p, q, a, b, value in CROSS:
        left_end, right_end = F(a), F(b)
        lower = est.increasing(p, q, left_end, right_end)
        g0, g1, u0, u1 = bracket(value)
        assert left_end < u0 < u1 < right_end
        left = est.difference(p, q, u0)[1]
        right = est.difference(p, q, u1)[0]
        assert left < 0 < right
        print(
            p,
            "minus",
            q,
            "on u in",
            a,
            b,
            "slope >",
            down(lower, 8),
            "root g in",
            down(g0, 20),
            up(g1, 20),
            "upper(left), lower(right)",
            up(left, 25),
            down(right, 25),
        )
    est.above(B, M, F(0), F(".28"))
    est.above(M, B, F(".30"), F(".359"))
    est.above(X, B, F(".355"), F(".54"))
    est.above(B, X, F(".57"), F(1))
    est.above(M, G, F(0), F(".359"), F(2, 5))
    est.above(X, G, F(".355"), F(1), F(2, 5))


def minimum(est):
    # f = B-G. The two triplet gaps exceed 2/5 wherever they compete.
    c, radius, h = F(".400882463"), F(1, 10**9), F(1, 10**10)
    est.above(B, G, F(0), c - radius, MINHI)
    est.above(B, G, c + radius, F(1), MINHI)

    def diff(u):
        return est.difference(B, G, u)

    def slope(u):
        return est.difference(B, G, u, derivative=True)

    # |lambda'''| <= 12 ||H2-H1||^3 / (1/100)^2 for each simple branch.
    local = (diff(c - h)[0] + diff(c + h)[0] - 2 * diff(c)[1]) / h**2
    third = 24 * 48**3 * 100**2
    curvature = local - third * (radius + h)
    assert curvature > 127
    g0, g1, u0, u1 = bracket(ARGMIN)
    assert c - radius < u0 < u1 < c + radius
    assert slope(u0)[1] < 0 < slope(u1)[0]
    # The tangent at the left endpoint bounds f from below on the bracket.
    lo = diff(u0)[0] + slope(u0)[0] * (u1 - u0)
    hi = diff(u0)[1]
    assert MINLO < lo <= hi < MINHI < F(2, 5)
    print('f" >', down(curvature, 6), "on", down(c - radius, 9), up(c + radius, 9))
    print(
        "argmin g in",
        down(g0, 20),
        up(g1, 20),
        "slope signs",
        up(slope(u0)[1], 25),
        down(slope(u1)[0], 25),
    )
    print("min gap in", down(MINLO, 30), up(MINHI, 30))
    for p, q, left_end, right_end, bound, count, surplus in est.margins:
        print(
            p,
            "-",
            q,
            "on",
            left_end,
            right_end,
            ">",
            down(bound, 30),
            "pieces",
            count,
            "extra >=",
            down(surplus, 22),
        )


def verify_band(square):
    cells = cover(square)
    print(
        "interval Gram tests",
        sum(z.tests for z in cells),
        "minimum integer surplus",
        min(z.slack for z in cells),
    )
    est = Estimates(square, cells)
    order(est)
    minimum(est)
    return est
