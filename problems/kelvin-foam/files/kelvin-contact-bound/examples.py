"""Rational examples for the gap estimate and for local edge compensation.
Run python3 -IBS examples.py (standard library, Python 3.9+).
By dainuofei, OpenAI Codex (GPT-6), CC BY 4.0.
"""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt, lcm

pl, ph = F("3.1415926535"), F("3.1415926536")  # Certified by bounds.py


def check(ok):
    if not ok:
        raise ArithmeticError("example")


def decimal_floor(x, places=4):
    r = x * 10**places // 1
    return f"{r // 10**places}.{r % 10**places:0{places}d}"


def upper_root(x):
    x = F(x)
    return F(isqrt(x.numerator * 10**24 // x.denominator) + 1, 10**12)


def controls():
    z = F("5.1326")
    # Fejes Toth corollary: equal area in his class.
    check(F("5.1615") ** 3 < 432 / ph < 432 / pl < F("5.1616") ** 3)
    # Body-centred cubic Voronoi cell, side length 1 truncated octahedron.
    check((6 + 12 * (upper_root(3) - F(1, 10**12))) ** 3 > F("5.31") ** 3 * 128)
    # Check the printed flat A15 formula, not the combinatorics of its diagram.
    c = F("1.259921049894")
    r = c + F(1, 10**12)
    check(c**3 < 2 < r**3)
    total = []
    for edge, negative in [(c, r), (r, c)]:
        terms = (5 * edge / 2, 16 + 2 * edge - 8 * negative**2, 6 + 4 * edge / 3 - 4 * negative**2)
        total.append(sum(m * upper_root(u) for m, u in zip((24, 6, 24), terms)) / 16)
    check(F("5.2969504172") < total[0] - F(54, 16 * 10**12) < total[1] < F("5.2969504173"))
    # Aligned and staggered layers of unit cubes. Test the exact-contact limit.
    k, h, b = F(".9"), F(".97"), F(".874")
    t = F(1, 46)
    a = 1 - 2 * t
    for mode, p, n in [("aligned", 24, 6), ("shifted", 32, 12)]:
        check(
            6 * a**2 + h * t * p * a + b * ph * t * t * n
            < 6 + 6 * pl * k * t + 4 * pl * k * k * t * t
        )
        check(6 + h * t * p + b * pl * t * t * n > 6 + 6 * ph * k * t + 4 * ph * k * k * t * t)
        print(mode, "strip bound passes, using full faces fails")
    # At constant gap fraction g=G/V. Output positive contributions before walls.
    for g, s in [(F("1e-8"), F(".012")), (F("1e-7"), F(".025")), (F("1e-6"), F(".025"))]:
        check(0 < s <= F(1, 40))
        y = z - s - 82 * g / (s * s) - 52 * upper_root(g)
        print(
            "G/V", g, "s", s, "area per occupied volume before wall penalty >=", decimal_floor(y, 5)
        )
    # Two explicit finite-window estimates for the whole-cell average.
    for target, inv, ceiling, wall in [
        (F("5.13"), 430, 17626000, 2 * 10**20),
        (F("5.1325"), 11000, 10**10, 36 * 10**27),
    ]:
        a = z - F(1, inv) - target
        H = target + 82 * inv**2 + 52**2 / (4 * a)
        check(a > 0 and inv >= 40 and H < ceiling)
        check(1 + H**3 / (9 * pl) < wall)
        print("whole-cell coefficient", target, "H <", ceiling, "wall constant <", wall)


def rays():
    t, e, k = F(1, 46), F(1, 1600), F(9, 10)
    A = (1 - 2 * t) ** 2
    check(3 * t < 1 and 2 * A == F(968, 529) > 1)
    # Two emitting faces cover the very same open rectangle on the receiver.
    d, a = 1 + e / 2, F(1, 10000)
    c, s = F(39999, 40001), F(400, 40001)
    check(64 * t**3 < 1 and c * c + s * s == 1)
    for x in (-a, a):
        length = d + c * x
        cx, cz = x - length * c, length * s
        check(1 < length < 1 + e)
        check(-3 < cx < -1 - a and 0 < cz < 1 and c * cx - s * cz == -d)
    check(0 < (2 * s) ** 2 < 4 * ((1 + e) ** 2 - 1) < 1)
    # Distance to the base is small even if the projection misses the receiver.
    r = F(1, 40)
    check(1 + r * r < (1 + e) ** 2 and k + r > k + e)
    check(r * r + e**2 < 4 * e)
    print("slab multiplicity", 2 * A, "double hit factor", 2 * s, "offset", r)


def directed(poly, other):
    for (x, y), (a, b) in zip(poly, poly[1:] + poly[:1]):
        if all((a - x) * (v - y) <= (b - y) * (u - x) for u, v in other):
            return True
    return False


def repeat_heights(pieces):
    result = []
    for poly in pieces:
        area = sum(x * b - a * y for (x, y), (a, b) in zip(poly, poly[1:] + poly[:1])) / 2
        check(area > 0)
        result.append(1 / area)
    return result


def periodic(pieces):
    for poly in pieces:
        check(all(max(abs(x), abs(y)) <= F(1, 2) for x, y in poly))
    for poly, other in combinations(pieces, 2):
        check(directed(poly, other) or directed(other, poly))
    heights = repeat_heights(pieces)
    check(sum(1 / h for h in heights) == 1)
    repeat = lcm(*(h.numerator for h in heights))
    check(all((repeat / h).denominator == 1 for h in heights))
    check(sum(repeat / h for h in heights) == repeat)
    return repeat


def polygon(vertices, bound):
    vertices = [(F(x), F(y)) for x, y in vertices]
    pairs = list(zip(vertices, vertices[1:] + vertices[:1]))
    edges = [(a - x, b - y) for (x, y), (a, b) in pairs]
    for ((x, y), (a, b)), (dx, dy) in zip(pairs, edges):
        check(
            all(dx * (v - y) > dy * (u - x) for u, v in vertices if (u, v) not in ((x, y), (a, b)))
        )
    area = sum(x * b - y * a for (x, y), (a, b) in pairs) / 2
    perim = sum(upper_root(x * x + y * y) for x, y in edges)
    check(0 < perim < F(bound) and area > 0 and 2 * area + perim / area < 40)
    return area, perim


def prisms():
    # Upper trapezoid of the periodic example.
    u, v, w = (F(3, 20),) * 2, (F(1, 10), F(7, 20)), (0, F(2, 5))
    c, b, a, corner = [(x, F(1, 2)) for x in (0, v[0], F(1, 4), F(1, 2))]
    specs = [
        ([w, v, b, c], "0.463"),
        ([v, u, a, b], "0.88"),
        ([u, corner, a], "1.12"),
    ]
    extras = [polygon(points, bound)[0] for points, bound in specs]
    check(extras == [F(1, 80), F(3, 100), F(7, 160)])
    check(2 * upper_root(2) * u[0] + (upper_root(17) + upper_root(5)) / 10 < F("1.1"))
    check(F("1.1") * F(31, 400) < F(1, 10))
    for m in (4, 64, 1024):
        d = F(1, 2 * m)
        heptagon = [(-d, d), (d, d), u, v, w, (-v[0], v[1]), (-u[0], u[1])]
        area, p = polygon(heptagon, "1.1")
        check(area == F(31, 400) - d * d)
        check(4 * (area + 2 * sum(extras)) + (2 * d) ** 2 == 1)
        check((2 * d) ** 2 * m * m == 1 and 10 * p * area < 1)
        # Squared cosines of the seven turning angles; check signs too.
        pairs = list(zip(heptagon, heptagon[1:] + heptagon[:1]))
        edges = [(s - x, t - y) for (x, y), (s, t) in pairs]
        cos2 = []
        for (x, y), (s, t) in zip(edges, edges[1:] + edges[:1]):
            check(x * s + y * t > 0)
            cos2.append((x * s + y * t) ** 2 / ((x * x + y * y) * (s * s + t * t)))
        check(cos2 == [F(1, 2), F(9, 34), F(36, 85), F(9, 25), F(36, 85), F(9, 34), F(1, 2)])
        patch = (
            [heptagon]
            + [poly for poly, _ in specs]
            + [[(-x, y) for x, y in reversed(poly)] for poly, _ in specs]
        )
        pieces = [[(-d, -d), (d, -d), (d, d), (-d, d)]]
        for _ in range(4):
            pieces += patch
            patch = [[(-y, x) for x, y in poly] for poly in patch]
        check(len(pieces) == 29 and 4 * m + F(2, m * m) > 0)
        repeat = periodic(pieces)
        print("vertical period", repeat, "cells", sum(F(repeat, h) for h in repeat_heights(pieces)))
        ratio = (2 * pl * m * m / 3) / (4 * m + F(2, m * m))
        print(
            "m =",
            m,
            "raw / S >",
            decimal_floor(ratio, 2),
            "after self-credit / S >",
            decimal_floor(4 * ratio / 5, 2),
        )


if __name__ == "__main__":
    controls()
    rays()
    prisms()
