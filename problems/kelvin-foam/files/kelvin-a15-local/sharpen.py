"""Extra checks for exceptional-cell estimates, see sharpen.md.
Python >=3.9, standard library. dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
Run with assertions enabled. Local imports are from this attachment.
"""

from fractions import Fraction as Q
from itertools import product
from math import isqrt

from a15 import D, T, bounds, build, dot, mean, sq, sub
from certificate import LINEAR, PRODUCT, Quadratic, copies, distance, stationary
from defects import TYPES, edge, faces
from exact import I, U, positive, sqrt_int

MIN_AREA = {"A": Q("1.681"), "B": Q("1.076"), "H": Q("2.307")}
CHORD = {"A": 41, "B": 52, "H": 34}
TRANSFER = {"A": Q(".0082"), "B": Q(".0078"), "H": Q(0)}
DEPTH = {"A": Q(".10"), "B": Q(".105"), "H": Q(".19")}
R = Q(4, 5)
RHO = Q(1, 20)


def interval(x):
    return I(x.numerator) / x.denominator


def upper_abs(x):
    t = max(-x.lo, x.hi)
    return I(t, t)


def root_upper(x):
    t = isqrt(x.hi * U) + 1
    return I(t, t)


def face_test(cell, face, signs, name, values, direction):
    """Homogenize in a sixteenth coordinate. Include both copies on the face."""
    H = Quadratic(16)
    slope = I(7) / 10 if name == "A" else I(31) / 20
    cap = I(36) / 10000 if name == "A" else I(78) / 10000
    for j in range(15):
        H.entry(j, j, slope)
    H.entry(15, 15, cap - slope / 400)
    assert len(signs) == 2
    for seq, sign in signs:
        sign *= direction

        def local(row):
            return {3 * face.index(k // 3) + k % 3: x.box() for k, x in row.items()}

        def pair(key, seq=seq):
            l, rows = distance(cell, seq, key)
            return local(l), list(map(local, rows))

        for key in LINEAR[name]:
            g, h = pair(key)
            w = values[name + key] * sign / 2
            H.norm(w / 2, h)
            for j, a in g.items():
                H.entry(j, 15, w * a)
        for key, a in PRODUCT[name].items():
            l, h = pair(key[:2])
            g, v = pair(key[2:])
            H.product(I(sign * a) / 20000, l, g)
            # Subtract the unsigned remainder bound (local.md, eq. 2).
            loss = -I(abs(a)) / 800000
            H.norm(loss, [l, g])
            H.norm(loss * 21 / 40, h + v)
    return positive(H.H, name, False)


def transfers(cells):
    values = stationary(cells, False)
    pivot = []
    area = {}
    for cell in cells.values():
        area[cell.p] = I(0)
        for f, r, B in zip(cell.faces, cell.r, cell.B):
            name = TYPES[sq(r)]
            a = dot(r, B).box() / sqrt_int(sq(r))
            area[cell.p] += a
            M = Q(bounds(sq(r))[0], 100)
            assert Q(a.lo, U) - M * RHO - RHO**2 / 2 > MIN_AREA[name]
            if name == "H":
                continue
            signs = [(s, d) for typ, s, d in copies(cells, cell) if set(s) == set(f)]
            for k in (-1, 1):
                pivot.append(face_test(cell, f, signs, name, values, k))
    delta = (area[D] - area[T]) / 32
    assert 0 < delta.lo and 10000 * delta.hi < 46 * U
    assert Q(".0046") + Q(".0036") == TRANSFER["A"]
    assert len(pivot) == 48 and min(pivot) > 0
    print("Face matrices", len(pivot), "min pivot >=", min(pivot), "* 1e-8")


def balls(cell):
    """A ball touching each prescribed face, with a centre correction along its normal."""
    normals = []
    heights = []
    centers = []
    turns = []
    for f, r, support in zip(cell.faces, cell.r, cell.h):
        name = TYPES[sq(r)]
        chord = Q(CHORD[name], 1000)
        mu = Q(bounds(sq(r))[1], 100)
        assert 1 - (1 - chord**2 / 2) ** 2 > RHO**2 / mu
        turns.append(interval(chord))
        normals.append([I(w) / sqrt_int(sq(r)) for w in r])
        heights.append(support.box() / sqrt_int(sq(r)))
        centers.append([x.box() for x in mean([cell.x[j] for j in f])])
    margins = []
    for i, n in enumerate(normals):
        y = [
            (heights[i] - interval(R)) * w + (a - heights[i] * w) * 2 / 3
            for w, a in zip(n, centers[i])
        ]
        gaps = [h - dot(w, y) for h, w in zip(heights, normals)]
        # In exact arithmetic gaps[i]=R.
        assert (gaps[i] - interval(R)).lo <= 0 <= (gaps[i] - interval(R)).hi
        errors = []
        for j, w in enumerate(normals):
            tangent = sub(sub(centers[j], y), [gaps[j] * a for a in w])
            d = turns[j]
            errors.append(
                d * root_upper(sq(tangent))
                + d * d * upper_abs(gaps[j]) / 2
                + interval(RHO) / sqrt_int(len(cell.faces[j]))
            )
        for j, w in enumerate(normals):
            if j != i:
                alpha = upper_abs(dot(n, w)) + turns[i] + turns[j]
                margin = gaps[j] - errors[j] - alpha * errors[i] - interval(R)
                assert margin.lo > 0, (cell.gname, i, j, margin.digits(10))
                margins.append(margin.lo)
    print(
        cell.gname, "ball tests", len(margins), "min spare >", min(margins) * 10**6 // U, "* 1e-6"
    )


def pattern(cells):
    """The two special incidences on a mismatched B are of different kinds."""
    rings = list(faces(cells))
    counts = {"A": 0, "B": 0}
    for name, p, f, labels, signs, first in rings:
        if not first or name == "H":
            continue
        for other, q, g, right, opposing, _ in rings:
            if name != other or [a for a, b in labels] != [a for a, b in right]:
                continue
            rename = dict(zip(f, g))
            if sorted((tuple(rename[v] for v in s), -d) for s, d in signs) == sorted(opposing):
                continue
            counts[name] += 1
            if name == "A":
                assert p == q
                assert [(v, w) for (band, v), (_, w) in zip(labels, right) if band == "L"] in (
                    [("A", "A")],
                    [("H", "H")],
                )
            else:
                active = []
                for i, ((band, v), (_, w)) in enumerate(zip(labels, right)):
                    if band == "M" and "S" not in (labels[i - 1][0], labels[(i + 1) % 5][0]):
                        active.append((v, w))
                assert sorted(active) == [("B", "B"), ("H", "H")]
    assert counts == {"A": 320, "B": 64}
    for cell in cells.values():
        for i, f in enumerate(cell.faces):
            name = TYPES[sq(cell.r[i])]
            ls = [edge(cell, i, f[j - 1], f[j]) for j in range(len(f))]
            for j, (kind, neighbor) in enumerate(ls):
                if name == "H" and kind == "M":
                    assert neighbor == "B"
                if name == "B" and kind == "M":
                    attached = "S" in (ls[j - 1][0], ls[(j + 1) % 5][0])
                    assert attached == (neighbor == "A")
    print("Checked exceptional incidences for failed joins", counts)


def prices():
    """One or two consecutive internal joins along a run of near cells."""
    x = Q(".00075")
    y = Q(".01335")
    assert 3 * x + y == 2 * TRANSFER["B"]
    for base in "AB":
        price = {base: TRANSFER["A"], "H": TRANSFER["A"]} if base == "A" else {"B": x, "H": y}
        seen = 0
        for length in (1, 2, 3):
            for w in product((base, "H"), repeat=length + 1):
                if any(a == b == "H" for a, b in zip(w, w[1:])) or w == (base,) * 4:
                    continue
                charges = 0
                for u, v, z in zip(w, w[1:], w[2:]):
                    if u == z and v == base:
                        charges += 2 * price[base] if u == base else price[base] + price["H"]
                assert charges <= price[w[0]] + price[w[-1]], w
                seen += 1
        print(base, "admissible boundary words", seen)
    return {"A": 2 * TRANSFER["A"], "B": TRANSFER["B"] + 2 * x, "H": 2 * TRANSFER["A"] + 4 * y}


def scalar(cost):
    # pi bracket from the alternating arctan series and Machin's identity.
    def arc(m, n):
        return sum(Q((-1) ** j, (2 * j + 1) * m ** (2 * j + 1)) for j in range(n))

    pmin = 16 * arc(5, 8) - 4 * arc(239, 7)
    pmax = 16 * arc(5, 7) - 4 * arc(239, 8)
    s = Q("4.8359")
    assert s**3 < 36 * pmin and 36 * pmax < (Q("19.35") / 4) ** 3
    assert (1 - Q(".37") / 4) ** 3 < 1 - Q(1, 4)
    for name, f in MIN_AREA.items():
        loss = DEPTH[name] ** 2 * (3 - DEPTH[name]) / 4
        assert 22 * loss / f < Q(1, 4)
        assert cost[name] / f < Q(".031")
        small = Q(".74") * (f * DEPTH[name] - Q("19.35") * Q(".37") * loss)
        spare = small - 2 * cost[name] - Q(".26") * Q(".08") * f
        assert spare > f / 4000
        print(name, "rate", cost[name], "net / area >", spare * 10**6 // f, "* 1e-6")
    assert Q(".74") * (1 - Q("19.35") / 22) - 2 * Q(".031") - Q(".26") * Q(".08") > Q(1, 4000)
    r = (1 - 1 / (23 * R)) ** 2
    assert r * MIN_AREA["B"] / 4 > Q(".44") ** 2
    assert Q(".0747513") ** 2 < (Q(".077") ** 2) * r * MIN_AREA["B"]
    assert Q("1.077") * (1 - r) / Q("1.43") < Q(".08")
    z = Q(".74") * s + Q(".26") * Q("5.1326")
    assert Q("5.297") - z < Q(5, 13)
    print("Combined baseline", z, "per exception before contact charges")


if __name__ == "__main__":
    prototypes = build(False)
    transfers(prototypes)
    for t in prototypes.values():
        balls(t)
    pattern(prototypes)
    scalar(prices())
