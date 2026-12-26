"""Finite checks for the fraction of exceptional cells. See defects.md.
Original attachment by dainuofei, CC BY 4.0. Python 3.9+ standard library.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product

from a15 import D, T, bounds, build, cycle, dot, sq, sub
from certificate import LINEAR, PRODUCT, copies, stationary
from exact import K, U, sqrt_int

TYPES = {5: "A", 6: "B", 4: "H"}
MIN_AREA = {"A": Q(3, 2), "B": Q(21, 20), "H": Q(2)}


def face_bounds(cells):
    """Check area floors, the per-A-face constant and transfer magnitudes."""
    radius = Q(1, 20)
    half = {}
    for p, t in cells.items():
        areas = []
        for r, B in zip(t.r, t.B):
            m = sq(r)
            A = dot(r, B).box() / sqrt_int(m)
            loss = Q(bounds(m)[0], 100) * radius + radius**2 / 2
            assert Q(A.lo, U) > MIN_AREA[TYPES[m]] + loss
            areas.append(A)
        half[p] = sum(areas) / 2
    delta = (half[D] - half[T]) / 16
    S0 = (half[D] + 3 * half[T]) / 8
    assert 0 < delta.lo <= delta.hi and 200 * delta.hi < U
    assert 10 * S0.hi < 53 * U
    print("A-face constant", delta.digits(15), "S0", S0.digits(15))

    values = stationary(cells, False)

    def magnitude(name):
        x = values[name]
        return Q(max(-x.lo, x.hi), U)

    assert LINEAR["B"] == ("01", "03", "04")
    assert sum(magnitude("A" + k) for k in LINEAR["A"]) < Q(".06")
    assert magnitude("B01") + magnitude("B04") < Q(".17")
    assert magnitude("B03") < Q(".04")
    assert [sum(abs(x) for x in PRODUCT[k].values()) for k in "AB"] == [1611, 1345]
    step = Q(".071")
    assert step**2 > 2 * radius**2
    for t in cells.values():
        for name, seq, _ in copies(cells, t):
            for j in range(5):
                for k in range(j + 1, 5):
                    cap = 1750 if name == "A" else 1450
                    if name == "B" and j == 0 and k in (1, 4):
                        cap = 963
                    length2 = sq(sub(t.x[seq[j]], t.x[seq[k]]))
                    assert (length2 * 10**6 - cap**2).sign() < 0
    ra, rb, rm = Q(".127"), Q(".106"), Q(".071")
    assert Q("1.75") * step + radius**2 < ra
    assert Q("1.45") * step + radius**2 < rb
    assert Q(".963") * step + radius**2 < rm
    A = Q(".06") * ra + Q(".2") * ra**2 + Q(".005")
    B = Q(".17") * rm + Q(".04") * rb + Q(".14") * rb**2
    assert max(A, B) < Q(".018")
    print("Absolute corrected transfer caps A, B, H", A, B, 0)


def edge(t, i, v, w):
    """Length class and the other facet in this cell along an oriented edge."""
    a, b = t.edges[tuple(sorted((v, w)))]
    assert i in (a, b)
    length2 = sq(sub(t.x[v], t.x[w]))
    kind = (
        "L" if (length2 - 1).sign() > 0 else ("S" if (length2 - K(49) / 100).sign() < 0 else "M")
    )
    return kind, TYPES[sq(t.r[a + b - i])]


def faces(cells):
    for t in cells.values():
        images = list(copies(cells, t))
        for i, f in enumerate(t.faces):
            name = TYPES[sq(t.r[i])]
            signs = [(tuple(seq), s) for k, seq, s in images if set(seq) == set(f)]
            assert len(signs) == (0 if name == "H" else 2)
            if name == "B":
                for seq, _ in signs:
                    for j in (1, 4):
                        assert edge(t, i, seq[0], seq[j])[0] == "M"
            for reverse in (False, True):
                ring = f[::-1] if reverse else f
                for j in range(len(f)):
                    g = ring[j:] + ring[:j]
                    labels = [edge(t, i, a, b) for a, b in cycle(g)]
                    yield name, t.p, g, labels, signs, not reverse and j == 0


def joins(cells):
    """All directed pairs of cyclic orders with matching length classes.
    A forced exceptional incidence is either HH or three angles >120 degrees.
    """
    rings = list(faces(cells))
    counts = Counter()
    for name, p, f, left, signs, first in rings:
        if not first:
            continue
        for other, q, h, right, opposing, _ in rings:
            if [x[0] for x in left] != [x[0] for x in right]:
                continue
            assert name == other
            rename = dict(zip(f, h))
            mapped = Counter((tuple(rename[v] for v in seq), -s) for seq, s in signs)
            if mapped == Counter(opposing):
                if name == "A":
                    assert p != q
                counts["cancel"] += 1
                continue
            assert (name == "A" and p == q) or (name == "B" and p == q == T)
            forced = Counter()
            for (band, x), (_, y) in zip(left, right):
                if x == y == "H" or (x == y == name and (name, band) in (("A", "L"), ("B", "M"))):
                    forced[band] += 1
            if name == "A":
                assert forced["L"] >= 1
            else:
                assert forced["M"] >= 2
            counts[name] += 1
    assert counts == {"cancel": 272, "A": 320, "B": 64}
    print(
        "Directed joins cancelling, exceptional-edge A, exceptional-edge B",
        counts["cancel"],
        counts["A"],
        counts["B"],
    )


def charging():
    # 1 denotes a near cell. Contract each nonempty run of exceptions to 0.
    # This preserves the counts of 11 and of transitions. At most three 1s.
    for n in range(2, 7):
        for w in product((0, 1), repeat=n):
            if sum(w) > 3 or 0 not in w or any(a == b == 0 for a, b in cycle(w)):
                continue
            assert sum(a * b for a, b in cycle(w)) <= sum(a != b for a, b in cycle(w))
    # Charge each failed A to one long edge, each failed B to two medium
    # edges. A failed join has two near sides, a near-exception face one.
    for name, long_edges, expected in (("A", 1, 7), ("B", 0, 5), ("H", 2, 8)):
        cost = int(name != "H") + 2 * long_edges + 4
        assert cost == expected
        assert Q(".018") * cost <= Q(7, 80) * MIN_AREA[name]
    # A >= 16 by the projection argument, S0 < 5.3.
    assert Q("5.3") - (Q(1, 2) - Q(7, 80)) * 16 / 2 == 2
    print("Boundary charge <= 7/80 of exceptional surface area. Loss per cell < 2.")


if __name__ == "__main__":
    prototypes = build(False)
    face_bounds(prototypes)
    joins(prototypes)
    charging()
