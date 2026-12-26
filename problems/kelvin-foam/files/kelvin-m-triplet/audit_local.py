"""Test the local comparison directly, without reproducing any pivot rounding.

Reassemble the rational pre-elimination form from K, H and the local loads,
then subtract the pullback of the proposed lower matrix in the original
coordinates. See audit_forms.py for the interval inertia calculation.
"""

from collections import defaultdict
from itertools import pairwise, product

from inputs import SCALE, Q


def full_form(t, lam, pen, reps):
    """Retain a slot per representative, activated only one at a time."""
    boost = reps is not None
    nc = (1 + int(boost)) if t.f < 2 else 0
    m = 1241 + nc
    form = defaultdict(Q, t.K)
    for i in range(1240):
        form[i, i] -= lam * t.m[i]
        if pen:
            form[i, 1240] = t.W[i]
        for j in range(nc):
            form[i, 1241 + j] = t.d[i]
    form[1240, 1240] = -t.area / pen if pen else -1
    if nc:
        form[1241, 1241] = -1 / t.omega
        if boost:
            form[1242, 1242] = -1 / (t.omega * t.price)
    for k, x in t.H.items():
        form[k] -= x
    slots = {}
    for key, data, _ in reps or ():
        v = [Q(data[i] + data[j], 2 * SCALE) for i, j in t.edges]
        slots[key] = m
        # Expand -H(v-yT) by summing individual monomials, not a matrix product.
        for (i, j), x in t.H.items():
            form[i, m] += x * v[j]
            if i != j:
                form[j, m] += x * v[i]
            form[m, m] -= x * v[i] * v[j] * (1 if i == j else 2)
        if nc:
            form[1242, m] = -sum(a * b for a, b in zip(v, t.d, strict=True))
        m += 1
    return form, m, slots


def restrictions(n, moments):
    """Map 1240 original means and all auxiliary variables to the retained rows."""
    from geometry import grid

    if moments == 20:
        return [[(i, 1)] for i in range(1160, n)]
    assert moments == 2
    w = [grid[i + 1] - grid[i] for i in range(20)]
    # First moments of the constant-on-segment extension against 1-2t.
    m = [(y - y * y) - (x - x * x) for x, y in pairwise(grid)]
    scale = sum(y * y / x for x, y in zip(w, m, strict=True))
    assert sum(m) == 0 and scale > 0 and sum(w) == 1
    rows = []
    for a in range(4):
        start = 1160 + 20 * a
        rows.append(list(enumerate(w, start)))
        rows.append(list(enumerate((x / scale for x in m), start)))
    return rows + [[(i, 1)] for i in range(1240, n)]


def check(t, lam, pen, reps, result, interval_index):
    form, n, slots = full_form(t, lam, pen, reps)
    row = restrictions(n, result.ntr)
    assert len(row) == result.n
    for key, i in slots.items():
        assert row[result.slot[key]] == [(i, 1)]
    # Count each symmetric coefficient using two full rectangular products.
    diff = defaultdict(Q, {ij: x * (1 << 84) for ij, x in form.items()})
    for (i, j), v in result.A.items():
        for p, q in [(i, i)] if i == j else [(i, j), (j, i)]:
            for a, x in row[p]:
                for b, y in row[q]:
                    if a <= b:
                        diff[a, b] -= v * x * y
    diff = {ij: x for ij, x in diff.items() if x}
    assert all(0 <= i <= j < n for i, j in diff)
    active = sorted({i for ij in diff for i in ij})
    order = {i: k for k, i in enumerate(active)}
    reduced = {(order[i], order[j]): x for (i, j), x in diff.items()}
    # The difference is nearly singular on the lifted minimizing subspace.
    # Separate interior rows before resolving the small boundary pivots.
    assert active[:1160] == list(range(1160))
    neg, worst = interval_index(reduced, len(active), extra=300, leading=1160)
    assert neg == 0
    print(
        "Local form",
        t.f + 1,
        "trace",
        result.ntr,
        "n",
        n,
        "zero rows",
        n - len(active),
        "negative",
        neg,
        "relative pivot width",
        f"{float(worst):.8g}",
    )


def check_assembly(label, space, loc, mat, n, aux, parity):
    """Check orbit weights by enumeration and expand the reduced forms directly."""
    from topology import centers, charts, occ

    blocks, r, p, _dim, pressures = space
    signs = label.split()[-1]
    assert len(signs) == 3 and set(signs) <= {"+", "-"}
    # All translations, then all reflection choices, with either underlying
    # permutation. The map equals translation after reflection after swap.
    ids = {point: j for j, point in enumerate(centers)}
    xyz = (0, 1, 2)
    actions = []
    for swap, e, h in product(
        range(1 + int(parity is not None)), product((1, -1), repeat=3), product(range(2), repeat=3)
    ):
        chi = (-1) ** (h[0] + h[1]) * (parity if swap else 1)
        for i in xyz:
            if e[i] < 0 and signs[i] == "-":
                chi = -chi
        order = (1, 0, 2) if swap else xyz

        def move(point, e=e, h=h, order=order, swap=swap):
            return tuple((e[i] * (point[order[i]] + 100 * swap) + 200 * h[i]) % 400 for i in xyz)

        perm = [ids[move(point)] for point in centers]
        for i, j in enumerate(perm):
            assert pressures[j] == {k: chi * v for k, v in pressures[i].items()}
        actions.append((chi, move, perm))

    copies = {}
    remaining = set(charts)
    weights = {}
    while remaining:
        k = min(remaining)
        f, a, b = charts[k]
        orbit = set()
        for chi, move, perm in actions:
            u = tuple(move(point) for point in k)
            orbit.add((u, chi if perm[a] < perm[b] else -chi))
        keys = {u for u, z in orbit}
        assert keys <= remaining
        remaining -= keys
        if len(keys) == len(orbit):
            assert len(keys) % 4 == 0
            weights[k] = len(keys) // 4
            for u, z in orbit:
                copies[u] = (k, z)
        else:
            assert len(orbit) == 2 * len(keys)
    assert weights == {k: m for k, f, m, sides, w in blocks}
    used = {k: sides for k, f, m, sides, w in blocks}
    for ray in occ.values():
        eq = defaultdict(int)
        for j, (u, q) in enumerate(sorted(ray, key=lambda z: charts[z[0]][1:])):
            if u in copies:
                k, sign = copies[u]
                for ix, x in used[k][q].items():
                    eq[ix] += (-1) ** j * sign * x
        assert not any(eq.values())

    # Use both triangles of each local matrix, with an explicit evaluation of
    # segment reversal and the chamber differences rather than algebra.pull.
    width = 20 if loc.boost else 2
    nt = r * width
    assert n - aux == nt
    begin = nt + p
    total = defaultdict(int)
    for k, f, m, sides, ww in blocks:
        part = loc.matrices[f]
        assert part.ntr == width
        rows = [{} for _ in range(part.n)]
        for q, side in enumerate(sides):
            rev = f in (0, 1) and q == 3
            for i in range(width):
                j = 19 - i if rev and width == 20 else i
                sign = -1 if rev and width == 2 and i == 1 else 1
                rows[width * q + i] = {l * width + j: sign * x for l, x in side.items()}
        _, a, b = charts[k]
        w = {i: pressures[a].get(i, 0) - pressures[b].get(i, 0) for i in range(p)}
        assert ww == {i: y for i, y in w.items() if y}
        rows[4 * width] = {nt + i: y for i, y in w.items() if y}
        for i in range(part.nc):
            rows[4 * width + 1 + i] = {begin: 1}
            begin += 1
        if loc.boost:
            rows[part.slot[k]] = {n - 1: 1}
        for (i, j), x in part.A.items():
            for c, y in rows[i].items():
                for d, z in rows[j].items():
                    value = m * x * y * z
                    total[c, d] += value
                    if i != j:
                        total[d, c] += value
    assert begin == n - int(loc.boost)
    if loc.boost:
        total[n - 1, n - 1] += (1 << 84) * loc.C
    assert all(x == total.get((j, i), 0) for (i, j), x in total.items())
    # A symmetric, diagonally dominant difference with nonnegative diagonal
    # proves the lower comparison after the last rounding of assembly.
    for (i, j), x in mat.items():
        total[i, j] -= x
        if i != j:
            total[j, i] -= x
    gap = [0] * n
    for (i, j), x in total.items():
        gap[i] += x if i == j else -abs(x)
    assert min(gap) >= 0
